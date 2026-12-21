# frozen_string_literal: true

# Score a single JSONL truth library against three sets of passing FASTQ.
require 'json'
require 'zlib'

class Predictions
  attr_reader :counts

  def initialize
    @pairs = {}
    @counts = Hash.new(0)
  end

  def load(path, channel)
    File.open(path, 'rb') do |file|
      loop do
        stream = path.end_with?('.gz') ? Zlib::GzipReader.new(file) : file
        while (header = stream.gets)
          seq, plus, quality = Array.new(3) { stream.gets&.chomp }
          unless header.start_with?('@') && plus&.start_with?('+') && quality&.size == seq&.size && !seq.empty?
            raise "Bad FASTQ in #{path}"
          end
          header, seq = yield(header, seq) if block_given?
          token = header.split(/\s/, 2).first.delete_prefix('@')
          id = token.sub(%r{/[12]$}, '')
          pair = (@pairs[id] ||= {})
          if pair.key?(channel) || pair.key?(:merged) || (channel == :merged && !pair.empty?) ||
             (channel == :single && !pair.empty?) || pair.key?(:single)
            raise "Duplicate or conflicting output for #{id} in #{path}"
          end
          pair[channel] = [seq, header]
        end
        break if stream.equal?(file)
        extra = stream.unused
        stream.finish
        file.seek(-extra.bytesize, IO::SEEK_CUR) if extra
        break if file.eof?
      end
    end
  end

  # Coordinates use zero-based, half-open spans. When a mate has no
  # trace, require a unique occurrence rather than consulting truth bases.
  def locate(reads, channel, seq, header)
    tag = header[/ FQT=v1;(\S+)/, 1]
    if tag
      fields = tag.split(';').to_h { |v| v.split('=', 2) }
      mate, start, stop = fields.values_at('m', 's', 'e').map { |v| Integer(v) }
      raise 'Mate mismatch' unless [1, 2].include?(mate) && [mate, :single].include?(channel)
      raise 'Invalid trace' unless start >= 0 && stop == start + seq.size && stop <= reads[mate - 1]['sequence'].size
      return [mate, start]
    end
    suffix = header[%r{/([12])(?:\s|$)}, 1]
    mate = channel == :single ? suffix&.to_i : channel
    hits = []
    (mate ? [mate] : [1, 2]).each do |m|
      input = reads[m - 1].fetch('sequence')
      pos = input.index(seq)
      next unless pos
      return nil if input.index(seq, pos + 1)
      hits << [m, pos]
    end
    raise 'Cannot place an untraced mate' if hits.empty?
    hits.first if hits.size == 1
  end

  def score(id, reads, target, positions)
    pair = @pairs.delete(id) || {}
    should_merge = ![nil, '', '-', 'null'].include?(target)
    @counts[:eligible] += 1 if should_merge
    @counts[:missed] += 1 if should_merge && !pair.key?(:merged)
    adapters = 0
    # Bit 0 marks a correct copy, bit 1 a wrong copy.
    covered = {}
    if pair.key?(:merged)
      seq = pair.fetch(:merged).first
      if !should_merge
        @counts[:false] += 1
        @counts[:synthetic] += seq.size
      elsif seq.size != target.size
        @counts[:wrong_length] += 1
        @counts[:synthetic] += seq.size
      else
        @counts[seq == target ? :exact : :substitution] += 1
        seq.size.times { |i| covered[i] = seq.getbyte(i) == target.getbyte(i) ? 1 : 2 }
      end
    else
      @counts[%i[dropped orphan unmerged].fetch(pair.size)] += 1
      pair.each do |channel, (seq, header)|
        span = locate(reads, channel, seq, header)
        unless span
          @counts[:ambiguous_pairs] += 1
          return
        end
        mate, start = span
        origins = reads[mate - 1].fetch('origins')
        seq.each_byte.with_index do |base, i|
          origin = origins.fetch(start + i)
          unless origin.fetch('kind') == 'molecule'
            adapters += 1
            next
          end
          c = origin.fetch('coordinate')
          covered[c] = covered.fetch(c, 0) | (base == origin.fetch('truth_base').getbyte(0) ? 1 : 2)
        end
      end
    end
    raise "Coordinate outside truth for #{id}" unless covered.keys.all? { |c| positions.key?(c) }
    @counts[:adapter] += adapters
    @counts[:omitted] += positions.size - covered.size
    covered.each_value { |code| @counts[%i[unused correct_only wrong_only conflict].fetch(code)] += 1 }
  end

  def finish
    raise 'Predictions without matching truth' unless @pairs.empty?
  end
end

COLUMNS = %i[exact false wrong_length substitution unmerged orphan dropped correct_only wrong_only conflict omitted ambiguous_pairs synthetic].freeze

def score_library(panel, truth_path, tools)
  seen = {}
  File.foreach(truth_path) do |line|
    truth = JSON.parse(line)
    id = truth.fetch('id')
    raise "Duplicate truth #{id}" if seen.key?(id)
    seen[id] = true
    reads = truth.fetch('reads')
    raise 'Expected two mates' unless reads.size == 2
    positions = {}
    reads.each do |read|
      raise 'Missing origins' unless read.fetch('origins').size == read.fetch('sequence').size
      read['origins'].each { |o| positions[o.fetch('coordinate')] = true if o.fetch('kind') == 'molecule' }
    end
    tools.each_value { |tool| tool.score(id, reads, truth.fetch('merged_target'), positions) }
  end
  raise 'Empty truth' if seen.empty?
  tools.each do |name, tool|
    tool.finish
    c = tool.counts
    n = c[:correct_only] + c[:wrong_only] + c[:conflict]
    ppm = n.zero? ? 'NA' : format('%.2f', c[:wrong_only] * 1e6 / n)
    row = [panel, name, *COLUMNS.map { |k| c[k] }, ppm]
    row.concat(yield(c)) if block_given?
    puts row.join("\t")
  end
end

if $PROGRAM_NAME == __FILE__
  panel, truth, dir = ARGV
  paths = {
    'AR3 Mott 0.01' => %w[AR/ar3.merged.fastq AR/ar3.r1.fastq AR/ar3.r2.fastq AR/ar3.singleton.fastq],
    'fqdup' => %w[F/merged.fq F/r1.fq F/r2.fq F/orphan.fq],
    'leeHom 1.3.1' => %w[LH/leehom.fq.gz LH/leehom_r1.fq.gz LH/leehom_r2.fq.gz]
  }
  tools = paths.transform_values do |files|
    t = Predictions.new
    files.each_with_index { |f, i| t.load(File.join(dir, f), [:merged, 1, 2, :single].fetch(i)) }
    t
  end
  score_library(panel, truth, tools)
end
