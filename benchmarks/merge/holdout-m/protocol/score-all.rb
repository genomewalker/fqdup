# frozen_string_literal: true

require 'csv'
require 'fileutils'
require_relative 'score'

# Convert native channel names and orientations before consulting any truth.
def normalize(profile, channel, header, sequence)
  case profile
  when /^AR2-/
    header = header.sub(/\A@(?:MT_|M_)/, '@')
  when /^PEAR-/
    sequence = sequence.reverse.tr('ACGTacgt', 'TGCAtgca') if channel == 2
  when 'fastp-correction', 'BBMerge-strict-ecct'
    # Both profiles disable end trimming. Preserve substitutions at their
    # actual offset; searching for the closest match to truth biases errors.
    if channel != :merged
      header = "#{header.chomp} FQT=v1;m=#{channel};s=0;e=#{sequence.size}"
    end
  end
  [header, sequence]
end

def read_tool(dir, name)
  files = case name
          when 'fqdup' then %w[merged.fq r1.fq r2.fq orphan.fq]
          when /^AR3-/ then %w[ar3.merged.fastq ar3.r1.fastq ar3.r2.fastq ar3.singleton.fastq]
          when /^AR2-/ then [%w[ar2.collapsed ar2.collapsed.truncated], 'ar2.pair1.truncated',
                             'ar2.pair2.truncated', 'ar2.singleton.truncated']
          when /^leeHom-/ then %w[leehom.fq.gz leehom_r1.fq.gz leehom_r2.fq.gz]
          when /^fastp/
            %w[u1.fq u2.fq].each do |f|
              path = File.join(dir, f)
              raise "Unexpected singletons in #{path}" if File.size?(path)
            end
            %w[merged.fq r1.fq r2.fq]
          when /^BBMerge-/, 'vsearch' then %w[merged.fq r1.fq r2.fq]
          when 'NGmerge' then %w[merged.fq unmerged_1.fastq unmerged_2.fastq]
          when /^PEAR-/ then %w[pear.assembled.fastq pear.unassembled.forward.fastq pear.unassembled.reverse.fastq]
          when 'FLASH2' then %w[flash.extendedFrags.fastq flash.notCombined_1.fastq flash.notCombined_2.fastq]
          when 'SeqPrep' then %w[merged.fq.gz r1.fq.gz r2.fq.gz]
          else raise "No channel map for #{name}"
          end
  tool = Predictions.new
  files.each_with_index do |paths, i|
    channel = [:merged, 1, 2, :single].fetch(i)
    Array(paths).each do |path|
      tool.load(File.join(dir, path), channel) { |h, s| normalize(name, channel, h, s) }
    end
  end
  tool
end

def score_one(root, panel, profiles, lib)
  raw = File.join(root, 'raw', lib)
  files = profiles.to_h { |name| [name, read_tool(File.join(raw, name), name)] }
  score_library("F-#{lib}", File.join(panel, lib, 'truth/truth.jsonl'), files) do |c|
    [c[:eligible], c[:missed], c[:adapter]]
  end
end

if $PROGRAM_NAME == __FILE__
  abort 'Usage: ruby score-all.rb --inputs PANEL --predictions DIR --library L1' unless
    ARGV.size == 6 && ARGV[0] == '--inputs' && ARGV[2] == '--predictions' &&
    ARGV[4] == '--library' && %w[L1 L2 L3 L4].include?(ARGV[5])
  panel = File.realpath(ARGV[1])
  run = File.realpath(ARGV[3])
  lib = ARGV[5]
  profiles = CSV.read(File.join(__dir__, 'profiles.tsv'), headers: true, col_sep: "\t")['profile']
  puts ['panel', 'tool', *COLUMNS, 'wrong_only_ppm', 'eligible', 'missed', 'adapter'].join("\t")
  score_one(run, panel, profiles, lib)
end
