# frozen_string_literal: true

# Aggregate the archived table or an independent run in the same format.
require 'csv'
require 'optparse'
require_relative 'full'

NAMES = { 'AR3 Mott 0.01' => 'AR3', 'fqdup' => 'fqdup', 'leeHom 1.3.1' => 'leeHom' }.freeze
LIBRARIES = { 'ds' => 'Double-stranded', 'ss' => 'Single-stranded' }.freeze
PANELS = %w[F-L1 F-L2 F-L3 F-L4].freeze
MERGE = %w[exact false wrong_length substitution unmerged orphan dropped].freeze
COORD = %w[correct_only wrong_only conflict omitted ambiguous_pairs].freeze

def load_table(dir, file, keys, expected)
  rows = {}
  CSV.foreach(File.join(dir, file), headers: true, col_sep: "\t") do |record|
    key = keys.map { |k| record.fetch(k) }
    raise "Unexpected or duplicate entry in #{file}: #{key}" if rows.key?(key) || !expected.include?(key)
    rows[key] = record.to_h
  end
  missing = expected - rows.keys
  raise "Missing #{file} rows: #{missing.inspect}" unless missing.empty?
  rows
end

def number(n)
  n.to_s.reverse.scan(/.{1,3}/).join(',').reverse
end

def table(headers, rows, left = 1)
  puts "| #{headers.join(' | ')} |"
  puts '|' + '---|' * left + '---:|' * (headers.size - left)
  rows.each { |r| puts "| #{r.join(' | ')} |" }
  puts
end

def count(row, key)
  value = Integer(row.fetch(key), 10)
  raise "Negative #{key}" if value.negative?
  value
end

def rate(row)
  n = row.fetch('correct_only') + row.fetch('wrong_only') + row.fetch('conflict')
  raise 'No covered positions' unless n.positive?
  1e6 * row.fetch('wrong_only') / n
end

def accuracy(dir)
  data = load_table(dir, 'quality.tsv', %w[panel tool], PANELS.product(NAMES.keys))
  stats = {}
  PANELS.each do |panel|
    sizes = NAMES.keys.map do |tool|
      raw = data.fetch([panel, tool])
      row = (MERGE + COORD).to_h { |k| [k, count(raw, k)] }
      stats[[panel, tool]] = row
      raise 'Rate does not match counts' if (Float(raw.fetch('wrong_only_ppm')) - rate(row)).abs > 0.00501
      MERGE.sum { |k| row[k] }
    end
    raise "Expected 100,000 pairs per tool on #{panel}" unless sizes.uniq == [100_000]
  end
  totals = NAMES.keys.to_h do |tool|
    [tool, (MERGE + COORD).to_h { |k| [k, PANELS.sum { |lib| stats[[lib, tool]][k] }] }]
  end

  rows = totals.sort_by { |_, v| -v['exact'] }.map do |tool, v|
    [NAMES[tool], *v.values_at('exact', 'false', 'wrong_length', 'substitution').map { |n| number(n) }]
  end
  puts "## Accuracy • 400,000 simulated pairs\n\n"
  puts "Sorted by exact merges. The other columns count mutually exclusive merge errors.\n\n"
  table(['Tool', 'Exact merges ↑', 'False merges ↓', 'Wrong length ↓', 'Right length with errors ↓'], rows)

  rows = totals.sort_by { |_, v| rate(v) }.map do |tool, v|
    [NAMES[tool], format('%.2f', rate(v)), *COORD.map { |k| number(v[k]) }]
  end
  puts "## Coverage • all output channels\n\n"
  puts "Sorted by wrong-only positions per million covered. Rates use pooled counts.\n\n"
  table(['Tool', 'Wrong-only ppm ↓', 'Correct only ↑', 'Wrong only ↓', 'Conflicting', 'Omitted ↓', 'Excluded pairs'], rows)

  rows = PANELS.map do |panel|
    [panel, *NAMES.keys.map do |tool|
      v = stats.fetch([panel, tool])
      number(v['exact']) + ' / ' + format('%.2f', rate(v))
    end]
  end
  puts "### Exact merges / wrong-only ppm by library\n\n"
  table(['Library', *NAMES.values], rows)
end

def performance(dir)
  pairs = LIBRARIES.keys.product(NAMES.keys)
  results = load_table(dir, 'yield.tsv', %w[library tool], pairs)
  runs = load_table(dir, 'runs.tsv', %w[library tool rep], pairs.product(%w[1 2 3]).map(&:flatten))
  puts "## Elapsed time • real paired FASTQ\n\n"
  puts "Sorted by median wall time within each library. Peaks are maxima across three runs.\n\n"
  LIBRARIES.each do |library, title|
    sizes = NAMES.keys.map { |tool| count(results[[library, tool]], 'input_pairs') }
    raise 'Inconsistent inputs' unless sizes.uniq.size == 1 && sizes.first.positive?
    n = sizes.first
    rows = NAMES.keys.map do |tool|
      r = results.fetch([library, tool])
      sum = %w[merged paired orphan fail_or_excluded].sum { |k| count(r, k) }
      raise 'Pair accounting failed' unless sum == n
      wall, rss, work = %w[1 2 3].map do |rep|
        a = runs.fetch([library, tool, rep])
        %w[wall_s sampled_peak_RSS_MiB peak_work_GiB].map do |k|
          f = Float(a.fetch(k))
          raise "Invalid measurement #{k}" unless f.finite? && f.positive?
          f
        end
      end.transpose
      median = wall.sort[1]
      [median, NAMES[tool], format('%.2f (%.2f–%.2f)', median, wall.min, wall.max),
       format('%.2f', n / median / 1e6), rss.max.round, format('%.2f', work.max),
       format('%.2f%%', 100.0 * count(r, 'merged') / n)]
    end
    puts "### #{title} • #{number(n)} pairs\n\n"
    table(['Tool', 'Seconds (range) ↓', 'M pairs/s ↑', 'RSS (MiB) ↓', 'Work space (GiB) ↓', 'Merged'],
          rows.sort_by(&:first).map { |row| row.drop(1) })
  end
end

options = {}
OptionParser.new do |o|
  o.on('--truth DIR') { |v| options[:truth] = v }
  o.on('--time DIR') { |v| options[:time] = v }
end.parse!
abort 'Unexpected argument' unless ARGV.empty?
if options.empty?
  options = { time: __dir__ + '/reference' }
  puts "# Merge leaderboard • 18 December 2026\n\n"
  puts "[Methods and limitations](../../wiki/Merge-benchmarks.md) · [Reproduce](README.md)\n\n"
  FullPanel.markdown(FullPanel.aggregate(options[:time], true))
else
  options.values.each do |dir|
    abort "Incomplete run in #{dir}" unless File.file?(File.join(dir, 'COMPLETE'))
  end
  puts "# Merge results\n\n"
end
accuracy(options[:truth]) if options[:truth]
performance(options[:time]) if options[:time]
