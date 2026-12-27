# frozen_string_literal: true

require_relative '../full'

dir = File.expand_path(ARGV.fetch(0, __dir__))
panel = FullPanel.aggregate(dir, false)
pins = File.readlines(File.join(dir, 'binaries.tsv'))
original = File.readlines(File.join(__dir__, '../reference/binaries.tsv'))
raise 'Competitor binaries differ' unless pins.drop(1) == original.drop(1)
published = FullPanel.tsv(File.join(__dir__, '../holdout-m/dev/paired.tsv'))
baseline = published.select { |v| v['panel'].start_with?('F-') && v['tool'] == 'fqdup' }
current = FullPanel.tsv(File.join(dir, 'scores.tsv')).select { |v| v['tool'] == 'fqdup' }
raise 'Different fqdup scores' unless baseline.sort_by { |v| v['panel'] } == current.sort_by { |v| v['panel'] }

puts '### Development panel F', ''
puts "Each profile saw 400,000 pairs including #{FullPanel.integer(panel.first['eligible'])} merge targets. " \
     'Rank counts exact reconstructions. Wrong-only ppm uses covered positions across all output channels. ' \
     'Omissions and excluded pairs are separate. The time column sums four library medians, each from three runs. ' \
     'RSS is the largest process-tree sample across those runs.', ''
FullPanel.write_table(['Profile', 'Rank', 'Exact', 'Missed', 'False', 'Length errors', 'Substitutions',
                       'Wrong-only ppm', 'Omitted', 'Adapter bases', 'Excluded pairs', 'Seconds', 'RSS MiB'],
                      panel.map do |r|
                        [r['profile'], r['rank'], *r.values_at('exact', 'missed', 'false', 'wrong_length',
                          'substitution').map { |n| FullPanel.integer(n) }, format('%.2f', r['ppm']),
                         *r.values_at('omitted', 'adapter', 'ambiguous_pairs').map { |n| FullPanel.integer(n) },
                         format('%.2f', r['seconds']), r['rss'].ceil]
                      end, 1)
puts '### Real libraries, 10 million pairs each', ''
puts 'Each cell shows median wall seconds (range) and peak sampled proportional memory in MiB. ' \
     'Each program wrote plain FASTQ. A warm-up precedes three measured runs. ' \
     'The last column measures the added elapsed time for saving mate support relative to default fqdup.', ''
design = %w[ds.plain ss.plain ds.gzip ss.gzip]
arms = %w[fqdup AR3 parent evidence]
runs = FullPanel.indexed(File.join(dir, 'real.tsv'), %w[library tool rep],
                         design.product(arms, %w[0 1 2 3]))
rows = design.map do |label|
  medians = {}
  cells = arms.map do |arm|
    data = %w[1 2 3].map { |rep| runs.fetch([label, arm, rep]) }
    wall, pss = %w[wall_s sampled_peak_PSS_MiB].map { |field| data.map { |r| Float(r[field]) }.sort }
    raise 'Invalid samples' unless (wall + pss).all? { |x| x.positive? && x.finite? }
    medians[arm] = wall[1]
    format('%.2f (%.2f–%.2f) / %.0f', wall[1], wall.first, wall.last, pss.last)
  end
  [label.tr('.', ' '), *cells, format('%+.2f s', medians['evidence'] - medians['fqdup'])]
end
rows.unshift(['Input', 'fqdup', 'AR3 Mott 0.01', 'Previous fqdup', 'fqdup with evidence', 'Extra time'], ['---'] + ['---:'] * 5)
rows.each { |row| puts "| #{row.join(' | ')} |" }
