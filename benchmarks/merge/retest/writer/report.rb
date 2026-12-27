# frozen_string_literal: true

require_relative '../../full'

directory = File.expand_path(ARGV.fetch(0, __dir__))
inputs = %w[ds.plain ss.plain ds.gzip ss.gzip]
arms = %w[fqdup serial evidence]
runs = FullPanel.indexed(File.join(directory, 'times.tsv'), %w[library tool rep],
                         inputs.product(arms, %w[0 1 2 3]))
puts '| Library | Default (s) | Serial (s) | Parallel (s) | Saved (s) | PSS MiB, default / serial / parallel |'
puts '| --- | ---: | ---: | ---: | ---: | ---: |'
inputs.each do |input|
  values = arms.map do |arm|
    rows = %w[1 2 3].map { |rep| runs.fetch([input, arm, rep]) }
    wall, pss = %w[wall_s sampled_peak_PSS_MiB].map { |k| rows.map { |row| Float(row.fetch(k)) }.sort }
    raise 'Invalid samples' unless (wall + pss).all? { |x| x.positive? && x.finite? }
    [wall[1], pss.max.round]
  end
  plain, serial, parallel = values.map(&:first)
  puts format('| %s | %.2f | %.2f | %.2f | %.2f | %s |', input.tr('.', ' '),
              plain, serial, parallel, serial - parallel, values.map(&:last).join(' / '))
end
