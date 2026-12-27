# frozen_string_literal: true

require_relative '../../full'

directory = File.expand_path(ARGV.fetch(0, __dir__))
inputs = %w[ds.plain ss.plain ds.gzip ss.gzip]
arms = %w[fqdup replay evidence]
runs = FullPanel.indexed(File.join(directory, 'times.tsv'), %w[library tool rep],
                         inputs.product(arms, %w[0 1 2 3]))
puts '| Library | Default (s) | Replay (s) | Inline (s) | CPU s | PSS MiB | Scratch GiB |'
puts '| --- | ---: | ---: | ---: | ---: | ---: | ---: |'
inputs.each do |input|
  values = arms.map do |arm|
    rows = %w[1 2 3].map { |rep| runs.fetch([input, arm, rep]) }
    %w[wall_s cpu_s sampled_peak_PSS_MiB peak_work_GiB].map do |k|
      samples = rows.map { |row| Float(row.fetch(k)) }.sort
      raise 'Invalid samples' unless samples.all? { |x| x.positive? && x.finite? }
      k.include?('peak') ? samples.max : samples[1]
    end
  end
  wall, cpu, pss, scratch = values.transpose
  puts format('| %s | %.2f | %.2f | %.2f | %.1f / %.1f | %.0f / %.0f | %.2f / %.2f |',
              input.tr('.', ' '), *wall, *cpu.last(2), *pss.last(2), *scratch.last(2))
end
