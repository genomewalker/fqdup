# frozen_string_literal: true

require 'tmpdir'
require 'fileutils'
require 'open3'
require_relative 'score'

def check(condition, message)
  raise message unless condition
end

Dir.mktmpdir do |dir|
  def predict(dir, name, sequence, channel, tool)
    path = File.join(dir, 'test.fq')
    File.write(path, "@#{name}\n#{sequence}\n+\n#{'I' * sequence.size}\n")
    tool.load(path, channel)
  end

  # Two copies per position, one substitution on the second mate.
  reads = %w[ACGT ACGA].map do |seq|
    origins = 'ACGT'.chars.each_with_index.map do |b, i|
      { 'kind' => 'molecule', 'coordinate' => i, 'truth_base' => b }
    end
    { 'sequence' => seq, 'origins' => origins }
  end
  p = Predictions.new
  predict(dir, 'pair', 'ACGT', 1, p)
  predict(dir, 'pair', 'ACGA', 2, p)
  p.score('pair', reads, 'ACGT', (0..3).to_h { |i| [i, true] })
  check(p.counts.values_at(:correct_only, :wrong_only, :conflict, :omitted) == [3,0,1,0], 'conflict')
  predict(dir, 'short', 'ACG', :merged, p)
  p.score('short', reads, 'ACGT', (0..3).to_h { |i| [i, true] })
  check(p.counts[:wrong_length] == 1 && p.counts[:omitted] == 4, 'wrong length')
  predict(dir, 'dup', 'A', 2, p)
  p.score('dup', reads, 'ACGT', (0..3).to_h { |i| [i, true] })
  check(p.counts[:ambiguous_pairs] == 1 && p.counts[:omitted] == 4, 'ambiguous mate')
  predict(dir, 'fp', 'ACGT', :merged, p)
  p.score('fp', reads, nil, (0..3).to_h { |i| [i, true] })
  check(p.counts[:false] == 1 && p.counts[:synthetic] == 7, 'false merge')
  p.finish

  board = File.join(__dir__, 'leaderboard.rb')
  FileUtils.touch(File.join(dir, 'COMPLETE'))
  ref = File.join(__dir__, 'reference')
  FileUtils.cp(File.join(ref, 'yield.tsv'), dir)
  runs = File.readlines(File.join(ref, 'runs.tsv'))
  File.write(File.join(dir, 'runs.tsv'), runs.take(runs.size - 1).join)
  _, error, status = Open3.capture3(RbConfig.ruby, board, '--time', dir)
  check(!status.success? && error.include?('Missing runs.tsv'), 'missing timing')
end
puts 'Scoring and incomplete-run checks passed.'

require_relative 'score-all'
require_relative 'full'

check(normalize('AR2-Q20', :merged, "@MT_read\n", 'AT').first == "@read\n", 'AR2 truncated')
check(normalize('AR2-no-trim', :merged, "@M_read\n", 'AT').first == "@read\n", 'AR2 collapsed')
check(normalize('PEAR-strict', 2, "@read\n", 'ACN').last == 'NGT', 'PEAR reverse mate')
check(normalize('PEAR-default', 1, "@read\n", 'ACN').last == 'ACN', 'PEAR forward mate')
check(normalize('BBMerge-strict-ecct', 1, "@read\n", 'AT').first.include?('m=1;s=0;e=2'), 'ECCT offset')
check(normalize('BBMerge-strict', 1, "@read\n", 'AT').first == "@read\n", 'untagged mate')
check(normalize('fastp-correction', 2, "@read\n", 'CA').first.include?('m=2;s=0;e=2'), 'fastp offset')

def rejects(message)
  yield
rescue RuntimeError => e
  raise unless e.message.include?(message)
else
  raise "Expected failure containing #{message}"
end

ref = File.join(__dir__, 'reference')
rows = FullPanel.aggregate(ref, true)
check(rows.size == 20 && rows.map { |r| r['eligible'] }.uniq.size == 1, 'profiles')
Dir.mktmpdir do |dir|
  %w[scores.tsv times.tsv binaries.tsv].each { |file| FileUtils.cp(File.join(ref, file), dir) }
  times = File.join(dir, 'times.tsv')
  original = File.readlines(times)
  File.write(times, original[0...-1].join)
  rejects('Missing') { FullPanel.aggregate(dir, false) }
  File.write(times, (original + [original.last]).join)
  rejects('duplicate') { FullPanel.aggregate(dir, false) }
  File.write(times, original.join)
  scores = File.join(dir, 'scores.tsv')
  altered = File.readlines(scores)
  row = altered[1].split("\t")
  row[2] = (Integer(row[2]) - 1).to_s
  altered[1] = row.join("\t")
  File.write(scores, altered.join)
  rejects('Incomplete library') { FullPanel.aggregate(dir, false) }
end
puts 'Native channel, control and full panel checks passed.'

page = File.expand_path('../../wiki/Merge-benchmarks.md', __dir__)
if File.file?(page)
  block = File.read(page)[/<!-- begin merge table -->\n(.*?)\n<!-- end merge table -->/m, 1]
  command = File.join(__dir__, 'full.rb')
  compact, errors, status = Open3.capture3(RbConfig.ruby, command, '--summary')
  check(status.success? && compact.rstrip == block, "Wiki development table out of date: #{errors}")
  puts 'Wiki development table and leaderboard agree.'
  block = File.read(page)[/<!-- begin retest -->\n(.*?)\n<!-- end retest -->/m, 1]
  retest, errors, status = Open3.capture3(RbConfig.ruby, File.join(__dir__, 'retest', 'report.rb'))
  check(status.success? && retest.rstrip == block, "Wiki retest out of date: #{errors}")
  puts 'Wiki retest agrees with the development scores and large-input timings.'
  block = File.read(page)[/<!-- begin writer -->\n(.*?)\n<!-- end writer -->/m, 1]
  writer, errors, status = Open3.capture3(RbConfig.ruby, File.join(__dir__, 'retest', 'writer', 'report.rb'))
  check(status.success? && writer.rstrip == block, "Wiki evidence timings out of date: #{errors}")
  puts 'Wiki evidence timings agree with the writer comparison.'
end
