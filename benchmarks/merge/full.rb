# frozen_string_literal: true

require 'csv'

# All tools see the same inputs. A profile identifies one executable and
# option set, so changing a trimming policy produces a separate row.
module FullPanel
  module_function

  LIBS = %w[L1 L2 L3 L4].freeze
  STATES = %w[exact false wrong_length substitution unmerged orphan dropped].freeze
  COVER = %w[correct_only wrong_only conflict].freeze
  FIELDS = STATES + COVER + %w[omitted ambiguous_pairs synthetic eligible missed adapter]
  ANCHORS = { 'AR3-Mott-0.01' => 'AR3 Mott 0.01', 'fqdup' => 'fqdup',
              'leeHom-1.3.1' => 'leeHom 1.3.1' }.freeze

  def tsv(path)
    CSV.read(path, headers: true, col_sep: "\t").map(&:to_h)
  end

  def indexed(path, columns, expected)
    rows = {}
    tsv(path).each do |row|
      key = columns.map { |k| row.fetch(k) }
      raise "Unexpected or duplicate entry in #{path}: #{key}" if rows.key?(key) || !expected.include?(key)
      rows[key] = row
    end
    missing = expected - rows.keys
    raise "Missing #{path} rows: #{missing.first}" unless missing.empty?
    rows
  end

  def rate(row)
    covered = COVER.sum { |k| row.fetch(k) }
    raise 'No covered positions' unless covered.positive?
    1e6 * row['wrong_only'] / covered
  end

  def check(row, label)
    v = FIELDS.to_h { |k| [k, Integer(row.fetch(k), 10)] }
    raise "Negative count for #{label}" if v.values.any?(&:negative?)
    raise "Incomplete library: #{label}" unless STATES.sum { |k| v[k] } == 100_000
    expected = v.values_at('exact', 'wrong_length', 'substitution', 'missed').sum
    raise "Merge accounting failed for #{label}" unless expected == v['eligible']
    raise "Bad rate for #{label}" unless (Float(row['wrong_only_ppm']) - rate(v)).abs <= 0.00501
    v
  end

  def aggregate(dir, verify_reference)
    profiles = tsv(File.join(__dir__, 'profiles.tsv'))
    names = profiles.map { |p| p.fetch('profile') }
    raise 'Profile list incomplete' unless names.uniq.size == 20 && names.size == 20
    keys = LIBS.product(names)
    scores = indexed(File.join(dir, 'scores.tsv'), %w[panel tool], keys.map { |l, n| ["F-#{l}", n] })
    runs = indexed(File.join(dir, 'times.tsv'), %w[library tool rep], keys.product(%w[1 2 3]).map(&:flatten))
    pins = File.readlines(File.join(dir, 'binaries.tsv'), chomp: true).map { |s| s.split("\t") }
    raise 'Invalid executable list' unless pins.map(&:first) == names && pins.all? { |_, sha| sha.match?(/\A[a-f0-9]{64}\z/) }

    if verify_reference
      original = tsv(File.join(__dir__, 'reference', 'quality.tsv'))
      raise 'Missing original controls' unless original.size == 12
      original.each do |row|
        id = ANCHORS.key(row.fetch('tool'))
        current = scores.fetch([row.fetch('panel'), id])
        row.each do |field, value|
          next if field == 'tool'
          raise "Control mismatch #{id} #{row['panel']} #{field}" unless current.fetch(field) == value
        end
      end
    end

    profiles.map do |p|
      name = p['profile']
      data = LIBS.map { |lib| check(scores.fetch(["F-#{lib}", name]), "#{lib}/#{name}") }
      v = FIELDS.to_h { |key| [key, data.sum { |row| row[key] }] }
      v['ppm'] = rate(v)
      v['version'] = p['version']
      v['profile'] = name
      measure = LIBS.map do |lib|
        %w[1 2 3].map do |r|
          row = runs.fetch([lib, name, r])
          %w[wall_s cpu_s sampled_peak_RSS_MiB].map do |field|
            n = Float(row.fetch(field))
            raise "Bad measurement: #{lib}/#{name}/#{field}" unless n.finite? && n.positive?
            n
          end
        end.transpose
      end
      v['seconds'] = measure.sum { |wall, _, _| wall.sort[1] }
      v['cpu'] = measure.sum { |_, cpu, _| cpu.sort[1] }
      v['rss'] = measure.map { |_, _, rss| rss.max }.max
      v['trim'] = p['quality_trim']
      v['adapter_policy'] = p['adapter']
      v
    end.tap do |rows|
      raise 'Different truth denominators' unless rows.map { |v| v['eligible'] }.uniq.size == 1
      rows.each do |v|
        v['rank'] = 1 + rows.count { |z| z['exact'] > v['exact'] }
        v['time_rank'] = 1 + rows.count { |z| z['seconds'] < v['seconds'] }
      end
    end.sort_by { |v| [v['rank'], v['profile']] }
  end

  def integer(n)
    n.to_s.reverse.scan(/.{1,3}/).join(',').reverse
  end

  def write_table(headers, rows, left = 2)
    puts "| #{headers.join(' | ')} |"
    puts '|' + '---|' * left + '---:|' * (headers.size - left)
    rows.each { |r| puts "| #{r.join(' | ')} |" }
    puts
  end

  def compact(rows)
    write_table(['Rank', 'Profile', 'Exact merges', 'Missed', 'False', 'Wrong-only ppm', 'Seconds', 'Peak MiB'],
                rows.map do |v|
                  [v['rank'], v['profile'], *v.values_at('exact', 'missed', 'false').map { |x| integer(x) },
                   format('%.2f', v['ppm']), format('%.3f', v['seconds']), format('%.1f', v['rss'])]
                end)
  end

  def markdown(rows)
    puts "## All methods on the F panel\n\n"
    puts "Four libraries of 100,000 simulated pairs each. #{integer(rows.first['eligible'])} pairs had a merge target."
    puts "Rank uses exact fragment sequence and length. Equal counts share rank. Time ranks use the same four libraries.\n\n"
    write_table(['Rank', 'Profile', 'Exact', 'Missed', 'False', 'Length error', 'Substitution', 'Time rank', 'Seconds', 'Peak MiB'],
                rows.map do |v|
                  [v['rank'], v['profile'], *v.values_at('exact','missed','false','wrong_length','substitution').map { |x| integer(x) },
                   v['time_rank'], format('%.3f', v['seconds']), format('%.1f', v['rss'])]
                end)
    puts "Seconds sum the per-library medians of three runs. Peak RSS is the largest sample across 12 runs. Each run includes program startup and output.\n\n"
    puts "### Coverage across merged reads, surviving pairs and singletons\n\n"
    puts "Rows stay in exact-merge order. Read wrong-only rates alongside omissions and excluded pairs. Adapter bases count retained non-molecular bases in unmerged reads.\n\n"
    write_table(['Profile', 'Wrong-only ppm', 'Correct only', 'Wrong only', 'Conflicting', 'Omitted', 'Adapter bases', 'Excluded pairs'],
                rows.map do |v|
                  [v['profile'], format('%.2f', v['ppm']), *v.values_at(*COVER, 'omitted','adapter','ambiguous_pairs').map { |x| integer(x) }]
                end, 1)
    puts "### Run profiles\n\n"
    puts "Only some programs trim by quality. A sequence setting uses the supplied adapter. Assembly-only methods infer overlap without a supplied adapter.\n\n"
    write_table(['Profile','Version','Quality trimming','Adapter handling'],
                rows.map { |v| v.values_at('profile','version','trim','adapter_policy') }, 4)
  end
end

if $PROGRAM_NAME == __FILE__
  if ARGV == ['--summary']
    FullPanel.compact(FullPanel.aggregate(File.join(__dir__, 'reference'), true))
    exit
  end
  abort 'Usage: ruby full.rb --run DIR | --summary' unless ARGV.size == 2 && ARGV[0] == '--run'
  rows = FullPanel.aggregate(ARGV[1], false)
  FullPanel.markdown(rows)
end
