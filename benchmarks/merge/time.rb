# Linux process-tree sampling. The parent waits for completion independently of
# the sampler. Never include the Ruby runner's own RSS in the count.
root, library, tool, rep, log, *argv = ARGV

def memory(pid)
  rows = File.readlines("/proc/#{pid}/smaps_rollup").grep(/\A(?:Rss|Pss):/)
  raise "Unreadable memory counters" unless rows.size == 2
  rows.map { |s| Integer(s.split[1]) }
rescue Errno::ENOENT, Errno::ESRCH
  [0, 0] # exited while sampling
end

def process_tree(pid)
  queue = [pid]
  seen = {}
  rss = pss = 0
  until queue.empty?
    child = queue.pop
    next if seen[child]
    seen[child] = true
    r, p = memory(child)
    rss += r
    pss += p
    begin
      paths = Dir.glob("/proc/#{child}/task/*/children")
    rescue Errno::ENOENT, Errno::ESRCH
      next # the process exited during directory enumeration
    end
    paths.each do |path|
      queue.concat(File.read(path).split.map(&:to_i))
    rescue Errno::ENOENT, Errno::ESRCH
      next
    end
  end
  [rss, pss]
end

def work_bytes(root)
  Dir.glob('**/*', File::FNM_DOTMATCH, base: root).sum do |f|
    stat = File.lstat(File.join(root, f))
    stat.file? ? stat.blocks * 512 : 0
  rescue Errno::ENOENT
    0
  end
end

raise 'Requires readable Linux smaps_rollup' unless memory(Process.pid).first.positive?
peak = [0, 0, 0]
clock = -> { Process.clock_gettime(Process::CLOCK_MONOTONIC) }
start = clock.call
pid = Process.spawn(*argv, in: File::NULL, out: "#{log}.out", err: "#{log}.err")
sampler = Thread.new do
  loop do
    values = [*process_tree(pid), work_bytes(root)]
    peak = peak.zip(values).map(&:max)
    sleep 0.03
  end
end
_, status = Process.wait2(pid)
wall = clock.call - start
cpu = Process.times
sampler.kill
sampler.value
abort "#{tool} failed (#{status}), see #{log}.err" unless status.success?
peak[2] = [peak[2], work_bytes(root)].max
warn "No RSS sample for #{tool} (short run)" if peak.first.zero?
numbers = [wall, cpu.cutime + cpu.cstime, peak[0]/1024.0, peak[1]/1024.0, peak[2]/(2.0**30)]
puts [library, tool, rep, *numbers.map { |n| n.round(5) }].join("\t")
