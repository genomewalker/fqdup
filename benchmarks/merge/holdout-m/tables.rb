require 'csv'
def read(path)
  CSV.read(path,headers:true,col_sep:"\t").map(&:to_h)
end
def label(name)
 {'fqdup'=>'fqdup staged','fqdup56'=>'fqdup candidate','scan'=>'fqdup scan','bundle'=>'fqdup candidate','ar3'=>'AR3 Mott 0.01'}.fetch(name,name)
end
def fmt(n)
 n.to_s.reverse.gsub(/(\d{3})(?=\d)/,'\1,').reverse
end
def table(header, rows)
 puts '| '+header.join(' | ')+' |'
 puts '|---'+'|---:'*(header.size-1)+'|'
 rows.each{|row|raise unless row.size==header.size;puts '| '+row.join(' | ')+' |'}
 puts
end
def metrics(rows)
 fields=%w[exact missed false wrong_length substitution correct_only wrong_only conflict omitted ambiguous_pairs adapter eligible]
 c=fields.to_h{|k|[k,rows.sum{|r|Integer(r.fetch(k))}]}
 c['ppm']=1e6*c['wrong_only']/c.values_at('correct_only','wrong_only','conflict').sum
 c
end
def changed(a,b,fields)
 fields.map{|k| d=a[k]-b[k];d>0 ? "+#{fmt d}" : fmt(d)}
end
def median(v)
 raise "expected 3" unless v.size==3
 v.sort[1]
end
s=read('evidence/scores.tsv')
names=read('protocol/profiles.tsv').map{|r|r['profile']}+['fqdup56']
ids=(1..4).map{|i|"M-L#{i}"}
raise unless s.map{|r|r.values_at('panel','tool')}.sort==ids.product(names).sort
q=s.group_by{|r|r['tool']}.transform_values{|v|metrics(v)}
raise unless q.values.map{|v|v['eligible']}.uniq.size==1
a,b=q.values_at('fqdup56','fqdup')
checks={'exact'=>1,'missed'=>-1,'correct_only'=>1,'omitted'=>-1,'false'=>0,'wrong_length'=>0,'wrong_only'=>0,'conflict'=>0,'adapter'=>0,'ambiguous_pairs'=>0}
failures=checks.select{|k,t| t.zero? ? a[k]>b[k] : t*(a[k]-b[k])<=0}.keys
puts "# Holdout M results\n\n"
puts "The frozen candidate **#{failures.empty? ? 'passed all aggregate requirements' : 'missed the following aggregate requirements — '+failures.join(', ')}** against staged fqdup. The panel contained 400,000 pairs, including #{fmt a['eligible']} with a merge target.\n\n"
f=%w[exact missed false wrong_length substitution correct_only wrong_only conflict omitted ambiguous_pairs adapter]
puts "## Candidate minus staged fqdup\n\n"
rows=s.group_by{|r|r['panel']}.sort.map do |id,group|
 x,y=%w[fqdup56 fqdup].map{|t|metrics(group.select{|r|r['tool']==t})}
 [id,*changed(x,y,f),format('%+.2f',x['ppm']-y['ppm'])]
end
rows<<['Combined',*changed(a,b,f),format('%+.2f',a['ppm']-b['ppm'])]
table(['Library','Exact','Missed','False','Length errors','Substitutions','Correct only','Wrong only','Conflict','Omitted','Excluded','Adapter bases','Wrong-only ppm'],rows)
puts "## All profiles ranked by exact merges\n\n"
puts 'Exact requires the full correct sequence and length. Substitution counts are merged fragments with the correct length and at least one base error. A new correct-length merge can add one such fragment without adding an incorrect base across channels.'
puts
order=q.sort_by{|name,v|[-v['exact'],name]}
table(['Profile','Rank','Exact','Missed','False','Length errors','Substitutions'],order.map{|name,v|
 [label(name),1+order.count{|_,z|z['exact']>v['exact']},*v.values_at(*f.take(5)).map{|n|fmt(n)}]})
puts "## All output channels, in the same order\n\n"
puts 'A wrong-only position has at least one incorrect observation and no correct copy. The rate uses covered positions as its denominator. Omitted positions have no observation. Ambiguous placements are excluded from coordinate counts. Interpret errors alongside omissions and exclusions. See [settings](protocol/profiles.tsv) for trimming differences.'
puts
table(['Profile','Correct only','Wrong only','Wrong-only ppm','Conflict','Omitted','Excluded pairs','Adapter bases'],order.map{|name,v|
 [label(name),fmt(v['correct_only']),fmt(v['wrong_only']),format('%.2f',v['ppm']),*v.values_at(*f.drop(7)).map{|n|fmt(n)}]})
puts "## Real Ellesmere input, 10 million pairs per library\n\n"
puts 'Times are medians of three timed runs after warm-up. Brackets give the observed minimum and maximum. Memory is a separate sampled peak process-tree PSS in MiB. It excludes unmapped scratch files. The gzip label describes the input. All programs write plain FASTQ. Only the candidate and scan use the fqdup algorithm.'
puts
mem=read('real/memory.tsv').to_h{|r|[r['sample'],Float(r['peak_PSS_MiB'])]}
rows=[]
%w[plain gzip].each do |fm|
 t=read("real/#{fm}.tsv")
 %w[ds ss].each do |lib|
   vals=%w[scan bundle ar3].map do |k|
     times=t.select{|r|r['version']==k&&r['sample']==lib}.map{|x|Float(x['wall'])}
     [median(times),format('%.2f [%.2f–%.2f]',median(times),times.min,times.max),mem.fetch("#{lib}.#{fm}.#{k}").round(1)]
   end
   rows<<["#{fm} #{lib.upcase}",*vals.map{|z|z[1]},format('%+.1f%%',100*(vals[1][0]/vals[2][0]-1)),*vals.map(&:last)]
 end
end
table(['Input','Scan s','Candidate s','AR3 s','Time vs AR3','Scan MiB','Candidate MiB','AR3 MiB'],rows)
