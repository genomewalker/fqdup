require_relative 'score-all'
panel,run,lib,group=ARGV
names=CSV.read(File.join(__dir__,'profiles.tsv'),headers:true,col_sep:"\t")['profile']+['fqdup56']
# Spread 21 labels per library over three disjoint workers. They all
# use the same reader and projection rules, including the two fqdup builds.
tools=names.each_slice(7).to_a.fetch(Integer(group)).to_h do |name|
  [name,read_tool(File.join(run,'raw',lib,name),name=='fqdup56' ? 'fqdup' : name)]
end
score_library("M-#{lib}",File.join(panel,lib,'truth','truth.jsonl'),tools){|c|[c[:eligible],c[:missed],c[:adapter]]}
