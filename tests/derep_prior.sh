#!/usr/bin/env bash
set -euo pipefail
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
export TMPDIR="$PWD" LC_ALL=C

run() {
    local name=$1 input=$2 threads=$3
    shift 3
    "$tool" derep -i "$input" -o "$name.fq" -c "$name.gz" -p "$threads" "$@"
}
counts() {
    local got
    got=$(gzip -dc "$1.gz" | awk 'NR > 1 {print $3}' | paste -sd, -)
    if [[ $got != "$2" ]]; then
        echo "$1 expected counts $2, got $got" >&2
        exit 1
    fi
}
reject() {
    local input=$1 prior=$2
    shift 2
    if run rejected "$input" 2 --prior-fqcl "$prior" --damage off "$@" 2>error; then
        echo "Unexpected prior acceptance for $input and $prior" >&2
        exit 1
    fi
    test ! -e rejected.fq
    test ! -e rejected.gz
}

# N and A share the packed representation. Reverse complements start as
# separate multi-copy groups, then merge on replay with strand grouping.
awk '
function rc(s, i,x) {
    for (i=length(s); i; --i) x=x substr("TGCA",index("ACGT",substr(s,i,1)),1)
    return x
}
function flip(s,i) {return substr(s,1,i-1) rc(substr(s,i,1)) substr(s,i+1)}
function put(f,id,s,n,q, i) {
    for (i=1;i<=n;++i) printf "@%s.%d note\n%s\n+\n%s\n",id,i,s,substr(q,1,length(s)) >f
}
BEGIN {
    s="CAGCAAGCTGACCCGTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT"
    for(i=1;i<=length(s);++i) { high=high "I"; low=low "+" }
    put("input","first",s,31,high)
    put("input","reverse",rc(s),4,high)
    put("input","same","N" substr(s,2,24),1,high)
    put("input","same","A" substr(s,2,24),2,high)
    put("swap","before",s,2,high)
    put("swap","other",substr(s,1,25),1,high)
    put("swap","after","T" substr(s,2),1,low)
    x=flip(flip(s,25),35)
    put("tree","root",s,31,high)
    put("tree","child",x,2,low)
    put("tree","sibling",flip(s,19),1,low)
    put("tree","grandchild",flip(x,41),1,low)
}'
run base input 4 --damage off --no-revcomp --cluster-format base.fqcl
counts base 31,4,1,2
# The two 25-mers differ only at N/A. A singleton must retain ineligibility
# even though it would otherwise be eligible for a tiny FQCL block.
"$tool" view -i base.fqcl --bundle --end-k 12 --min-bundle-size 1 --json >bundles.json
"$tool" view -i base.fqcl --top-members 4 --end-k 12 --json >tops.json
"$tool" view -i base.fqcl --cluster 2 --json >root.json
perl -MJSON::PP -0777 -e '
    sub read_json { open(my $h, "<", shift) or die $!; return decode_json(<$h>) }
    my $b=read_json("bundles.json")->{data};
    die unless $b->{unkeyable_roots} == 1;
    my @ids=sort map { @{$_->{clusters}} } @{$b->{bundles}};
    die unless "@ids" eq "0 1 3";
    my $t=read_json("tops.json");
    die unless $t->{query}{args}{end_k} == 12;
    my %keys=map { $_->{cluster_id} => $_->{bundle_key} } @{$t->{data}{clusters}};
    die unless exists $keys{2} && !defined $keys{2} && defined $keys{3};
    my $root=read_json("root.json")->{data}{cluster};
    die unless exists $root->{parent_seq} && !defined $root->{parent_seq};
'
"$tool" view -i base.fqcl --dump-members |
    awk '$1 != NR-1 || $2 !~ /^fqdup:rep:v1:[0-9a-f]+$/ || length($2)!=45 {bad=1}
         END {exit (bad || NR!=4)}'
{ tail -n 12 base.fq; head -n 4 base.fq; } >reordered
run merged reordered 1 --damage off --prior-fqcl base.fqcl --cluster-format merged.fqcl
counts merged 35,1,2
run again merged.fq 4 --damage off --prior-fqcl merged.fqcl --no-error-correct
counts again 35,1,2
cmp merged.fq again.fq
run filtered base.fq 2 --damage off --prior-fqcl base.fqcl --min-length 30
counts filtered 35

head -n 12 base.fq >missing
{ cat missing; head -n 4 base.fq; } >repeated
sed '10s/^N/A/' base.fq >changed
sed '9s/note/other/' base.fq >header
sed '12s/^I/!/' base.fq >quality
for bad in missing repeated changed header quality; do
    reject "$bad" base.fqcl --min-length 30
done

# These are small, uncompressed v3 full blocks. Alter only the disposable
# payload, preserving footer offsets and their CRC. Legacy IDs remain viewable.
perl -0777 -pe 's/fqdup:rep:v1:/0000000000000/g or die' base.fqcl >legacy.fqcl
"$tool" view -i legacy.fqcl --dump-members >legacy.tsv
reject base.fq legacy.fqcl
perl -0777 -pe '
    my @ids=/(fqdup:rep:v1:[0-9a-f]{32})/g;
    die unless @ids==4;
    s/\Q$ids[1]\E/$ids[0]/ or die
' base.fqcl >ambiguous.fqcl
reject base.fq ambiguous.fqcl
perl -0777 -pe '
    $start=16+unpack("Q<",substr($_,8,8));
    die unless ord(substr($_,$start+4,1)) == 0;
    substr($_,$start+5+12,4)=pack("V",0xffffffff)
' base.fqcl >overflow.fqcl
reject base.fq overflow.fqcl --no-error-correct

# The later damage-selected row moves behind the other cluster in FASTQ.
for p in 1 4; do
    run "swap$p" swap "$p" --no-revcomp --library-type ds --damage collapse \
        --damage-dmax 0.2 --damage-lambda 1 --cluster-format "swap$p.fqcl"
    counts "swap$p" 1,3
    grep -q '^@after\.' "swap$p.fq"
    run "back$p" "swap$p.fq" 1 --damage off --prior-fqcl "swap$p.fqcl"
    counts "back$p" 1,3
done

# Two edits to a child of mass two, one sibling and one grandchild.
# Verify the actual v3 wire fields, including n_after_damage (absent in JSON).
check_tree() {
perl -0777 -e '
    my $b=<>;
    my $p=16+unpack("Q<",substr($b,8,8));
    die "expected full block" unless ord(substr($b,$p+4,1)) == 0;
    $p+=5;
    my ($mass,$groups,$length)=unpack("V3",substr($b,$p+12,12));
    die "incorrect membership" unless $mass==35 && $groups==4 && $length==60;
    my $packed=substr($b,$p+24,15);
    my $root=unpack("B*", $packed);
    $root=~s/(..)/substr("ACGT",oct("0b".$1),1)/ge;
    my $s="CAGCAAGCTGACCCGTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT";
    my $reverse=reverse $s;
    $reverse=~tr/ACGT/TGCA/;
    die "wrong root" unless $root eq $s || $root eq $reverse;
    $p+=24+int(($length+3)/4);
    my ($qual,$edges)=unpack("V2",substr($b,$p,8));
    die "incorrect edit count" unless !$qual && $edges==4;
    $p+=8;
    my %node=(0=>1);
    my %at;
    for (1..$edges) {
        my ($from,$to,$pos,$ref,$alt,$n)=unpack("VVvCCV",substr($b,$p,16));
        $p+=20;
        die "invalid tree" unless $node{$from} && !$node{$to}++;
        die "wrong bases" unless substr($root,$pos,1) eq substr("ACGT",$ref,1)
            && ($ref ^ $alt)==3;
        $at{$pos}=[$from,$to,$n];
    }
    my ($sibling,$first,$second,$leaf)=$root eq $s ? (18,24,34,40) : (41,25,35,19);
    for ($sibling,$first,$second,$leaf) { die "missing edit $_" unless exists $at{$_} }
    die "wrong weight or topology" unless
        $at{$sibling}[0]==0 && $at{$sibling}[2]==1 &&
        $at{$first}[0]==0 && $at{$first}[2]==3 &&
        $at{$second}[0]==$at{$first}[1] && $at{$second}[2]==3 &&
        $at{$leaf}[0]==$at{$second}[1] && $at{$leaf}[2]==1;
' "$1"
}
tree_flags=(--damage off --errcor-legacy-veto --errcor-snp-threshold 0.9)
run corrected tree 2 --no-revcomp "${tree_flags[@]}" --cluster-format tree.fqcl
counts corrected 35
check_tree tree.fqcl
run canonical tree 1 "${tree_flags[@]}" --cluster-format canonical.fqcl
counts canonical 35
check_tree canonical.fqcl
run restored corrected.fq 1 --damage off --prior-fqcl tree.fqcl
counts restored 35
run current corrected.fq 2 --damage off --prior-fqcl tree.fqcl --cluster-format current.fqcl
counts current 35
run replayed current.fq 1 --damage off --prior-fqcl current.fqcl
counts replayed 35
