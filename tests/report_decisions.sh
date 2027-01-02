#!/usr/bin/env bash
# Focused decision and reporting checks. No external reads or fitted model needed.
set -euo pipefail
export LC_ALL=C
tool=$(realpath "$1")
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"

# Invalid values must fail before opening the destination, including for
# inactive channels and before resolving negative 3' defaults.
printf 'preserve\n' >original
cp original rejected.fq
reject() {
    local rc=0
    "$tool" gen -n 1 -o rejected.fq "$@" >gen.log 2>&1 || rc=$?
    if [[ $rc != 1 ]] || ! grep -Fq -- "$1" gen.log; then
        echo "Expected rejection of $* (exit $rc)" >&2
        cat gen.log >&2
        exit 1
    fi
    cmp original rejected.fq
}
for opt in --gc --f-damaged --bg-ct --bg-ga --oxog --depur \
           --dmg5-max --dmg5-lambda --dmg3-ga-max --dmg3-ga-lambda \
           --dmg3-ct-max --dmg3-ct-lambda; do
    reject "$opt" nan
done
reject --reads 1e6
reject --reads 18446744073709551616
reject --seed -1
reject --read-len 12bp
reject --q-score 10.1
reject --dmg3-ct-max -inf
reject --dmg3-ga-lambda -inf
reject --dmg5-lambda inf
reject --bg-ga 0.1junk
reject --gc 1e999
reject --dmg3-ga-max 1.1
reject --dmg3-ct-lambda 0
"$tool" gen -n 12 --lib-type ss --gc 1 --f-damaged 1 -o default.fq
"$tool" gen -n 12 --lib-type ss --gc 1 --f-damaged 1 -o auto.fq \
    --dmg3-ct-max -2 --dmg3-ct-lambda -2 --dmg3-ga-max -2 --dmg3-ga-lambda -2
cmp default.fq auto.fq

# Force a merge with a second copy of an equal numeric ID in a later chunk.
awk '
function record(id) { print "@" id "\n" seq "\n+\n" qual }
BEGIN {
    for (i=0; i<64; i++) { seq=seq "A"; qual=qual "I" }
    record("r18446744073709551616"); record("r02"); record("r000")
    record("r"); record("r0"); record("r10"); record("r18446744073709551617")
    for (i=0; i<1600; i++) record("z")
    record("r2"); record("r18446744073709551615"); record("r00018446744073709551616")
    record("r10000000000000000000000000000000000000000")
}' >ids.fq
"$tool" sort -N -i ids.fq -o sorted.fq --max-memory 1M -p 2 -t .
awk 'NR%4 == 1 {if ($1 == "@z") n++; else {if (n) exit 1; print $1}} END {if(n!=1600) exit 1}' \
    sorted.fq >actual
diff -u - actual <<'ORDER'
@r
@r000
@r0
@r02
@r2
@r10
@r18446744073709551615
@r18446744073709551616
@r00018446744073709551616
@r18446744073709551617
@r10000000000000000000000000000000000000000
ORDER

# Minimal FQCL v3 full blocks. Encode scores by their float bits to exercise
# a very small positive value, NaN, zero, a negative value and both infinities.
perl -MCompress::Zlib=crc32 - >tiny.fqcl <<'FIXTURE'
use strict;
use warnings;
my $magic = 0x4c434651;
my $file = pack("VVQ<", $magic, 3, 2) . "{}";
my ($index, $id) = ("", 0);
sub cluster {
    my ($members, $length, @changes) = @_;
    my ($bases, $edges, $node) = ("00" x $length, "", 0);
    for my $edit (@changes) {
        my ($pos, $ref, $alt, $score) = @$edit;
        substr($bases, 2*$pos, 2) = sprintf("%02b", $ref);
        $edges .= pack("VVvCCVV", 0, ++$node, $pos, $ref, $alt, 1, $score);
    }
    my $block = pack("CQ<V4", 0, $id++, 0, $members, $members, $length)
              . pack("B*", $bases) . pack("VV", 0, $node) . $edges . ("\0" x 20);
    $index .= pack("Q<", length $file);
    $file .= pack("V", length $block) . $block;
}
cluster(8, 7, [0,2,0,0x33000000], [6,1,3,0x7fc00000]);
cluster(5, 32, [14,1,3,0], [15,1,3,0xbf800000], [16,2,0,0x7f800000], [17,2,0,0xff800000]);
cluster(12, 24);
print $file, $index, pack("Q<VV", $id, crc32($index), $magic);
FIXTURE

view() { "$tool" view -i tiny.fqcl "$@"; }
for bad in '--cluster -1' '--staircase 0.9' '--end-k 0' '--end-k 1x' '--min-bundle-size -2' \
           '--top-members 1e3' '--top-edges 0' '--bundle-staircase 1z' '--bundle-staircase 0x'; do
    read -r opt token <<<"$bad"
    if view "$opt" "$token" >unexpected 2>why; then exit 1; fi
    grep -Fq "invalid or missing value for $opt" why
    test ! -s unexpected
done
view --cluster 0 --json >short.json
view --cluster 1 --json >long.json
view --bundle --end-k 1 --min-bundle-size 1 --json >bundles.json
view --top-edges 2 --end-k 1 --json >top.json
view --top-edges 2 --end-k 1 --html report.html
perl -MJSON::PP - <<'CHECK'
use strict;
use warnings;
sub read_file { open my $fh, "<", shift or die $!; local $/; return scalar <$fh> }
sub data { return decode_json(read_file(shift))->{data} }
my $short = data("short.json")->{cluster}{edges};
my $long = data("long.json")->{cluster}{edges};
die "short windows" unless $short->[0]{damage_like} && $short->[1]{damage_like};
die "15 bp boundaries" unless join("", map {0+$_->{damage_like}} @$long) eq "1001";
die "tiny score lost" unless $short->[0]{score_evaluated} && $short->[0]{score} > 0;
die "finite scores" unless $long->[0]{score_evaluated} && $long->[0]{score} == 0
                       && $long->[1]{score_evaluated} && $long->[1]{score} == -1;
for ($short->[1], $long->[2], $long->[3]) {
    die "nonfinite score" if defined $_->{score} || $_->{score_evaluated};
}
my $html = read_file("report.html");
my ($inline) = $html =~ /^\s*top_members: (\{.*\}),$/m or die "missing ranking";
my $top = decode_json($inline);
die "HTML end-k" unless $top->{query}{args}{end_k} == 1;
die "HTML ranking" unless $top->{query}{mode} eq "top_edges" && $top->{data}{by} eq "edges";
my %key = map { $_->{clusters}[0] => $_->{bundle_key} } @{data("bundles.json")->{bundles}};
for my $result ($top->{data}, data("top.json")) {
    my @hits = @{$result->{clusters}};
    die "edge order" unless join(",", map {$_->{cluster_id}} @hits) eq "1,0";
    for (@hits) { die "end-k" unless $_->{bundle_key} eq $key{$_->{cluster_id}} }
}
die "window mismatch" unless $html =~ /end_window: 15,/ && $html =~ /const DAMAGE_MASK = window\.FQCL_DATA\.end_window;/;
die "score help" unless $html =~ /only scored edges/ && $html =~ /prior odds/
                    && $html !~ /for all absorbed edges|more likely a true PCR duplicate/;
CHECK
