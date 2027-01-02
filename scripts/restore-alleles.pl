#!/usr/bin/env perl
# Replay original calls or copy proposals for disputed sites. Use the
# unmodified merged.fq in the directory that produced alleles.tsv.
use strict;
use warnings;
use Getopt::Long qw(GetOptions);
use File::Basename qw(dirname);
use File::Temp qw(tempfile);
use IO::Handle;
Getopt::Long::Configure(qw(no_auto_abbrev no_ignore_case));
my ($dir, $out, $consensus);
my $usage = "Usage: restore-alleles.pl --input-dir DIR --output NEW.fq [--copy-consensus]\n";
GetOptions('input-dir=s' => \$dir, 'output=s' => \$out, 'copy-consensus' => \$consensus)
    && !@ARGV && defined $dir && defined $out or die $usage;
die "Output already exists\n" if -e $out || -l $out;
open my $fq, '<:raw', "$dir/merged.fq" or die "merged.fq: $!\n";
open my $tsv, '<:raw', "$dir/alleles.tsv" or die "alleles.tsv: $!\n";
my $header = join("\t", qw(sequence_offset read_id length position observed observed_q
                          proposed proposed_q r1_q r2_q donors action));
(<$tsv> // '') eq "$header\n" or die "Unknown alleles.tsv format\n";
my ($tmp, $path) = tempfile('.alleles-XXXXXXXX', DIR => dirname($out), UNLINK => 1);
binmode $tmp;
my ($offset, $count) = (0, 0);
my $next = <$tsv>;
while (defined(my $h = <$fq>)) {
    $offset += length $h;
    my ($seq, $plus, $qual) = (scalar <$fq>, scalar <$fq>, scalar <$fq>);
    defined $qual && $h =~ /^\@/ && $plus eq "+\n" && $qual =~ /\n\z/ &&
        length($seq) == length($qual) or die "Malformed merged FASTQ at byte $offset\n";
    if (defined $next) {
        $next =~ /^(\d+)\t/ && $1 >= $offset or die "Unmatched allele offset near byte $offset\n";
        if ($1 == $offset) {
            $next =~ s/\n\z// or die "Incomplete allele row\n";
            my @v = split /\t/, $next, -1;
            my (undef, $id, $n, $pos, $old, $oq, $new, $nq, $q1, $q2, $copies, $action) = @v;
            @v == 12 && ($action eq 'applied' || $action eq 'retained') && $old =~ /^[ACGT]$/ && $new =~ /^[ACGT]$/ &&
                $old ne $new && !(grep { !/^\d+$/ } ($n, $pos, $oq, $nq, $q1, $q2, $copies)) &&
                $pos >= 1 && $pos <= $n && $copies > 0 && $oq <= 93 && $nq <= 93 &&
                $q1 <= 93 && $q2 <= 93 or die "Invalid allele row at byte $offset\n";
            my $applied = $action eq 'applied';
            my ($base, $q) = $applied ? ($new, $nq) : ($old, $oq);
            my ($name) = split /[ \t\r\n]/, substr($h, 1);
            $id eq $name && $n + 1 == length($seq) &&
                substr($seq, $pos-1, 1) eq $base && substr($qual, $pos-1, 1) eq chr(33+$q)
                or die "Allele row disagrees with FASTQ at byte $offset\n";
            if (!!$consensus != !!$applied) {
                substr($seq, $pos-1, 1) = $consensus ? $new : $old;
                substr($qual, $pos-1, 1) = chr(33+($consensus ? $nq : $oq));
                ++$count;
            }
            $next = <$tsv>;
        }
    }
    print {$tmp} $h, $seq, $plus, $qual or die "Write: $!\n";
    $offset += length($seq) + length($plus) + length($qual);
}
die "Unused allele rows\n" if defined $next;
!$fq->error && !$tsv->error or die "Input read error\n";
close $tmp or die "Close: $!\n";
link $path, $out or die "Publish $out: $!\n";
print STDERR "Changed $count calls in $out\n";
