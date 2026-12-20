#!/usr/bin/env perl
use v5.16;
use strict;
use warnings;
use Test::More;
use File::Temp qw(tempdir);
use FindBin qw($Bin);

my $tmp = tempdir(CLEANUP => 1);
sub write_input {
    my ($name, @lines) = @_;
    open my $fh, '>', "$tmp/$name" or die $!;
    print {$fh} @lines;
    close $fh or die $!;
    return "$tmp/$name";
}
sub read_output {
    open my $fh, '<', $_[0] or die "$_[0]: $!";
    local $/;
    return scalar <$fh>;
}
sub run {
    my ($script, @args) = @_;
    open my $fh, '-|', $^X, "$Bin/$script.pl", @args or die $!;
    local $/;
    my $out = <$fh>;
    close $fh or die "$script failed with status $?";
    return $out;
}

my $seq = 'ACGT' x 2500;
my $fa = write_input('reads.fa', ">short\n", substr($seq, 1), "\n>exact\n$seq\n");
my $fq = write_input('reads.fq', "\@extra\n${seq}A\n+\n", 'I' x 10001, "\n");
for my $mode (qw(legacy primary)) {
    my $out = run('junctions', 'split', '--mode', $mode, $fa);
    my @names = $out =~ /^>(.+)$/mg;
    my $last = $mode eq 'legacy' ? 3 : 4;
    is_deeply(\@names, [map { 'exact|' . (2000 * $_) } 0 .. $last], "$mode length boundary and offsets");
    my @chunks = $out =~ /^([ACGT]+)$/mg;
    is_deeply([map { length } @chunks], [(2000) x ($last + 1)], "$mode complete segments");
}
like(run('junctions', 'split', '--mode', 'legacy', $fq), qr/^>extra\|8000$/m, 'FASTQ with one trailing base');

# Each boundary case has a single switch. Empty segments break adjacency.
my $res = write_input('example.res',
    "switch\tGE123|SX341,SA450|GE567|\t33.3333333333333\n",
    "gap\tGE22||SX54|\t50\n",
    "low\t",   "GE101|" x 19, "SA51|\t5\n",
    "high\t",  "SA52|"  x 19, "GE102|\t95\n",
    "under\t", "GE103|" x 24, "SA53|\t4\n",
    "over\t",  "SA54|"  x 24, "GE104|\t96\n");
my $prefix = "$tmp/replay";
run('junctions', 'replay', '--tags', 'SA,SX', '--out', $prefix, $res);
my $j = read_output("$prefix.junctions.tsv");
like($j, qr/^switch\t0\t123\tSX\t341$/m, 'first plasmid hit');
like($j, qr/^switch\t2000\t567\tSX\t341$/m, 'reverse transition');
unlike($j, qr/^(?:gap|under|over)\t/m, 'no gap bridging or out-of-range fractions');
is(read_output("$prefix.counts.tsv"),
   "plasmid\ttransitions\tunique_reads\nSA\t2\t2\nSX\t2\t1\n", 'inclusive 5-95% and distinct read counts');
like(read_output("$prefix.plot.csv"), qr/^123,,341$/m, 'wide coordinate output');

# A secondary and a supplementary hit must not alter the primary assignment.
my $sam = write_input('reads.sam',
    "\@HD\tVN:1.6\tSO:unsorted\n\@SQ\tSN:chr\tLN:20000\n\@SQ\tSN:plasmid\tLN:20000\n",
    (map { "mol|$_\t0\tchr\t101\t60\t2000M\t*\t0\t0\t*\t*\n" } (0, 2000)),
    (map { "mol|2000\t$_\tplasmid\t401\t20\t2000M\t*\t0\t0\t*\t*\n" } (256, 2048)),
    "mol|4000\t0\tplasmid\t301\t60\t2000M\t*\t0\t0\t*\t*\n",
    "mol|6000\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n",
    "mol|8000\t0\tchr\t201\t60\t2000M\t*\t0\t0\t*\t*\n");
run('junctions', 'call', '--mode', 'primary', '--chr', 'chr', '--plasmids', 'SX=plasmid',
    '--out', "$tmp/primary", $sam);
is(read_output("$tmp/primary.junctions.tsv"),
   "read_id\tleft_offset\tchromosome_pos\tplasmid\tplasmid_pos\nmol\t2000\t101\tSX\t301\n",
   'only adjacent primary hits contribute');
my $svg = run('plot', '--tags', 'SX', '--xmax', 1000, '--ymax', 500,
              "A & B=$prefix.junctions.tsv", "C=$tmp/primary.junctions.tsv");
like($svg, qr/<svg\b.*A &amp; B.*pSYSX.*<\/svg>/s, 'labeled SVG panels with XML escaping');
unlike($svg, qr/pSYSA/, 'plot tag filter');

# Legacy chromosome assignments need an ordered pair and the screen omits
# offset zero. Its exception for the final input read is order dependent.
sub fragment_sam {
    my ($id,@hits) = @_;
    my $s = '';
    for my $i (0..$#hits) {
        my ($flag,$name,$pos) = @{$hits[$i]};
        $s .= join("\t", "$id|".($i*2000), $flag,$name,$pos,60,'2000M','*',0,0,'*','*')."\n";
    }
    return $s;
}
my @fwd = (map { [0,'chr',$_] } (1001,3001,5001,7001));
my @rev = (map { [16,'chr',$_] } (7001,5001,3001,1001));
my @pls = (map { [0,'plasmid',$_] } (201,2201,4201));
my $legacy = write_input('legacy.sam',
    fragment_sam('forward',@fwd,@pls),
    fragment_sam('reverse',@rev,@pls),
    fragment_sam('short',@fwd[0..2],@pls[0..1]),
    fragment_sam('terminal',@pls,@pls,[0,'chr',111],[0,'chr',2111],[0,'chr',4111]),
    fragment_sam('final',@fwd[0..2],@pls[0..1]));
run('junctions','call','--mode','legacy','--chr','chr','--plasmids','SX=plasmid',
    '--out',"$tmp/historical",$legacy);
my $legacy_tsv = read_output("$tmp/historical.junctions.tsv");
like($legacy_tsv,qr/^forward\t6000\t7001\tSX\t201$/m,'forward chromosome chain');
like($legacy_tsv,qr/^reverse\t6000\t1001\tSX\t201$/m,'reverse chromosome chain');
unlike($legacy_tsv,qr/^short\t/m,'ordinary legacy prescreen');
like($legacy_tsv,qr/^final\t4000\t5001\tSX\t201$/m,'legacy final-read exception');
unlike($legacy_tsv,qr/^terminal\t/m,'legacy terminal-coordinate bound');
run('junctions','replay','--tags','SX','--out',"$tmp/again","$tmp/historical.res");
is(read_output("$tmp/again.junctions.tsv"),$legacy_tsv,'assignments round trip');
my $dups = write_input('dups.res',"r1\tGE100|SX200|\t50\nr2\tGE100|SX201|\t50\n");
run('junctions','replay','--tags','SX','--out',"$tmp/dups",$dups);
like(read_output("$tmp/dups.counts.tsv"),qr/^SX\t2\t2$/m,'coordinate collision preserves both events');
like(read_output("$tmp/dups.plot.csv"),qr/^100,201$/m,'legacy CSV uses last value');
done_testing();
