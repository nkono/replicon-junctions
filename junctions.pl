#!/usr/bin/env perl
use v5.16;
use strict;
use warnings;
use Getopt::Long qw(GetOptions Configure);
use File::Basename qw(basename);
use File::Temp qw(tempdir);

# A segment is identified by its parent read and zero-based offset.
# All genomic coordinates below are one-based SAM POS values.
my $usage = <<'USAGE';
Usage:
  perl junctions.pl split  --mode legacy|primary reads.fa > segments.fa
  perl junctions.pl call   --mode legacy|primary --chr NAME --plasmids SX=NAME,SM=NAME --out PREFIX input.sam
  perl junctions.pl replay --tags SM,SX,SA,SG --out PREFIX input.res
Use - as input for stdin. Input must be plain text. Split takes FASTA or
four-line FASTQ. Call takes SAM in BWA output order, including unmapped
segments. Replay takes archived read assignments. See README.md.
USAGE
my $cmd = shift // '';
my ($mode, $chr, $plasmids, $out, $tags, $help);
Configure(qw(no_auto_abbrev no_ignore_case));
GetOptions('mode=s'=>\$mode, 'chr=s'=>\$chr, 'plasmids=s'=>\$plasmids,
           'out=s'=>\$out, 'tags=s'=>\$tags, 'help|h'=>\$help) or die $usage;
if ($help or $cmd =~ /^(-h|--help)$/) { print $usage; exit }
die $usage unless @ARGV == 1 && $cmd =~ /^(split|call|replay)$/;
my $path = shift;
my $input;
if ($path eq '-') { $input = \*STDIN }
else { open $input, '<', $path or die "Cannot read $path: $!\n" }
my $step = 2000;
my $minimum = 10000;
die $usage if $cmd ne 'replay' && ($mode // '') !~ /^(legacy|primary)$/;
my $legacy = ($mode // '') eq 'legacy';

sub split_reads {
    my ($in) = @_;
    my ($id, $seq, %ids);
    my $emit = sub {
        return unless defined $id;
        die "Duplicate, empty or invalid read: $id\n" if $ids{$id}++ ||
            $id !~ /\A[!-?A-~]{1,240}\z/ || $seq !~ /\A[a-zA-Z]+\z/;
        return if length($seq) < $minimum;
        my $end = length($seq) - ($legacy ? 1 : 0);
        for (my $i=0; $i+$step <= $end; $i+=$step) {
            print ">$id|$i\n", substr($seq,$i,$step), "\n" or die "Write: $!\n";
        }
    };
    my $line = <$in> // die "Empty read file\n";
    if ($line =~ /^>/) {
        do {
            $line =~ s/\r?\n\z//;
            if ($line =~ /^>(\S+)/) {
                my $name = $1;
                $emit->();
                ($id,$seq) = ($name,'');
            } else { $seq .= $line }
        } while (defined($line = <$in>));
        $emit->();
    } else {
        do {
            die "Expected FASTQ read name at line $.\n" unless $line =~ /^\@(\S+)/;
            $id = $1;
            $seq = <$in>;
            my $plus = <$in>;
            my $qual = <$in>;
            die "Truncated or malformed FASTQ for $id\n" unless defined $qual && $plus =~ /^\+/;
            s/\r?\n\z// for ($seq,$qual);
            die "Quality length mismatch for $id\n" unless length($seq) == length($qual);
            $emit->();
        } while (defined($line = <$in>));
    }
    close STDOUT or die "Write: $!\n";
}
if ($cmd eq 'split') {
    die $usage if defined($out) || defined($tags) || defined($chr) || defined($plasmids);
    split_reads($input);
    exit;
}
die $usage unless defined($out) && length($out);
my (%refs, %known);
sub register_tag {
    my ($tag) = @_;
    die "Expected unique two-letter upper-case tags other than GE\n"
        if $tag !~ /^[A-Z]{2}$/ || $tag eq 'GE' || $known{$tag}++;
}
if ($cmd eq 'call') {
    die $usage unless defined($chr) && length($chr) && length($plasmids // '') && !defined($tags);
    $refs{$chr} = 'GE';
    for (split /,/, $plasmids, -1) {
        my ($tag,$name) = split /=/, $_, 2;
        die "Expected distinct TAG=reference names\n" if !length($name // '') || exists $refs{$name};
        register_tag($tag);
        $refs{$name} = $tag;
    }
} else {
    die $usage if defined($mode) || defined($plasmids) || defined($chr) || !length($tags // '');
    register_tag($_) for split /,/, $tags, -1;
}
my @tags = sort keys %known;
my @suffix = qw(junctions.tsv counts.tsv plot.csv);
push @suffix, 'res' if $cmd eq 'call';
my %files;
my $tmp = tempdir("$out.tmp-XXXXXXXX", CLEANUP=>1);
for my $s (@suffix) {
    die "Output already exists: $out.$s\n" if -e "$out.$s" || -l "$out.$s";
    open $files{$s}, '>', "$tmp/$s" or die "Open $s: $!\n";
}
my $edges = $files{'junctions.tsv'};
print $edges join("\t", qw(read_id left_offset chromosome_pos plasmid plasmid_pos)), "\n";
my (%wide, %count, %unique, %seen);
my ($nread,$ncandidate,$nedge,$ncollision) = (0,0,0,0);

# Consume the same ordered assignments for new alignments and archived results.
# An empty field is an unassigned segment and interrupts adjacency.
sub record {
    my ($id,$fields,$reported) = @_;
    my ($p,$g) = (0,0);
    my @hits;
    for my $field (@$fields) {
        if (!length $field) { push @hits, undef; next }
        my @options = split /,/, $field, -1;
        my $first;
        for my $entry (@options) {
            die "Invalid assignment for $id: $entry\n" unless $entry =~ /^([A-Z]{2})([1-9]\d*)$/;
            my ($tag,$pos) = ($1,$2);
            die "Missing tag $tag in --tags\n" unless $tag eq 'GE' || $known{$tag};
            die "Ambiguous chromosome assignment for $id\n" if $tag eq 'GE' && @options != 1;
            $first //= [$tag,$pos];
        }
        push @hits, $first;
        if ($first->[0] eq 'GE') { ++$g } else { ++$p }
    }
    my $pct = ($g+$p) ? 100*$p/($g+$p) : 0;
    if (defined $reported) {
        die "Incorrect plasmid percentage for $id\n"
            unless $reported =~ /^\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$/ && abs($pct-$reported) < 0.0001;
    }
    return if $pct < 5 || $pct > 95;
    ++$ncandidate;
    if (my $res = $files{'res'}) {
        print $res $id, "\t", join('|',@$fields), "|\t", $pct, "\n";
    }
    my %supported;
    for my $i (1..$#hits) {
        my ($left,$right) = @hits[$i-1,$i];
        next unless $left && $right;
        ($left,$right) = ($right,$left) if $right->[0] eq 'GE';
        next unless $left->[0] eq 'GE' && $right->[0] ne 'GE';
        my ($x,$tag,$y) = ($left->[1],@$right);
        print $edges join("\t",$id,($i-1)*$step,$x,$tag,$y), "\n";
        ++$count{$tag};
        ++$unique{$tag} unless $supported{$tag}++;
        ++$nedge;
        ++$ncollision if exists $wide{$x}{$tag};
        $wide{$x}{$tag} = $y;  # Historical wide CSV keeps the last value.
    }
}

sub replay {
    my ($in) = @_;
    while (<$in>) {
        s/\r?\n\z//;
        next if /^\s*$/;
        my ($id,$seq,$pct,@extra) = split /\t/, $_, -1;
        die "Malformed .res row $.\n" unless defined($pct) && !@extra &&
            $id =~ /^[!-~]+$/ && $seq =~ s/\|\z//;
        die "Repeated read ID $id\n" if $seen{$id}++;
        ++$nread;
        my @fields = split /\|/, $seq, -1;
        record($id,\@fields,$pct);
    }
}


# Reconstruct the 2 kb historical chromosome chain. Keep each current
# hit once even if several preceding hits match, preserving SAM order.
sub legacy_fields {
    my ($bins,$final) = @_;
    my $ge = 0;
    for my $i (1..$#$bins) {
        ++$ge if grep { $_->[0] eq 'GE' } @{$bins->[$i]};
    }
    my $min = $final ? 2 : 3;
    return unless $ge >= $min && $#$bins - $ge >= $min;
    my (@assigned, @previous);
    for my $i (0..$#$bins) {
        my (@plasmid,@current);
        my $limit = ($#$bins - $i) * $step;
        for my $hit (@{$bins->[$i]}) {
            my ($tag,$pos,$flag) = @$hit;
            if ($tag ne 'GE') { push @plasmid, $tag.$pos; next }
            if (!@previous) { push @current, $pos; next }
            my $accepted;
            for my $prev (@previous) {
                my $delta = $flag == 0 ? $pos-$prev : $prev-$pos;
                next unless 0 < $delta && $delta < $limit;
                $assigned[$i-1] = 'GE'.$prev;
                $assigned[$i] = 'GE'.$pos;
                $accepted = 1;
            }
            push @current, $pos if $accepted;
        }
        $assigned[$i] //= join(',',@plasmid);
        @previous = @current;
    }
    return \@assigned;
}

sub process_read {
    my ($id,$bins,$final) = @_;
    ++$nread;
    die "Repeated or out-of-order read ID $id\n" if $seen{$id}++;
    for my $bin (@$bins) {
        die "Expected a primary SAM record for each segment of $id (keep unmapped records)\n"
            unless defined($bin) && $bin->{primary} == 1;
    }
    my @mapped = map { $_->{hits} } @$bins;
    if ($legacy) {
        my $fields = legacy_fields(\@mapped,$final);
        record($id,$fields) if $fields;
    } else {
        my @fields = map { @$_ ? $_->[0][0].$_->[0][1] : '' } @mapped;
        record($id,\@fields);
    }
}

sub read_sam {
    my ($in) = @_;
    my ($current,@bins);
    while (<$in>) {
        next if /^\@/;
        my ($name,$flag,$ref,$pos,undef,undef,undef,undef,undef,undef,$qual) = split /\t/, $_, 12;
        die "Invalid SAM line $.\n" unless defined $qual && $flag =~ /^\d+$/ &&
            $pos =~ /^\d+$/ && $name =~ /^([!-?A-~]+)\|(\d+)$/;
        my ($id,$offset) = ($1,0+$2);
        if (defined($current) && $id ne $current) {
            process_read($current,\@bins,0);
            @bins = ();
        }
        $current = $id;
        my $i = $offset/$step;
        die "Missing or unsorted segment of $id at offset $offset\n"
            if $offset % $step || $i > @bins || $i < $#bins;
        my $bin = $bins[$i] //= {primary=>0,hits=>[]};
        if ($flag & 0x900) { next unless $legacy }
        else { ++$bin->{primary} }
        next if $flag & 4;
        die "Undeclared or invalid mapping at line $.: $ref\n" unless $pos && exists $refs{$ref};
        push @{$bin->{hits}}, [$refs{$ref},$pos,$flag];
    }
    process_read($current,\@bins,1) if defined $current;
    die "No SAM records\n" unless $nread;
}

if ($cmd eq 'replay') { replay($input) } else { read_sam($input) }
my $summary = $files{'counts.tsv'};
print $summary "plasmid\ttransitions\tunique_reads\n";
for my $tag (@tags) {
    print $summary join("\t",$tag,$count{$tag} // 0,$unique{$tag} // 0), "\n";
}
my $csv = $files{'plot.csv'};
my $source = basename($cmd eq 'replay' ? $path : "$out.res");
$source =~ s/"/""/g;
$source = qq{"$source"} if $source =~ /[",\r\n]/;
print $csv $source, "\nPos,", join(',',@tags), "\n";
for my $x (sort keys %wide) {
    print $csv join(',', $x, map { $wide{$x}{$_} // '' } @tags), "\n";
}
for my $s (@suffix) { close $files{$s} or die "Cannot write $s: $!\n" }
for my $s (@suffix) {
    link "$tmp/$s", "$out.$s" or die "Cannot publish $out.$s: $!\n";
}
warn "Wide CSV overwrote $ncollision repeated cells. Use junctions.tsv for all events.\n" if $ncollision;
print STDERR "input_reads=$nread retained_reads=$ncandidate transitions=$nedge repeated_cells=$ncollision\n";
