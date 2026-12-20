#!/usr/bin/env perl
use v5.16;
use strict;
use warnings;
use Encode qw(decode FB_CROAK);
use Getopt::Long qw(GetOptions);

my $usage = <<'HELP';
Usage: perl plot.pl [--tags SM,SX,SA,SG] [--xmax BP] [--ymax BP]
                    'Label=sample.junctions.tsv' [...] > map.svg
Each input is a separate panel. The two axes are shared across all panels.
Limits are in bp. Labels on the plot are in kbp. By default, show all tags
and infer limits from the plotted points. Input panel labels must be UTF-8.
HELP
my ($tags, $xmax, $ymax, $help);
GetOptions('tags=s' => \$tags, 'xmax=s' => \$xmax, 'ymax=s' => \$ymax,
           'help|h' => \$help) or die $usage;
if ($help) { print $usage; exit 0 }
die $usage unless @ARGV;
for ($xmax, $ymax) {
    die "Limits must be positive integers in bp\n" if defined && !/\A[1-9][0-9]{0,14}\z/;
}

sub xml {
    my ($s) = @_;
    $s =~ s/&/&amp;/g;
    $s =~ s/</&lt;/g;
    $s =~ s/>/&gt;/g;
    $s =~ s/"/&quot;/g;
    $s =~ s/'/&apos;/g;
    return $s;
}

my $tag_re = qr/\A[A-Za-z0-9][A-Za-z0-9_.-]{0,31}\z/;
my (@legend, %keep, @panels);
if (defined $tags) {
    @legend = split /,/, $tags, -1;
    die "Expected comma-separated tags\n" unless @legend;
    for (@legend) {
        die "Invalid or duplicate tag in --tags\n" unless /$tag_re/ && !$keep{$_}++;
    }
}
my ($mx, $my) = (0, 0);
my $header = join "\t", qw(read_id left_offset chromosome_pos plasmid plasmid_pos);
for my $arg (@ARGV) {
    my ($raw, $path) = split /=/, $arg, 2;
    die $usage unless defined $path && length $path;
    my $label = decode('UTF-8', $raw, FB_CROAK);
    die "Invalid panel label\n" if $label !~ /\S/ || $label =~ /[\p{Cc}\x{FFFE}\x{FFFF}]/;
    open my $fh, '<:raw', $path or die "Cannot read $path: $!\n";
    my $first = <$fh> // '';
    $first =~ s/\r?\n\z//;
    die "$path: expected a junctions.tsv header\n" unless $first eq $header;
    my @points;
    while (<$fh>) {
        s/\r?\n\z//;
        my ($id, $offset, $x, $tag, $y, @extra) = split /\t/, $_, -1;
        die "$path line $.: invalid junction row\n"
            unless defined $y && !@extra && $id =~ /\A[!-~]+\z/ && $tag =~ /$tag_re/
                && !grep { !/\A[0-9]{1,15}\z/ } ($offset, $x, $y);
        next if defined $tags && !$keep{$tag};
        die "$path line $.: point exceeds an axis limit\n"
            if (defined $xmax && $x > $xmax) || (defined $ymax && $y > $ymax);
        push @legend, $tag unless $keep{$tag}++;
        $mx = $x if $x > $mx;
        $my = $y if $y > $my;
        push @points, [$x, $tag, $y];
    }
    close $fh or die "$path: $!\n";
    push @panels, [$label, \@points];
}

# Use integral bp internally, including for the tick marks.
sub scale {
    my ($limit, $observed) = @_;
    my $end = $limit // ($observed || 1000);
    my $unit = 1;
    $unit *= 10 while $end > 50 * $unit;
    my ($step) = grep { $_ * 8 >= $end } map { $_ * $unit } (1, 2, 5, 10);
    return ($limit // (int(($end + $step - 1) / $step) * $step), $step);
}
my ($xend, $dx) = scale($xmax, $mx);
my ($yend, $dy) = scale($ymax, $my);
my %style = (SM => ['#8151ad', 'triangle'], SX => ['#2869c5', 'circle'],
             SA => ['#d8790e', 'square'], SG => ['#cf3342', 'diamond']);
my @other = ('#00836e', '#965780', '#31788f', '#876c26', '#50686a');
my $n = 0;
for (@legend) { $style{$_} //= [$other[$n++ % @other], 'circle'] }
sub mark {
    my ($tag, $x, $y, $size) = @_;
    my ($fill, $shape) = @{$style{$tag}};
    my %symbol = (circle => '<circle r="1"/>', square => '<rect x="-.9" y="-.9" width="1.8" height="1.8"/>',
                  diamond => '<path d="M0 -1.25 1.25 0 0 1.25 -1.25 0Z"/>',
                  triangle => '<path d="M0 -1.25 1.15 0.85 -1.15 0.85Z"/>');
    printf qq{<g transform="translate(%.3f %.3f) scale(%s)" fill="%s">%s</g>\n},
        $x, $y, $size, $fill, $symbol{$shape};
}

my ($pw, $ph, $w, $h) = (540, 378, 416, 248);
my $cols = @panels > 1 ? 2 : 1;
my $width = $pw * $cols;
my $bottom = $ph * int((@panels + $cols - 1) / $cols);
my $slot = 110;
for (@legend) { $slot = 32 + 12 * length if 32 + 12 * length > $slot }
my $per_row = int($width / $slot);
my $height = $bottom + 12 + 26 * int((@legend + $per_row - 1) / $per_row);
binmode STDOUT, ':encoding(UTF-8)';
print qq{<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" viewBox="0 0 $width $height">\n},
      qq{<title>Chromosome and plasmid junction coordinates</title>\n},
      qq{<rect width="100%" height="100%" fill="white"/>\n},
      qq{<g font-family="Arial, Helvetica, sans-serif" font-size="13" fill="#20334a" text-anchor="middle">\n};
for my $i (0 .. $#panels) {
    my ($label, $points) = @{$panels[$i]};
    my $left = $pw * ($i % $cols) + 90;
    my $top = $ph * int($i / $cols) + 54;
    my $fit = length($label) > 25 ? ' textLength="405" lengthAdjust="spacingAndGlyphs"' : '';
    print qq{<g transform="translate($left $top)">\n},
          qq{<text x="208" y="-24" font-size="17" font-weight="bold"$fit>}, xml($label), "</text>\n";
    for (my $v = 0; $v <= $xend; $v += $dx) {
        my $x = $w * $v / $xend;
        my $tick = $v / 1000;
        print qq{<path d="M$x 0V$h" stroke="#dce3ea"/><text x="$x" y="269">$tick</text>\n};
    }
    for (my $v = 0; $v <= $yend; $v += $dy) {
        my $y = $h * (1 - $v / $yend);
        my $tick = $v / 1000;
        printf qq{<path d="M0 %.3fH$w" stroke="#dce3ea"/><text x="-10" y="%.3f" text-anchor="end">$tick</text>\n}, $y, $y + 4;
    }
    print qq{<path d="M0 0V$h H$w" fill="none" stroke="#536476"/>\n},
          qq{<text font-size="15" x="208" y="300">Chromosome position (kbp)</text>\n},
          qq{<text font-size="15" transform="translate(-65 124) rotate(-90)">Plasmid position (kbp)</text>\n},
          qq{<g fill-opacity="0.82">\n};
    for (@$points) { mark($_->[1], $w * $_->[0] / $xend, $h * (1 - $_->[2] / $yend), 2.8) }
    print "</g></g>\n";
}
for my $i (0 .. $#legend) {
    my $tag = $legend[$i];
    my $name = $tag =~ /\AS[MXAG]\z/ ? "pSY$tag" : $tag;
    my $row = int($i / $per_row);
    my $slots = @legend - $row * $per_row;
    $slots = $per_row if $slots > $per_row;
    my $x = ($width - $slots * $slot) / 2 + ($i % $per_row) * $slot + 15;
    my $y = $bottom + 11 + $row * 26;
    mark($tag, $x, $y, 4.6);
    printf qq{<text x="%.1f" y="%d" text-anchor="start" font-size="14">%s</text>\n}, $x + 12, $y + 5, xml($name);
}
print "</g></svg>\n";
