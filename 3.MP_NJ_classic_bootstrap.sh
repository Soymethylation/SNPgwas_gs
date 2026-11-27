#!/usr/bin/env bash
set -euo pipefail

# 1.Parameters
VCF="$HOME/cly/Geno/MP/FQtoVCF/MP_Imp.vcf.gz"
OUT="$HOME/cly/Geno/MP/NJ_classic_bootstrap"
REPS="${REPS:-1000}"
WORKERS="${WORKERS:-8}"
SEED_BASE="${SEED_BASE:-20261110}"

mkdir -p "$OUT"/{input,main,repeats,logs}
VCF=$(realpath "$VCF")
OUT=$(realpath "$OUT")
exec > >(tee "$OUT/logs/pipeline.log") 2>&1

# 2.Sample aliases
bcftools query -l "$VCF" > "$OUT/input/samples.txt"
awk '{printf "S%06d\t%s\n",NR,$0}' "$OUT/input/samples.txt" > "$OUT/input/sample_map.tsv"
cut -f1 "$OUT/input/sample_map.tsv" > "$OUT/input/aliases.txt"
bcftools reheader -s "$OUT/input/aliases.txt" -o "$OUT/input/aliased.vcf.gz" "$VCF"
bcftools view -Ov -o "$OUT/input/source.vcf" "$OUT/input/aliased.vcf.gz"
N=$(awk '!/^#/ {n++} END {print n+0}' "$OUT/input/source.vcf")
# NJ trees
build_tree() {
    local input=$1 d=$2
    (
        cd "$d"
        VCF2Dis -InPut "$input" -OutPut distance.mat -Rand 1 -TreeMethod 1 \
            > VCF2Dis.log 2>&1
        fneighbor -datafile distance.mat -outfile neighbor.txt \
            -matrixtype s -treetype n -outtreefile tree.nwk -auto \
            > fneighbor.log 2>&1
    )
}
build_tree "$OUT/input/source.vcf" "$OUT/main"
run_rep() {
    local rep=$1 d seed
    printf -v d '%s/repeats/R%04d' "$OUT" "$rep"
    mkdir -p "$d"
    seed=$((SEED_BASE + rep))
    perl - "$OUT/input/source.vcf" "$N" "$seed" > "$d/bootstrap.vcf" <<'PERL'
use strict;
use warnings;
my ($input, $n, $seed) = @ARGV;
srand($seed);
my @weight = (0) x $n;
$weight[int(rand($n))]++ for 1 .. $n;
open my $fh, '<', $input or die "$input: $!\n";
my $i = 0;
while (my $line = <$fh>) {
    if ($line =~ /^#/) { print $line; next; }
    my $w = $weight[$i];
    print $line for 1 .. $w;
    $i++;
}
close $fh or die $!;
close STDOUT or die $!;
PERL
    build_tree "$d/bootstrap.vcf" "$d"
    rm -- "$d/bootstrap.vcf"
    printf 'Completed replicate %s/%s\n' "$rep" "$REPS"
}
pids=()
for ((rep=1; rep<=REPS; rep++)); do
    run_rep "$rep" &
    pids+=("$!")
    if (( ${#pids[@]} == WORKERS || rep == REPS )); then
        for pid in "${pids[@]}"; do
            wait "$pid"
        done
        pids=()
    fi
done
MERGED="$OUT/all_bootstrap_trees.nwk"
: > "$MERGED"
for ((rep=1; rep<=REPS; rep++)); do
    printf -v d '%s/repeats/R%04d' "$OUT" "$rep"
    cat "$d/tree.nwk" >> "$MERGED"
    printf '\n' >> "$MERGED"
done

# 3.Bootstrap support
perl - "$OUT/main/tree.nwk" "$MERGED" "$OUT/input/sample_map.tsv" "$OUT" <<'PERL'
use strict;
use warnings;
my ($mainfile, $bootfile, $mapfile, $out) = @ARGV;
open my $mf, '<', $mapfile or die $!;
my %name;
while (<$mf>) { chomp; my ($a, $b) = split /\t/, $_, 2; $name{$a} = $b; }
close $mf;
my @taxa = sort keys %name;
my %count;
my ($text, $pos);
sub parse_node {
    my $node = {children => []};
    if (substr($text, $pos, 1) eq '(') {
        $pos++;
        push @{$node->{children}}, parse_node();
        while (substr($text, $pos, 1) eq ',') { $pos++; push @{$node->{children}}, parse_node(); }
        $pos++;
    }
    pos($text) = $pos;
    if ($text =~ /\G([^(),:;]+)/gc) { $node->{label} = $1; $pos = pos($text); }
    pos($text) = $pos;
    if ($text =~ /\G:([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)/gc) {
        $node->{length} = $1; $pos = pos($text);
    }
    if (!@{$node->{children}}) {
        $node->{tips} = [$node->{label}];
    } else {
        $node->{tips} = [map { @{$_->{tips}} } @{$node->{children}}];
    }
    return $node;
}
sub parse_tree {
    ($text) = @_; $text =~ s/\s+//g; $pos = 0;
    my $root = parse_node();
    return $root;
}
sub split_key {
    my ($node) = @_;
    my %in = map { $_ => 1 } @{$node->{tips}};
    my @a = sort keys %in;
    my @b = grep { !$in{$_} } @taxa;
    return undef if @a < 2 || @b < 2;
    return join(',', @a) if @a < @b;
    return join(',', @b) if @b < @a;
    return join(',', @a) lt join(',', @b) ? join(',', @a) : join(',', @b);
}
sub visit {
    my ($node, $seen) = @_;
    my $key = split_key($node);
    $seen->{$key} = 1 if defined $key;
    visit($_, $seen) for @{$node->{children}};
}
open my $bf, '<', $bootfile or die $!;
my $buffer = '';
my $n = 0;
while (<$bf>) {
    $buffer .= $_;
    while ($buffer =~ s/^([^;]*;)//s) {
        my $root = parse_tree($1);
        my %seen;
        visit($root, \%seen);
        $count{$_}++ for keys %seen;
        $n++;
    }
}
open my $main, '<', $mainfile or die $!;
my $root = parse_tree(do { local $/; <$main> });
sub quote_name { my $s = $name{$_[0]}; $s =~ s/'/''/g; return "'$s'"; }
sub render {
    my ($node, $supports) = @_;
    my $s;
    if (@{$node->{children}}) {
        $s = '(' . join(',', map { render($_, $supports) } @{$node->{children}}) . ')';
        my $key = split_key($node);
        $s .= sprintf('%.1f', 100 * ($count{$key} // 0) / $n) if $supports && defined $key;
    } else { $s = quote_name($node->{label}); }
    $s .= ':' . $node->{length} if exists $node->{length};
    return $s;
}
for my $supported (0, 1) {
    my $file = $supported ? "$out/MP.NJ.bootstrap.nwk" : "$out/MP.NJ.full.nwk";
    open my $fh, '>', $file or die $!;
    print $fh render($root, $supported), ";\n";
    close $fh or die $!;
}
my %main_splits;
visit($root, \%main_splits);
open my $tab, '>', "$out/MP.NJ.support.tsv" or die $!;
print $tab "Split_aliases\tSamples_on_one_side\tCount\tReplicates\tSupport_percent\n";
for my $key (sort keys %main_splits) {
    my $c = $count{$key} // 0;
    printf $tab "%s\t%s\t%d\t%d\t%.1f\n", $key,
        join(';', map { $name{$_} } split /,/, $key), $c, $n, 100*$c/$n;
}
close $tab or die $!;
PERL
echo "Results: $OUT/MP.NJ.bootstrap.nwk"
