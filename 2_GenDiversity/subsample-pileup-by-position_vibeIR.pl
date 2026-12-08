use strict;
use warnings;
use Getopt::Long;
use Pod::Usage;
use FindBin qw($RealBin);
use lib "$RealBin/../Modules";
use Pileup;

# Position-wise subsampling of a pileup file.
# Identical to PoPoolation's basic-pipeline/subsample-pileup.pl (same pileup parser, same quality
# filtering, same sampling methods, same output format), except that the target coverage is not one
# value for the whole genome but is read per position from a file (chr <tab> pos <tab> target).
#
# Place this script in PoPoolation's basic-pipeline/ folder (it uses ../Modules/Pileup.pm).

my $input="";
my $targetfile="";
my $output="";
my $help=0;
my $minqual=0;
my $maxcoverage=0;
my $encoding="illumina";
my $method;
my $seed;

GetOptions(
    "input=s"           =>\$input,
    "target-file=s"     =>\$targetfile,
    "output=s"          =>\$output,
    "min-qual=i"        =>\$minqual,
    "max-coverage=i"    =>\$maxcoverage,
    "method=s"          =>\$method,
    "fastq-type=s"      =>\$encoding,
    "seed=i"            =>\$seed,
    "help"              =>\$help
) or die "Invalid arguments";

pod2usage(-verbose=>2) if $help;
pod2usage(-msg=>"Could not find pileup file",-verbose=>1) unless -e $input;
pod2usage(-msg=>"Could not find target-coverage file",-verbose=>1) unless -e $targetfile;
pod2usage(-msg=>"Output file not provided",-verbose=>1) unless $output;
pod2usage(-msg=>"Please provide a valid maximum coverage (>0)",-verbose=>1) unless $maxcoverage;
pod2usage(-msg=>"Please provide a valid method",-verbose=>1) unless $method;

srand($seed) if defined $seed;

my $paramfile=$output.".params";
open my $pfh, ">",$paramfile or die "Could not open $paramfile\n";
print $pfh "Using input\t$input\n";
print $pfh "Using target-file\t$targetfile\n";
print $pfh "Using output\t$output\n";
print $pfh "Using minimum quality\t$minqual\n";
print $pfh "Using maximum coverage\t$maxcoverage\n";
print $pfh "Using subsample method\t$method\n";
print $pfh "Using fastq-type\t$encoding\n";
print $pfh "Using seed\t".(defined $seed ? $seed : "none")."\n";
close $pfh;

# ---- read the per-position targets ----
# stored per chromosome in a packed string (2 bytes per position, 0 = no target) -> ~200 MB for 100 Mb
my %targets;
my $ntargets=0;
open my $tfh,"<",$targetfile or die "Could not open target file $targetfile";
while(my $line=<$tfh>)
{
    chomp $line;
    next unless $line;
    my($chr,$pos,$tc)=split /\t/,$line;
    die "Invalid line in target file: $line" unless defined $tc and $pos=~/^\d+$/ and $tc=~/^\d+$/;
    die "Target coverage $tc > 65535 at $chr:$pos" if $tc>65535;
    $targets{$chr}="" unless exists $targets{$chr};
    vec($targets{$chr},$pos,16)=$tc;
    $ntargets++;
}
close $tfh;
print STDERR "Read $ntargets target coverages for ".scalar(keys %targets)." chromosomes\n";

# ---- same parser, quality char and samplers as subsample-pileup.pl ----
# mincount=1 and mincoverage=1 here; the per-position minimum (= target) is checked below
my $pp=get_pileup_parser($encoding,1,1,$maxcoverage,$minqual);
my $qualc=Utility::get_quality_char($encoding,$minqual);
my $subs=Utility::get_subsampler($method);

my %stat=(read=>0, written=>0, notarget=>0, toolow=>0, toohigh=>0);

open my $ifh,"<",$input or die "Could not open input file";
open my $ofh, ">",$output or die "Could not open output file";
while(my $line=<$ifh>)
{
    chomp $line;
    $stat{read}++;
    my $p=$pp->($line);

    my $tc= exists $targets{$p->{chr}} ? vec($targets{$p->{chr}},$p->{pos},16) : 0;
    if(!$tc)                      { $stat{notarget}++; next; }
    if($p->{eucov} > $maxcoverage){ $stat{toohigh}++;  next; }   # as in subsample-pileup.pl: discarded, not subsampled
    if($p->{eucov} < $tc)         { $stat{toolow}++;   next; }   # as in subsample-pileup.pl: target acts as min coverage

    my $newnucs=$subs->($p,$tc);
    next unless $newnucs;
    my $newqual=$qualc x length($newnucs);
    print $ofh join("\t",$p->{chr},$p->{pos},$p->{refc},length($newnucs),$newnucs,$newqual)."\n";
    $stat{written}++;
}
close $ifh;
close $ofh;

my $summary="Pileup positions read\t$stat{read}\n".
            "Written (subsampled)\t$stat{written}\n".
            "Skipped: no target in target file\t$stat{notarget}\n".
            "Skipped: coverage after quality filter below target\t$stat{toolow}\n".
            "Skipped: coverage above max-coverage\t$stat{toohigh}\n";
print STDERR $summary;
open $pfh, ">>",$paramfile or die "Could not open $paramfile\n";
print $pfh "\n$summary";
close $pfh;

exit;

{
    package Utility;
    use strict;
    use warnings;

    # copied from subsample-pileup.pl; only change: target coverage is passed per position
    sub get_subsampler
    {
        my $mode=shift;
        my $freqcalculator;
        if($mode eq "withreplace")        { $freqcalculator = \&_freq_withreplacement; }
        elsif($mode eq "withoutreplace")  { $freqcalculator = \&_freq_withoutreplacement; }
        elsif($mode eq "fraction")        { $freqcalculator = \&_get_fraction_sample; }
        else                              { die "unknown mode $mode"; }

        return sub
        {
            my $p=shift;
            my $targetcoverage=shift;
            return $freqcalculator->($targetcoverage,$p->{A},$p->{T},$p->{C},$p->{G},$p->{del},$p->{N});
        }
    }

    sub _freq_withoutreplacement
    {
        my($targetcoverage,$a,$t,$c,$g,$del,$n)=@_;
        my $temp="A"x$a."T"x$t."C"x$c."G"x$g."*"x$del."N"x$n;
        my $cov=length($temp);
        die "Coverage $cov smaller than targetcoverage $targetcoverage" if $cov < $targetcoverage;
        my @ar=split //,$temp;
        my @novel=();
        for my $i (1..$targetcoverage)
        {
            my $leng=@ar;
            last unless $leng;
            my $index=int(rand()*$leng);
            my $element=splice(@ar,$index,1);
            push @novel,$element;
        }
        return join("",@novel);
    }

    sub _freq_withreplacement
    {
        my($targetcoverage,$a,$t,$c,$g,$del,$n)=@_;
        my $cov=$a+$t+$c+$g+$del+$n;
        die"Coverage $cov is smaller than the $targetcoverage\n"if $cov < $targetcoverage;
        my($af,$tf,$cf,$gf,$delf,$nf)=($a/$cov,$t/$cov,$c/$cov,$g/$cov,$del/$cov,$n/$cov);
        my $ab=$af;
        my $tb=$af+$tf;
        my $cb=$af+$tf+$cf;
        my $gb=$af+$tf+$cf+$gf;
        my $nb=$af+$tf+$cf+$gf+$nf;
        my $db=1;
        my($an,$tn,$cn,$gn,$nn,$dn)=(0,0,0,0,0,0);
        for my $i (1..$targetcoverage)
        {
            my $r=rand();
            if($r<$ab){$an++}
            elsif($r<$tb){$tn++}
            elsif($r<$cb){$cn++}
            elsif($r<$gb){$gn++}
            elsif($r<$nb){$nn++}
            elsif($r<$db){$dn++}
            else{die "not valid random number $r must be 0<= random < 1"}
        }
        return "A"x$an."T"x$tn."C"x$cn."G"x$gn."*"x$dn."N"x$nn;
    }

    sub _get_fraction_sample
    {
        my($targetcoverage,$a,$t,$c,$g,$del,$n)=@_;
        my $cov=$a+$t+$c+$g+$del+$n;
        die"Coverage $cov is smaller than the $targetcoverage\n"if $cov < $targetcoverage;
        my($af,$tf,$cf,$gf,$delf,$nf)=($a/$cov,$t/$cov,$c/$cov,$g/$cov,$del/$cov,$n/$cov);
        my $itercoverage=$targetcoverage;
        my ($an,$tn,$cn,$gn,$deln,$nn)=(_intround($af*$itercoverage), _intround($tf*$itercoverage), _intround($cf*$itercoverage),
                                         _intround($gf*$itercoverage), _intround($delf*$itercoverage), _intround($nf*$itercoverage));
        my $activecoverage=$an+$tn+$cn+$gn+$deln+$nn;
        while($activecoverage<$targetcoverage)
        {
            $itercoverage++;
            ($an,$tn,$cn,$gn,$deln,$nn) = (_intround($af*$itercoverage), _intround($tf*$itercoverage), _intround($cf*$itercoverage),
                                           _intround($gf*$itercoverage), _intround($delf*$itercoverage), _intround($nf*$itercoverage));
            $activecoverage=$an+$tn+$cn+$gn+$deln+$nn;
        }
        while($activecoverage>$targetcoverage)
        {
            $itercoverage--;
            ($an,$tn,$cn,$gn,$deln,$nn) = (_intround($af*$itercoverage), _intround($tf*$itercoverage), _intround($cf*$itercoverage),
                                           _intround($gf*$itercoverage), _intround($delf*$itercoverage), _intround($nf*$itercoverage));
            $activecoverage=$an+$tn+$cn+$gn+$deln+$nn;
        }
        my $str="A"x$an."T"x$tn."C"x$cn."G"x$gn."*"x$deln."N"x$nn;
        die "New string is longer than targeted $str vs $targetcoverage; Use random sampling instead to obtain uniform coverages" if(length($str)>$targetcoverage);
        $str.="N" while(length($str)<$targetcoverage);
        return $str;
    }

    sub get_quality_char
    {
        my $encoding=shift;
        my $minqual=shift;
        my $qualhash={
            "illumina"      =>  sub{chr(shift(@_)+64)},
            "sanger"        =>  sub{chr(shift(@_)+33)}
        };
        my $conv=$qualhash->{$encoding};
        die "No quality converter for $encoding" unless $conv;
        return $conv->($minqual);
    }

    sub _intround
    {
        my $i=shift;
        my $integer=int($i);
        return ($i-$integer)<0.5 ? $integer : $integer+1;
    }
}

=head1 NAME

perl subsample-pileup-by-position.pl - Reduce the coverage of a pileup file to a position-specific target coverage

=head1 SYNOPSIS

perl subsample-pileup-by-position.pl --input input.pileup --target-file targets.tsv --output output.pileup --max-coverage 400 --min-qual 20 --method withoutreplace --fastq-type sanger [--seed 42]

=head1 OPTIONS

=over 4

=item B<--input>

The input file in the pileup format (one sample); Mandatory.

=item B<--target-file>

Tab-separated file without header: chromosome, position, target coverage. Positions not in this file are discarded. Mandatory.

=item B<--output>

The output file, will be a pileup file; Mandatory.

=item B<--max-coverage>

Positions with a coverage above this (after quality filtering) are discarded without subsampling; Mandatory.

=item B<--min-qual>

Bases with a lower quality are ignored before subsampling. default=0

=item B<--method>

withreplace, withoutreplace or fraction (as in subsample-pileup.pl); Mandatory

=item B<--fastq-type>

sanger or illumina; default=illumina

=item B<--seed>

Optional random seed, for reproducible subsampling.

=back

=head1 Details

Same procedure as subsample-pileup.pl: (1) bases below --min-qual are removed; (2) positions with a coverage
(A+T+C+G) above --max-coverage are discarded; (3) positions with a coverage below their target are discarded
(the target acts as the minimum coverage); (4) the remaining positions are subsampled to their target coverage.
The base quality of all output bases is set to --min-qual. Positions without a target are discarded.
A summary of kept/skipped positions is written to STDERR and appended to <output>.params.

=cut
