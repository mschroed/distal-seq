#!/usr/bin/perl

use Getopt::Long;
use Data::Dumper qw(Dumper);
use strict;
use List::Util qw(first);
#use warnings;


my %both_starts;
my $verbose = 0;
my $debug = 0;
my $pams   = "GG,AG";
my $threshold = 5; # minimum number of blunt reads to call a cutsite
my $arms_window = 40; # window to search for arms around cutsite (+- arms_window)
my $max_mismatches = 8; # only fewer number of mismatches in arms allowed -> tier1
my $max_mismatches_tier2 = 12; # only fewer number of mismatches in arms allowed -> tier2
my $min_mmScore = 23; # only fewer number of mismatches in arms allowed -> tier1
my $min_mmScore_tier2 = 12; # only fewer number of mismatches in arms allowed -> tier2
my $min_discoscore = 3; # minimum number of reads in window to call a cutsite
my $arm1 = '';
my $arm2 = '';
my $indels = '';
my $gaps = 0;
my $mmScoring = 'substitution'; # either 'substitution' or 'mismatches'
GetOptions ("c=i" => \$threshold,           # numeric
            "m=i" => \$max_mismatches,      # numeric
            "m2=i" => \$max_mismatches_tier2,   # numeric
            "md=i" => \$min_discoscore,     # numeric
            "w=i" => \$arms_window,         # numeric
            "p=s"   => \$pams,              # comma separated list of two strings
            "debug"    => \$debug,          # flag
            "arm1=s" => \$arm1,             # string
            "arm2=s" => \$arm2,             # string
            "indels=s" => \$indels,         # string
            "mmScoring=s" => \$mmScoring,   # string
            "mmScoringMin=i" => \$min_mmScore,   # numeric
            "mmScoringMinTier2" => \$min_mmScore_tier2,    # numeric
            "verbose"  => \$verbose)        # flag
  or die("USAGE: perl blender_talen.pl -arm1=<> -arm2=<> -c=5 -debug -verbose <more-options> <refrerence_genome> <edited_bam>\n");

my $edited_bam;
my $genome;
my $input_guide;

$genome = $ARGV[0];
$edited_bam = $ARGV[1];

if ($arms_window < 20) {
    print "Search window for arm1 and arm2 should be at least 30. Exiting ...\n";
    exit 1;
}

my $check_guide = 0;

if ($verbose) {
    print "Options: Verbose $verbose\nThreshold $threshold\nEditedBam $edited_bam\narm1 seq $arm1\narm2 seq $arm2\n";
}

# Set blacklist and chromosome list from genome, assumes mm10 and hg38 and 
# that "mm10" is in name of reference genome
my $blacklist_file;
my @chroms;
if ($genome =~ /mm10/) {
    $blacklist_file = "../data/mm10.blacklist.bed";
    @chroms = (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,"X","Y");
} else { # assume human
    $blacklist_file = "../data/hg38-blacklist.v2.bed3";
    @chroms = (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,"X","Y");
}

#Import substitution matrix if necessary
my %sub_matrix = {};
if ($mmScoring eq 'substitution'){
    %sub_matrix = get_sub_matrix();
} elsif ($mmScoring eq 'mismatches'){
    #nothing to do
} else {
    #option not supported. exit
    print 'mmScoring only supports arguments substitution or mismatches. Exiting ...\n';
    exit 1;
}

if ($arm1 ne '' && $arm2 ne '') {
    print "Chr:Start-End\tCutsite\tDiscoscore\tBpsBetween\tCutsite_Ends\tPAIR_IDs\t";
    print "Arm_ID\tArm1RC_Seq\tArm1RC_Alignment\tArm1RC_Pos\tArm1RC_MM\tArm1RC_Score\tArm1RC_qc\t";
    print "Arm_ID\tArm1_Seq\tArm1_Alignment\tArm1_Pos\tArm1_MM\tArm1_Score\tArm1_qc\t";
    print "Arm_ID\tArm2_Seq\tArm2_Alignment\tArm2_Pos\tArm2_MM\tArm2_Score\tArm2_qc\t";
    print "Arm_ID\tArm2RC_Seq\tArm2RC_Alignment\tArm2RC_Pos\tArm2RC_MM\tArm2RC_Score\tArm2RC_qc\n";
} else {
    print "Chr:Start-End\tCutsite\tDiscoscore\tCutsite Ends\tStrand\tPAM\tGuide sequence\tMismatches\n";
}

my %rev_starts;
my %for_starts;
my %both_starts;
# For each chromosome, traverse bam file, looking for putative cutsites and output them
foreach my $i (@chroms) {
    undef %rev_starts;
    undef %for_starts;
    undef %both_starts;
    my $c = "chr".$i;
    open(F,"samtools view $edited_bam $c |");
    # Compile list for forward read blunt ends and reverse read blunt ends
    while (<F>) {
	chomp;
        my ($read,$flag,$chr,$start_loc,$MQ,$cigar,$a,$b,$tlen,$seq) = split(/\t/);
        my $seqlen = length($seq) ;
        #skip reads marked as duplicate
        if ($flag & 0x400) {
            if ($debug) { print "SKIP DupRead: $chr:$start_loc:$MQ:$read:$flag:$a:$b:$tlen\n"; }
            next;
        }
        #skip reads with mate on different chromosome
        if ($a ne "=") {
            if ($debug) { print "SKIP MateOnDiffChr: $chr:$start_loc:$MQ:$read:$flag:$a:$b:$tlen\n"; }
            next;
        }
        #skip reads with insert size >1kb
        if ($tlen > 1000 || $tlen < -1000) {
            if ($debug) { print "SKIP InsertsizeOver1KB: $chr:$start_loc:$MQ:$read:$flag:$a:$b:$tlen\n"; }
            next;
        }
        if ($MQ <= 25) {
            if ($debug) { print "SKIP MQ<=25: $chr:$start_loc:$MQ:$read:$flag:$a:$b:$tlen\n"; }
            next;
        }
    	if ($tlen == 0) {
	    if (!($flag & 0x08)) { # read is not second in pair
                $for_starts{$start_loc}++;
	        $both_starts{$start_loc}++;
    	    } else { # second in pair, so pileup at other end of read
                $rev_starts{$start_loc+$seqlen-1}++;
	        $both_starts{$start_loc+$seqlen-1}++;
    	    }
	}
        # OR tlen < 0, so mate is upstream, this is second
	if ($tlen > 0) {
            $for_starts{$start_loc}++;
    	    $both_starts{$start_loc}++;
        }
        # OR tlen > 0, so mate is downstream, this is first, so want to record 
    	if ($tlen < 0) {
            $rev_starts{$start_loc+$seqlen-1}++;
	    $both_starts{$start_loc+$seqlen-1}++;
        }
    }
    close(F);
    # Combine forw and rev blunt ends at cut site to create one pile per putative cut site
    foreach my $start (sort { $a <=> $b } keys(%for_starts) ) {
	    if (($rev_starts{$start-1} + $for_starts{$start}) >= $threshold) {
	        $both_starts{$start-1} += $both_starts{$start};
	    }
    }

    foreach my $start (sort { $a <=> $b } keys(%both_starts) ) {
	my $l = "$c:$start-$start";
        if ($both_starts{$start} >= $threshold) {
	    if ($debug) {print "Check both_starts $c:$start, $both_starts{$start}\n";}
	    if (blacklist($c,$start)) { 
    	    if ($verbose) { print "$c:$start\tsum\t$both_starts{$start}\tFILTERED:blacklisted\n"; }
	        next; 
	    }
    	    my $over_max = 0;
            my @seq_info;
            my $d = `samtools depth -r $l $edited_bam`;
            chomp($d);
            my ($x,$y,$depth) = split(/\t/,$d);
            if ($depth > 0 ) {
                my $deep_area_calc = $both_starts{$start}/$depth;
                if ($deep_area_calc < .1) { #previously < 0.25
                    if ($verbose){ print "$c\t$start\t$depth\t$both_starts{$start}\t$deep_area_calc\tFILTERED:deep area\n"; }
                    $over_max = 1;
                } else {
                    if ($verbose){ print "$c\t$start\t$depth\t$both_starts{$start}\t$deep_area_calc\tNOT FILTERED:potential deep area\n"; }
                }
            }
            if (!$over_max) {
                my $sum = add_window($start,10);
                my $s = $start - $arms_window;
                my $e = $start + $arms_window;
                if ($sum < $min_discoscore) {
                    if ($verbose) { print "$c:$s-$e\t$start\t$sum\t$both_starts{$start}\t-\tNNN\t\tFILTERED:below discoscore cutoff $min_discoscore\n"; }
                    next;
                }
                my ($arms_hits, @seq_info);
                if ($arm1 ne '' && $arm2 ne '') {
                    if ($verbose) { print "get_seq_mm ...\n"; }
                    #get all alignments from this regions for all arms
                    ($arms_hits, @seq_info) = get_seqs_mm($c,$s,$e);
                    my $log = join (@seq_info, ",");
                    if ($verbose) { print "main: $log\n"; }

                    #find the best/most possible arm combination and calculate the spacer length
                    my ($bps_btwn, $best_arms, @seq_info_final) = classify_arms($arms_hits, \@seq_info);
                    my $hits_string = join("\t", @seq_info_final);
                    print "$c:$s-$e\t$start\t$sum\t$bps_btwn\t$both_starts{$start}\t$best_arms\t$hits_string\n";
                    if ($verbose) { print "\n\n\n\n\n\n\n\n\n\n\n\n\n\n\n"; }
                } else {
                    if ($verbose) { print "Main result else\n"; }
                    print "$c:$s-$e\t$start\t$sum\t$both_starts{$start}\t-\tNNN\t-\t-1\t-1\n";
                }
            }
            next;
        }
    }
}
	

sub get_guide {
    my ($chr,$start,$end) = @_;

    my $coords = $chr.":".$start."-".$end;
    open(F,"samtools faidx $genome $coords | ") || die "Couldnt open $!";
    while (<F>) {
	chomp;
	if (/^>/) { next; } 
	return uc($_);
    }
}

sub get_sub_matrix {
    #read matrix from file with header into hash
    my $matrix_file = "../data/TCAST_sub_matrix.csv";
    my %sub_matrix = {};
    my @header = ();
    if ($verbose) { print "Reading sub matrix file: $matrix_file\n"; }
    open(F,"$matrix_file") || die "Couldnt open sub matrix file: $!";
    while (<F>) {
        chomp;
        if (/^Base/) { 
            #save header in array
            @header = split(/\t/);
            if ($verbose) { print "header: @header\n"; }
            #skip first line
            next;
        }
        my @fields = split(/\t/);
        #loop over values in fields
        $sub_matrix{$fields[0]} = {};
        for(my $i=1; $i<@header; $i++) {
            if ($verbose) { print "sub_matrix: $fields[0] to $header[$i] is $fields[$i]\n"; }
            $sub_matrix{$fields[0]}{$header[$i]} = $fields[$i];
        }
    }
    close(F);
    #return hash
    if (scalar(keys %sub_matrix) == 0) {
        print "Error: Substitution matrix is empty. Exiting...\n";
        exit 1;
    }
    if ($verbose) { print "Substitution matrix loaded with " . scalar(keys %sub_matrix) . " entries.\n"; }
    return %sub_matrix;
}

sub get_seqs_mm {
    if ($verbose) { print "Checking arm1 and arm2 sequence\n"; }
    my ($chr,$start,$end) = @_;
    #global $arm1 and $arm2
    my $arm2_rc = revcomp($arm2);
    my $arm1_rc = revcomp($arm1);
    my $coords = $chr.":".$start."-".$end;
    my $input_seq = '';
    if($indels eq ''){
        open(F,"samtools faidx $genome $coords | ") || die "Couldnt open $!";
    } else {
        open(F,"samtools faidx $genome $coords | bcftools consensus $indels | ") || die "Could not open $!";
    }
    my $skip_comments = 0;
    while (<F>) {
        chomp;
#        print "$_\n";
        if (/^>/) { $skip_comments = 1; next; }
        if($skip_comments) { $input_seq = $input_seq . uc($_); }
    }
    my $input_seq_len = length($input_seq);
    if ($verbose) { print "Input coords $coords\n"; }
    if ($verbose) { print "Input seq length $input_seq_len\n"; }
    #find seqs for both arms
    my %mm = (	a1 =>  { seq => $arm1, mm => {}, hitseq => {}, mmScore => {}},
		        a1rc => { seq => $arm1_rc, mm => {}, hitseq => {}, mmScore => {}},
		        a2 =>  { seq => $arm2, mm => {}, hitseq => {}, mmScore => {}},
		        a2rc => { seq => $arm2_rc, mm => {}, hitseq => {}, mmScore => {}}
    );
    my $query = "$arm1,$arm1_rc,$arm2,$arm2_rc";
    my $query_labels = "a1,a1rc,a2,a2rc";
    my (@input) = split(//,uc($input_seq));
    my $search_end = ($input_seq_len-length($arm1));
    for my $ref ( keys %mm ) {
        my (@check) = split(//,uc($mm{$ref}{'seq'}));
        for (my $i = 0; $i <= ($input_seq_len-length($mm{$ref}{'seq'})); $i++) {
            if ($i == 0 ) {
                $mm{$ref}{'mm'}{$i} = 0;
                $mm{$ref}{'mmScore'}{$i} = 0;
            }
            $mm{$ref}{'hitseq'}{$i} = substr(uc($input_seq), $i, length($mm{$ref}{'seq'}));
            for (my $j = 0; $j <= length($mm{$ref}{'seq'}); $j++) {
                if ($input[$i+$j] ne $check[$j]) {
                    $mm{$ref}{'mm'}{$i}++;
                }
                $mm{$ref}{'mmScore'}{$i} += $sub_matrix{$input[$i+$j]}{$check[$j]};
            }
        }
    }
    my %arms_hits;
    foreach my $ref ( keys %mm ) {
        my $hit_count = 1;
        my %arms_hits_ranks = {};
        #improved selection for >2 arms. both sides of cut and one of each arm.
        foreach my $i (keys %{ $mm{$ref}{'mm'} } ) {
            #in case arm1 and arm2 are identical, only search arm1 upstream and arm2 downstream of potential cut site
            if ( $arm1 eq $arm2 ) {
                if ( $i <= $arms_window && ($ref eq "a2" or $ref eq "a2rc") ) {
                    #alignment upstream of potential cut site. skip for arm2
                    next;
                } elsif ( $i > $arms_window && ($ref eq "a1" or $ref eq "a1rc") ) {
                    #alignment downstream of potential cut site. skip for arm1
                    next;
                }
            }
            #only search a1 and a2rc upstream of potential cut site
            if ( $i <= $arms_window && ($ref eq "a1rc" or $ref eq "a2") ) {
                #alignment upstream of potential cut site. skip for arm1 and arm2rc
                next;
            }
            #only search a1rc and a2 downstream of potential cut site
            if ( $i > ($arms_window-length($arm1)) && ($ref eq "a1" or $ref eq "a2rc") ) {
                #alignment downstream of potential cut site. skip for arm1rc and arm2
                next;
            }
            #initialize $ref with first hit
            if ( $hit_count == 1 ) {
                $arms_hits{$ref}{'pos'} = $i;
                $arms_hits{$ref}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                $arms_hits{$ref}{'seq'} = $mm{$ref}{'seq'};
                $arms_hits{$ref}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                $arms_hits{$ref}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                #assign QC result based mm or mmScore argument
                if ($mmScoring eq 'substitution') {
                    if ( $mm{$ref}{'mmScore'}{$i} >= $min_mmScore ) {
                        $arms_hits{$ref}{'qc'} = 'PASS';
                    } else {
                        $arms_hits{$ref}{'qc'} = 'FAIL';
                    }
                } elsif ($mmScoring eq 'mismatches') {
                    if ( $mm{$ref}{'mm'}{$i}-1 <= $max_mismatches ) {
                        $arms_hits{$ref}{'qc'} = 'PASS';
                    } else {
                        $arms_hits{$ref}{'qc'} = 'FAIL';
                    }
                }
                $hit_count++;
                next;
            }
            if ($mmScoring eq 'substitution') {
                if ( $mm{$ref}{'mmScore'}{$i} >= $arms_hits{$ref}{'mmScore'} ) {
                    #update arm selection if mmScore is equal, but hit is closer to potential cut site
                    #update arm selection if mmScore is bigger
                    #hit has equal mmScore, but is further away from potential cut site
                    if ( $mm{$ref}{'mmScore'}{$i} == $arms_hits{$ref}{'mmScore'} ) {
                        #check distance to potential cut site
                        if ( abs($arms_window - $i) < abs($arms_window - $arms_hits{$ref}{'pos'}) ) {
                            #hit is closer to potential cut site -> update main hit
                            #store previous best hit in ranks hash
                            $arms_hits_ranks{$hit_count}{'pos'} = $arms_hits{$ref}{'pos'};
                            $arms_hits_ranks{$hit_count}{'value'} = $arms_hits{$ref}{'value'};
                            $arms_hits_ranks{$hit_count}{'mmScore'} = $arms_hits{$ref}{'mmScore'};
                            $arms_hits_ranks{$hit_count}{'seq'} = $arms_hits{$ref}{'seq'};
                            $arms_hits_ranks{$hit_count}{'hitseq'} = $arms_hits{$ref}{'hitseq'};
                            $arms_hits_ranks{$hit_count}{'qc'} = $arms_hits{$ref}{'qc'};
                            #save new hit as top hit
                            $arms_hits{$ref}{'pos'} = $i;
                            $arms_hits{$ref}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                            $arms_hits{$ref}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                            $arms_hits{$ref}{'seq'} = $mm{$ref}{'seq'};
                            $arms_hits{$ref}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                            if ( $mm{$ref}{'mmScore'}{$i} >= $min_mmScore ) {
                                $arms_hits{$ref}{'qc'} = 'PASS';
                            } else {
                                $arms_hits{$ref}{'qc'} = 'FAIL';
                            }
                            $hit_count++;
                        } else {
                            #worse hit -> store in ranks hash and don't update main hit
                            $arms_hits_ranks{$hit_count}{'pos'} = $i;
                            $arms_hits_ranks{$hit_count}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                            $arms_hits_ranks{$hit_count}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                            $arms_hits_ranks{$hit_count}{'seq'} = $mm{$ref}{'seq'};
                            $arms_hits_ranks{$hit_count}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                            if ( $mm{$ref}{'mmScore'}{$i} >= $min_mmScore ) {
                                $arms_hits_ranks{$hit_count}{'qc'} = 'PASS';
                            } else {
                                $arms_hits_ranks{$hit_count}{'qc'} = 'FAIL';
                            }
                            $hit_count++;
                        }   
                    } else {
                        #hit has higher mmScore than current top hit
                        #$mm{$ref}{'mmScore'}{$i} > $arms_hits{$ref}{'mmScore'}
                        #store previous best hit in ranks hash
                        $arms_hits_ranks{$hit_count}{'pos'} = $arms_hits{$ref}{'pos'};
                        $arms_hits_ranks{$hit_count}{'value'} = $arms_hits{$ref}{'value'};
                        $arms_hits_ranks{$hit_count}{'mmScore'} = $arms_hits{$ref}{'mmScore'};
                        $arms_hits_ranks{$hit_count}{'seq'} = $arms_hits{$ref}{'seq'};
                        $arms_hits_ranks{$hit_count}{'hitseq'} = $arms_hits{$ref}{'hitseq'};
                        $arms_hits_ranks{$hit_count}{'qc'} = $arms_hits{$ref}{'qc'};
                        #save new hits as top hit
                        $arms_hits{$ref}{'pos'} = $i;
                        $arms_hits{$ref}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                        $arms_hits{$ref}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                        $arms_hits{$ref}{'seq'} = $mm{$ref}{'seq'};
                        $arms_hits{$ref}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                        if ( $mm{$ref}{'mmScore'}{$i} >= $min_mmScore ) {
                            $arms_hits{$ref}{'qc'} = 'PASS';
                        } else {
                            $arms_hits{$ref}{'qc'} = 'FAIL';
                        }
                        $hit_count++;
                    }
                } elsif ( $mm{$ref}{'mmScore'}{$i} >= $min_mmScore_tier2 ) { #hit with too small mmScore. save for second round of reporting
                    $arms_hits_ranks{$hit_count}{'pos'} = $i;
                    $arms_hits_ranks{$hit_count}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                    $arms_hits_ranks{$hit_count}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                    $arms_hits_ranks{$hit_count}{'seq'} = $mm{$ref}{'seq'};
                    $arms_hits_ranks{$hit_count}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                    $arms_hits_ranks{$hit_count}{'qc'} = 'FAIL';
                    $hit_count++;
                } else {
                    #skip hits with <12 mmScore for now
                    #might include for more testing in the future
                }
            } elsif ($mmScoring eq 'mismatches') {
                if ( $mm{$ref}{'mm'}{$i}-1 <= $arms_hits{$ref}{'value'} ) {
                    #update arm selection if MM is equal, but hit is closer to potential cut site
                    #update arm selection if MM is smaller
                    #hit has equal amount of mismatches, but is further away from potential cut site
                    if ( $mm{$ref}{'mm'}{$i}-1 == $arms_hits{$ref}{'value'} ) {
                        #check distance to potential cut site
                        if ( abs($arms_window - $i) < abs($arms_window - $arms_hits{$ref}{'pos'}) ) {
                            #hit is closer to potential cut site -> update main hit
                            #store previous best hit in ranks hash
                            $arms_hits_ranks{$hit_count}{'pos'} = $arms_hits{$ref}{'pos'};
                            $arms_hits_ranks{$hit_count}{'value'} = $arms_hits{$ref}{'value'};
                            $arms_hits_ranks{$hit_count}{'mmScore'} = $arms_hits{$ref}{'mmScore'};
                            $arms_hits_ranks{$hit_count}{'seq'} = $arms_hits{$ref}{'seq'};
                            $arms_hits_ranks{$hit_count}{'hitseq'} = $arms_hits{$ref}{'hitseq'};
                            $arms_hits_ranks{$hit_count}{'qc'} = $arms_hits{$ref}{'qc'};
                            #save new hit as top hit
                            $arms_hits{$ref}{'pos'} = $i;
                            $arms_hits{$ref}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                            $arms_hits{$ref}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                            $arms_hits{$ref}{'seq'} = $mm{$ref}{'seq'};
                            $arms_hits{$ref}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                            if ( $mm{$ref}{'mm'}{$i}-1 <= $max_mismatches ) {
                                $arms_hits{$ref}{'qc'} = 'PASS';
                            } else {
                                $arms_hits{$ref}{'qc'} = 'FAIL';
                            }
                            $hit_count++;
                        } else {
                            #worse hit -> store in ranks hash and don't update main hit
                            $arms_hits_ranks{$hit_count}{'pos'} = $i;
                            $arms_hits_ranks{$hit_count}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                            $arms_hits_ranks{$hit_count}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                            $arms_hits_ranks{$hit_count}{'seq'} = $mm{$ref}{'seq'};
                            $arms_hits_ranks{$hit_count}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                            if ( $mm{$ref}{'mm'}{$i}-1 <= $max_mismatches ) {
                                $arms_hits_ranks{$hit_count}{'qc'} = 'PASS';
                            } else {
                                $arms_hits_ranks{$hit_count}{'qc'} = 'FAIL';
                            }
                            $hit_count++;
                        }
                        
                    } else {
                        #hit has fewer mismatches than current top hit
                        #$mm{$ref}{'mm'}{$i} < $arms_hits{$ref}{'value'}
                        #store previous best hit in ranks hash
                        $arms_hits_ranks{$hit_count}{'pos'} = $arms_hits{$ref}{'pos'};
                        $arms_hits_ranks{$hit_count}{'value'} = $arms_hits{$ref}{'value'};
                        $arms_hits_ranks{$hit_count}{'mmScore'} = $arms_hits{$ref}{'mmScore'};
                        $arms_hits_ranks{$hit_count}{'seq'} = $arms_hits{$ref}{'seq'};
                        $arms_hits_ranks{$hit_count}{'hitseq'} = $arms_hits{$ref}{'hitseq'};
                        $arms_hits_ranks{$hit_count}{'qc'} = $arms_hits{$ref}{'qc'};
                        #save new hits as top hit
                        $arms_hits{$ref}{'pos'} = $i;
                        $arms_hits{$ref}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                        $arms_hits{$ref}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                        $arms_hits{$ref}{'seq'} = $mm{$ref}{'seq'};
                        $arms_hits{$ref}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                        if ( $mm{$ref}{'mm'}{$i}-1 <= $max_mismatches ) {
                            $arms_hits{$ref}{'qc'} = 'PASS';
                        } else {
                            $arms_hits{$ref}{'qc'} = 'FAIL';
                        }
                        $hit_count++;
                    }
                } elsif ( $mm{$ref}{'mm'}{$i}-1 <= $max_mismatches_tier2 ) { #hit with too many mismatches. save for second round of reporting
                    $arms_hits_ranks{$hit_count}{'pos'} = $i;
                    $arms_hits_ranks{$hit_count}{'value'} = $mm{$ref}{'mm'}{$i}-1;
                    $arms_hits_ranks{$hit_count}{'mmScore'} = $mm{$ref}{'mmScore'}{$i};
                    $arms_hits_ranks{$hit_count}{'seq'} = $mm{$ref}{'seq'};
                    $arms_hits_ranks{$hit_count}{'hitseq'} = $mm{$ref}{'hitseq'}{$i};
                    $arms_hits_ranks{$hit_count}{'qc'} = 'FAIL';
                    $hit_count++;
                } else {
                    #skip hits with >12 mismatches for now
                    #might include for more testing in the future
                }
            }
        }
        $arms_hits{$ref}{'ranks'} = \%arms_hits_ranks;
    }
    if ($verbose) {
        print "mm hash dump\n";
        print Dumper(%mm);
        print "Dumper hash arms_hits\n";
        print Dumper(%arms_hits);
    }
    my @arms_info = summarize_arms($input_seq, %arms_hits);
    if ($verbose) {
        print Dumper(@arms_info);
        print "get_seq_mm: $arms_info[2]\n";
    }
    return (\%arms_hits, @arms_info);
}

#sub run_sm() {
#    my ($ref, $query, $labels) = @_;
#    #my $smalign = `python /home/mschroeder/ngs/applications/blender/blender_pamless_sm.py -r $ref  -q $query -l $labels`;
#    open(F,"python /home/mschroeder/ngs/applications/blender/blender_pamless_sm.py -r $ref  -q $query -l $labels |") || die "Could not open $!";
#    my $str = "";
#    while (<F>) {
#        chomp;
#        $str .= $_;
#    }
#    my @smhits = split('\\|',$str);
#    #print "perl:\n$str\n\n";
#    return @smhits;
#}


sub summarize_arms() {
    #arms are in 5'->3' direction
    #possible combinations are:
    #  a1     |    a2
    #  a2rc   |    a1rc
    #  a1     |    a1rc
    #  a2rc   |    a2
    my ($ref, %hits ) = @_;
    my $hits_info = "";
    my @hits_keys = keys %hits; #sort { $hits->{$a}{'pos'} <=> $hits->{$b}{'pos'} } keys %hits;
    #no alignments found for any arm below max mismatches
    # ref_ID   arm_SEQ      arm_ALIGNMENT   arm_POSITION    arm_MISMATCHES   arm_mmScore   arm_PASS
    if ( @hits_keys == 0 ) { return ("-","-","-",-1,-1,-1, "-","-","-",-1,-1,-1, "-","-","-",-1,-1,-1, "-","-","-",-1,-1,-1); }
    #find best hit
    my $best_hit;
    my %best_hit_hash;
    my $cc = 0;
    #one or more arms found
    my @ret = ();
    if ( exists $hits{"a1rc"} ) {
        my $my_key = "a1rc";
        push(@ret, ($my_key, $hits{$my_key}{'hitseq'}, get_alignment_string($hits{$my_key}{'seq'},$hits{$my_key}{'hitseq'}), $hits{$my_key}{'pos'}, $hits{$my_key}{'value'}, $hits{$my_key}{'mmScore'}, $hits{$my_key}{'qc'})) ##pos and value had -1
    } else {
        push(@ret, ("-","-","-",-1,-1));
    }
    if ( exists $hits{"a1"} ) {
        my $my_key = "a1";
        push(@ret, ($my_key, $hits{$my_key}{'hitseq'}, get_alignment_string($hits{$my_key}{'seq'},$hits{$my_key}{'hitseq'}), $hits{$my_key}{'pos'}, $hits{$my_key}{'value'}, $hits{$my_key}{'mmScore'}, $hits{$my_key}{'qc'})) ##pos and value had -1
    } else {
        push(@ret, ("-","-","-",-1,-1));
    }
    if ( exists $hits{"a2"} ) {
        my $my_key = "a2";
        push(@ret, ($my_key, $hits{$my_key}{'hitseq'}, get_alignment_string($hits{$my_key}{'seq'},$hits{$my_key}{'hitseq'}), $hits{$my_key}{'pos'}, $hits{$my_key}{'value'}, $hits{$my_key}{'mmScore'}, $hits{$my_key}{'qc'})) ##pos and value had -1
    } else {
        push(@ret, ("-","-","-",-1,-1));
    }
    if ( exists $hits{"a2rc"} ) {
        my $my_key = "a2rc";
        push(@ret, ($my_key, $hits{$my_key}{'hitseq'}, get_alignment_string($hits{$my_key}{'seq'},$hits{$my_key}{'hitseq'}), $hits{$my_key}{'pos'}, $hits{$my_key}{'value'}, $hits{$my_key}{'mmScore'}, $hits{$my_key}{'qc'})) ##pos and value had -1
    } else {
        push(@ret, ("-","-","-",-1,-1,-1));
    }
    return @ret;
}

sub get_matching_indices_of_string {
    my ($arr, $elem) = @_;
    my @tmp_idx;
    if ( $verbose ) { print "sub get_matching_indices_of_string...\narr: @$arr\nelem: $elem\n"; }
    for my $i (0..@$arr) {
        if (@$arr[$i] eq $elem) {
            push(@tmp_idx, $i);
        }
    }
    return @tmp_idx;
}

sub get_best_closest_hit {
    my ($h_sc, $idx_sc) = @_;
    my %h = %$h_sc;
    #each hash key has an array;
    #0          1              2                    3             4            5                6
    #Arm_ID     Arm1RC_Seq     Arm1RC_Alignment     Arm1RC_Pos    Arm1RC_MM    Arm1RC_mmScore   Arm1RC_QC
    my @idx =  @$idx_sc;
    my $myx_mm; #mismatches of best hit
    my $myx_mmScore; #mmScore of best hit
    my $myx_idx; #index of best hit
    my $myx_pos; #position of best hit
    foreach my $i (@idx) {
        if ($mmScoring eq 'substitution') {
            if ( ! length $myx_mmScore ) {
                $myx_pos = $h{$i}[3];
                $myx_mm = $h{$i}[4];
                $myx_mmScore = $h{$i}[5];
                $myx_idx = $i;
            } else {
                if ( $h{$i}[5] >= $myx_mmScore ) {
                    #if equal amount of mismatches, chose the one closer to the cut site
                    if ( $h{$i}[5] == $myx_mmScore ) {
                        if ( $myx_mmScore == 36 && $h{$i}[5] == 36 ) {
                            #both hits with max mmScore. choose first
                            if ( $verbose ) { print "\tboth hits with max mmScore (36). Chose first\n"; }
                            next;
                        }
                        #equal mmScore -> checking which is closer to cut site
                        if ( abs($arms_window - $h{$i}[3]) < abs($arms_window - $myx_pos) ) {
                            $myx_pos = $h{$i}[3];
                            $myx_mm = $h{$i}[4];
                            $myx_mmScore = $h{$i}[5];
                            $myx_idx = $i;
                        }
                    } else {
                        $myx_pos = $h{$i}[3];
                        $myx_mm = $h{$i}[4];
                        $myx_mmScore = $h{$i}[5];
                        $myx_idx = $i;
                    }
                }
            }
        } elsif ($mmScoring eq 'mismatches') {
            if ( ! length $myx_mm ) {
                $myx_pos = $h{$i}[3];
                $myx_mm = $h{$i}[4];
                $myx_mmScore = $h{$i}[5];
                $myx_idx = $i;
            } else {
                if ( $h{$i}[4] <= $myx_mm ) {
                    #if equal amount of mismatches, chose the one closer to the cut site
                    if ( $h{$i}[4] == $myx_mm ) {
                        if ( $myx_mm == 0 && $h{$i}[4] == 0 ) {
                            #both hits with 0 mismatches. choose first
                            if ( $verbose ) { print "\tboth hits with 0 mismatches. Chose first\n"; }
                            next;
                        }
                        if ( $verbose ) { print "\tequal mm -> checking which is closer to cut site..\n"; }
                        if ( abs($arms_window - $h{$i}[3]) < abs($arms_window - $myx_pos) ) {
                            $myx_pos = $h{$i}[3];
                            $myx_mm = $h{$i}[4];
                            $myx_mmScore = $h{$i}[5];
                            $myx_idx = $i;
                        }
                    } else {
                        $myx_pos = $h{$i}[3];
                        $myx_mm = $h{$i}[4];
                        $myx_mmScore = $h{$i}[5];
                        $myx_idx = $i;
                    }
                }
            }
        }
    }
    if ( $verbose ) { print "returned best hit: myx_mm: $myx_mm\n\tmyx_mmScore: $myx_mmScore\n\tmyx_idx: $myx_idx\n\t myx_pos: $myx_pos\n"; }
    return ($myx_mm, $myx_mmScore, $myx_pos, $myx_idx);
}

sub get_best_hit_from_other_side {
    my ($h_sc, $arms_h_sc, $side, $arms_a) = @_; #hash, hash, string, array
    my %h = %$h_sc; #best hit for each arm
    #each hash key has an array;
    #0          1              2                    3             4            5                6
    #Arm_ID     Arm1RC_Seq     Arm1RC_Alignment     Arm1RC_Pos    Arm1RC_MM    Arm1RC_mmScore   Arm1RC_QC
    my %arms_hits = %$arms_h_sc; #all hits for each arm
    my @arms = @$arms_a; #all arms
    my $new_chosen_arm; #arm with best hit from other side
    my @arm_id_order = ("a1rc","a1","a2","a2rc");
    if ( $verbose ) { print "Finding best hit from $side of cut site...\nh hash:\n" . Dumper(%h); }
    #check if a "best hit" for pair is on the correct side
    my %new_arm;
    my $new_idx; my $new_mm; my $new_mmScore; my $new_pos; my $new_origin;
    my $init = 0;
    foreach my $i (keys %h) {
        if ( $side eq "upstream" ) {
            if ( $h{$i}[3] > $arms_window ) {
                if ( $verbose ) { print "Skipping $i for pos: $h{$i}[3]\n"; }
                next;
            }
        } else {
            if ( $h{$i}[3] <= $arms_window ) {
                if ( $verbose ) { print "Skipping $i for pos: $h{$i}[3]\n"; }
                next;
            }
        }
        #initialize new_arm hash with first hit
        if ( $init == 0 ) {
            $new_idx = $i;
            $new_pos = $h{$i}[3];
            $new_mm = $h{$i}[4];
            $new_mmScore = $h{$i}[5];
            $new_origin = "hits";
            $init++;
            if ( $verbose ) { print "Init pair hit with: idx: $new_idx, pos: $new_pos, mm: $new_mm, mmScore: $new_mmScore\n"; }
            next;
        } else {
            my $update = 0;
            if ($mmScoring eq 'substitution') {
                #check if hit has a large mmScore
                if ( $h{$i}[5] > $new_mmScore ) {
                    $update++;
                } elsif ( $h{$i}[5] == $new_mmScore ) {
                    #if equal mmScores, chose the one closer to the cut site
                    if ( abs($arms_window - $h{$i}[3]) < abs($arms_window - $new_pos) ) {
                        $update++;
                    }
                }
            } elsif ($mmScoring eq 'mismatches') {
                #check if hit has fewer mismatches
                if ( $h{$i}[4] < $new_mm ) {
                    $update++;
                } elsif ( $h{$i}[4] == $new_mm ) {
                    #if equal amount of mismatches, chose the one closer to the cut site
                    if ( abs($arms_window - $h{$i}[3]) < abs($arms_window - $new_pos) ) {
                        $update++;
                    }
                }
            }
            if ( $update > 0 ) {
                $new_idx = $i;
                $new_pos = $h{$i}[3];
                $new_mm = $h{$i}[4];
                $new_mmScore = $h{$i}[5];
                if ( $verbose ) { print "Updating pair hit with: idx: $new_idx, pos: $new_pos, mm: $new_mm, mmScore: $new_mmScore\n"; }
            }
        }
    }
    #check all hits from ranks from the other side
    foreach my $i (keys %arms_hits) {
        my $idx = first { $arm_id_order[$_] eq $i } 0..$#arm_id_order;
        if ( $verbose ) { print "Checking hits in ranks...\niterating $i, idx: $idx\n"; }
        foreach my $j (keys %{$arms_hits{$i}{'ranks'}}) {
            if ( ! defined $arms_hits{$i}{'ranks'}{$j} ) {
                if ( $verbose ) { print "Skipping $j, hash is not defined\n" . Dumper($arms_hits{$i}{'ranks'}{$j}); }
                next;
            }
            #skip arms on the wrong side
            if ( $side eq "upstream" ) {
                if ( $arms_hits{$i}{'ranks'}{$j}{'pos'} > $arms_window ) {
                    if ( $verbose ) { print "Skipping $i for pos: $arms_hits{$i}{'ranks'}{$j}{'pos'}\n"; }
                    next;
                }
            } else {
                if ( $arms_hits{$i}{'ranks'}{$j}{'pos'} <= $arms_window ) {
                    if ( $verbose ) { print "Skipping $i for pos: $arms_hits{$i}{'ranks'}{$j}{'pos'}\n"; }
                    next;
                }
            }
            #initialize new_arm hash if empty
            if ( $init == 0 ) {
                %new_arm = %{$arms_hits{$i}{'ranks'}{$j}};
                $new_idx = $idx;
                $new_pos = $arms_hits{$i}{'ranks'}{$j}{'pos'};
                $new_mm = $arms_hits{$i}{'ranks'}{$j}{'value'};
                $new_mmScore = $arms_hits{$i}{'ranks'}{$j}{'mmScore'};
                $new_origin = "ranks";
                if ( $verbose ) { print "Ranks init: j: $j, new_idx: $new_idx, new_pos: $new_pos, new_mm: $new_mm, new_mmScore: $new_mmScore\n"; }
                $init++;
                next;
            }
            #check if hit is better than previous hit
            my $update = 0;
            if ($mmScoring eq 'substitution') {
                #check if hit has larger mmScore
                if ( $arms_hits{$i}{'ranks'}{$j}{'mmScore'} > $new_mmScore ) {
                    if ( $verbose ) { print "Found better hit: j: $j, new_mmScore: $new_mmScore, better mmScore: " . $arms_hits{$i}{'ranks'}{$j}{'mmScore'} . "\n"; }
                    $update++;
                } elsif ( $arms_hits{$i}{'ranks'}{$j}{'mmScore'} == $new_mmScore ) {
                    #if equal mmScore, chose the one closer to the cut site
                    if ( abs($arms_window - $arms_hits{$i}{'ranks'}{$j}{'pos'}) < abs($arms_window - $new_pos) ) {
                        if ( $verbose ) { print "Found better hit: j: $j, new_pos: $new_pos, better pos: " . $arms_hits{$i}{'ranks'}{$j}{'pos'} . "\n"; }
                        $update++;
                    }
                }
            } elsif ($mmScoring eq 'mismatches') {
                #check if hit has fewer mismatches
                if ( $arms_hits{$i}{'ranks'}{$j}{'value'} < $new_mm ) {
                    if ( $verbose ) { print "Found better hit: j: $j, new_mm: $new_mm, better mm: " . $arms_hits{$i}{'ranks'}{$j}{'value'} . "\n"; }
                    $update++;
                } elsif ( $arms_hits{$i}{'ranks'}{$j}{'value'} == $new_mm ) {
                    #if equal amount of mismatches, chose the one closer to the cut site
                    if ( abs($arms_window - $arms_hits{$i}{'ranks'}{$j}{'pos'}) < abs($arms_window - $new_pos) ) {
                        if ( $verbose ) { print "Found better hit: j: $j, new_pos: $new_pos, better pos: " . $arms_hits{$i}{'ranks'}{$j}{'pos'} . "\n"; }
                        $update++;
                    }
                }
            }
            if ( $update > 0 ) {
                %new_arm = %{$arms_hits{$i}{'ranks'}{$j}};
                $new_idx = $idx;
                $new_pos = $arms_hits{$i}{'ranks'}{$j}{'pos'};
                $new_mm = $arms_hits{$i}{'ranks'}{$j}{'value'};
                $new_mmScore = $arms_hits{$i}{'ranks'}{$j}{'mmScore'};
                $new_origin = "ranks";
                if ( $verbose ) { print "Updating pair hit with: idx: $new_idx, pos: $new_pos, mm: $new_mm, mmScore: $new_mmScore\n" . Dumper(%new_arm); }
            }
        }
        if ( $init == 0) {
            if ( $verbose ) { print "No hits found on other side for $i\n"; }
        } else {
            #save arm id
            $new_arm{'ref'} = $arm_id_order[$i];
            if ( $verbose ) { print "Best hit on other side: idx: $new_idx, pos: $new_pos, mm: $new_mm, mmScore: $new_mmScore\n" . Dumper(%new_arm); }
        }
    }
    if ( $init > 0 ) {
        #if origin is hits, no need to update array
        if ( $new_origin == "hits" ) {
            $new_chosen_arm = $arm_id_order[$new_idx];
            if ( $verbose ) { print "Best pair found in initial best hits: new_chosen_arm: $new_chosen_arm, new_pos: $new_pos\n" . Dumper(@arms); }
            return ($arm_id_order[$new_idx], $new_pos, @arms);
        } else {
            #my %arms_h = (
            #0 => [@arms[0 .. 6]],       #a1rc
            #1 => [@arms[7 .. 13]],      #a1
            #2 => [@arms[14 .. 20]],     #a2
            #3 => [@arms[21 .. 27]],     #a2rc
            #update arms array with new hit replacing the previous one
            if ( $verbose ) { print "Old arms array:\n" . Dumper(@arms); }
            if ( $verbose ) { print "\n\nNew_arm hash:\n" . Dumper(%new_arm); }
            my $aln_str = get_alignment_string($new_arm{'seq'},$new_arm{'hitseq'});
            my @tmp_a = ($new_arm{'ref'}, $new_arm{'hitseq'}, $aln_str, $new_arm{'pos'}, $new_arm{'value'}, $new_arm{'mmScore'}, 'RESC');
            if ( $verbose ) { print "tmp_a array:\n" . Dumper(@tmp_a); }
            if ( $new_arm{'ref'} eq "a1rc" ) {
                $new_chosen_arm = "a1rc";
                splice(@arms, 0, 7, @tmp_a);
            } elsif ( $new_arm{'ref'} eq "a1" ) {
                $new_chosen_arm = "a1";
                splice(@arms, 7, 7, @tmp_a);
            } elsif ( $new_arm{'ref'} eq "a2" ) {
                $new_chosen_arm = "a2";
                splice(@arms, 14, 7, @tmp_a);
            } elsif ( $new_arm{'ref'} eq "a2rc" ) {
                $new_chosen_arm = "a2rc";
                splice(@arms, 21, 7, @tmp_a);
            }
            if ( $verbose ) { print "New arms array:\n" . Dumper(@arms); }
            return ($new_chosen_arm, $new_arm{'pos'}, @arms);
        }
    } else {
        #return NA and original arms info if no hit found on the other side
        return ("NA", "", @arms);
    }
}

sub classify_arms {
    my %arms_hits = %{$_[0]};
    my @arms = @{$_[1]};

    #define order of hits
    my @arm_id_order = ("a1rc","a1","a2","a2rc");

    if ( $verbose ) {
        print "All:\t@arms\n";
        print "a1rc\t@arms[0 .. 6]\n";
        print "a1:\t@arms[7 .. 13]\n";
        print "a2:\t@arms[14 .. 20]\n";
        print "a2rc:\t@arms[21 .. 27]\n";
        print "QC:\t$arms[6], $arms[13], $arms[20], $arms[27]\n";
    }
    #store hits in seperate arrays
    #0          1              2                    3             4            5                6
    #Arm_ID     Arm1RC_Seq     Arm1RC_Alignment     Arm1RC_Pos    Arm1RC_MM    Arm1RC_mmScore   Arm1RC_QC
    my %arms_h = (
        0 => [@arms[0 .. 6]],       #a1rc
        1 => [@arms[7 .. 13]],      #a1
        2 => [@arms[14 .. 20]],     #a2
        3 => [@arms[21 .. 27]],     #a2rc
    );

    #check if there are any hits
    my @arms_qc = ($arms[6], $arms[13], $arms[20], $arms[27]);
    #get their indices
    my @passed_qc_idx = get_matching_indices_of_string(\@arms_qc, "PASS");
    my @failed_qc_idx = get_matching_indices_of_string(\@arms_qc, "FAIL");
    
    #stop if no hits found
    if ( scalar @passed_qc_idx == 0 && scalar @failed_qc_idx == 0 ) {
        #no hits found, return
        if ( $verbose ) { print "No hits found\n"; }
        return ("-","-", @arms);
    }

    #at least one PASSed or FAILed hit, get best pair
    my ($myx_mm, $myx_mmScore, $myx_pos, $myx_idx);
    if ( scalar @passed_qc_idx > 0 ) {
        # at least one PASSed arm, get best PASSed hit
        if ( $verbose ) { print "Found at least one PASSed hit. Getting best hit...\n"; }
        #find hit with fewest mismatches closest to the cut site
        ($myx_mm, $myx_mmScore, $myx_pos, $myx_idx) = get_best_closest_hit(\%arms_h, \@passed_qc_idx);
        if ( $verbose ) { print "Best PASSed hit:\n\tmm: $myx_mm\n\tmmScore: $myx_mmScore\n"; }
    } else {
        #no PASSed hit, get best FAILed hit
        if ( $verbose ) { print "No PASSed hit. Checking for best FAILed hit...\n"; }
        #find hit with fewest mismatches closest to the cut site
        ($myx_mm, $myx_mmScore, $myx_pos, $myx_idx) = get_best_closest_hit(\%arms_h, \@failed_qc_idx);
    }
    if ( $verbose ) { print "Best hit: mm: $myx_mm, mmScore: $myx_mmScore, pos: $myx_pos, idx: $myx_idx\n"; }
    
    #check if there is a possible pair
    my @remaining_idx = grep { $_ != $myx_idx } keys %arms_h;
    if ( $verbose ) { print "Remaining idx for pair: \n" . Dumper(@remaining_idx); }
    my ($new_arm, $new_pos, @new_arms);
    if ( $myx_pos <= $arms_window ) {
        ($new_arm, $new_pos, @new_arms) = get_best_hit_from_other_side(\%arms_h, \%arms_hits, "downstream", \@arms);
        if ( $verbose ) { print "Best hit from other side: $new_arm, $new_pos\n" . Dumper(@new_arms); }
    } else {
        ($new_arm, $new_pos, @new_arms) = get_best_hit_from_other_side(\%arms_h, \%arms_hits, "upstream", \@arms);
        if ( $verbose ) { print "Best hit from other side: $new_arm, $new_pos\n" . Dumper(@new_arms); }
    }
    
    my $spacer;
    my $chosen_pair;
    if ( $new_arm eq "NA" ) {
        $spacer = "";
        $chosen_pair = $arm_id_order[$myx_idx] . "_" . $new_arm;
    } else {
        if ( $myx_pos <= $arms_window ) {
            $spacer = $new_pos - $myx_pos - length($new_arms[1]);
            $chosen_pair = $arm_id_order[$myx_idx] . "_" . $new_arm;
        } else {
            $spacer = $myx_pos - $new_pos - length($new_arms[1]);
            $chosen_pair = $new_arm . "_" . $arm_id_order[$myx_idx];
        }
    }
    return ($spacer, $chosen_pair, @new_arms);
}

# add window plus 1bp over cutsite for forward and for reverse
sub add_window {
    my ($start,$window_size) = @_;
    my $sum = 0;
    for (my $i = $start-($window_size-1); $i <= $start+1; $i++) {
	    $sum += $rev_starts{$i};
    } 
    for (my $i = $start; $i <= $start+$window_size; $i++) {
	    $sum += $for_starts{$i};
    } 
    return $sum;
}

sub blacklist {
    my ($chr,$start) = @_;
    my $b_chr;
    my $b_start;
    my $b_end;
    open(F,$blacklist_file) || die "couldn't open $blacklist_file";
    while (<F>) {
    	chomp;
    	($b_chr,$b_start,$b_end) = split(/\t/);
    	if (($chr eq $b_chr) && ($start >= $b_start) && ($start <= $b_end)) {
    	    #print "FILTERED BLACKLIST $chr;$start\n";
            return 1;
        }
    }
    return 0;
}

# Check how many mismatches between input guide and guide sequence at target site
sub guide_mm {
    my ($input_guide,$guide) = @_;
    my $mm = 0;
    my (@input) = split(//,uc($input_guide));
    my (@check) = split(//,uc($guide));
    for (my $i = 0; $i <= $#input; $i++) {
	    if ($input[$i] ne $check[$i]) { $mm++; }
    }
    return $mm;
}

sub get_alignment_string {
    my ( $ref, $seq ) = @_;
#    print "seq: $seq\nref: $ref\n";
    my (@check_seq) = split(//,uc($seq));
    my (@check_ref) = split(//,uc($ref));
    my $aligned = "";
    for (my $i = 0; $i <= $#check_seq; $i++) {
        if ($check_seq[$i] eq $check_ref[$i]) {
            $aligned = $aligned.".";
        } else {
            $aligned = $aligned.$check_seq[$i];
        }
    }
    return $aligned;
}

sub revcomp {
    my ($dna) = @_;
    my $rc = reverse($dna);
    $rc =~ tr/ABCDGHMNRSTUVWXYabcdghmnrstuvwxy/TVGHCDKNYSAABWXRtvghcdknysaabwxr/;
    return $rc;
}
