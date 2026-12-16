#!/usr/bin/env perl
# Copyright [1999-2015] Wellcome Trust Sanger Institute and the EMBL-European Bioinformatics Institute
# Copyright [2016-2024] EMBL-European Bioinformatics Institute
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

use strict;
use warnings;

use Test::More;
use Bio::EnsEMBL::Exon;
use Bio::EnsEMBL::Slice;
use Bio::EnsEMBL::Transcript;
use Bio::EnsEMBL::Translation;

{
  package LocalHiveUTRAddition;
  our @ISA = ('Bio::EnsEMBL::Analysis::Hive::RunnableDB::HiveUTRAddition');
  sub say_with_header { }
}

#use Bio::EnsEMBL::Test::TestUtils;
#use Bio::EnsEMBL::Test::MultiTestDB;
#
#use Bio::EnsEMBL::Hive::Utils::Test qw(standaloneJob);
#
#use Bio::EnsEMBL::Analysis::Tools::Utilities qw(get_database_from_registry);

use_ok('Bio::EnsEMBL::Analysis::Hive::RunnableDB::HiveUTRAddition');

subtest '_calculate_3prime_utr_end' => sub {
  my $runnable = bless {}, 'LocalHiveUTRAddition';
  my $pas = 'AATAAA';
  my $cleavage = 'CA';

  my $sequence = ('G' x 20) . $pas . ('T' x 18) . $cleavage . ('G' x 20);
  my ($end, $pas_pos, $cleavage_pos) = $runnable->_calculate_3prime_utr_end(
    $sequence, 20, $pas, $cleavage,
  );
  is($pas_pos, 20, 'reports the PAS position');
  is($cleavage_pos, 10, 'reports cleavage position relative to the window');
  is($end, 24, 'returns the UTR length after the CDS');

  ($end, $pas_pos, $cleavage_pos) = $runnable->_calculate_3prime_utr_end(
    ('G' x 10) . $pas . ('G' x 10) . $pas . ('T' x 40),
    20, $pas, $cleavage,
  );
  is($pas_pos, 26, 'ignores a PAS within the CDS and finds the downstream PAS');
  is($cleavage_pos, -1, 'reports that cleavage is absent after the downstream PAS');

  ($end, $pas_pos, $cleavage_pos) = $runnable->_calculate_3prime_utr_end(
    ('G' x 20) . $pas . ('T' x 40), 20, $pas, $cleavage,
  );
  is($cleavage_pos, -1, 'reports that cleavage is absent');
  is($end, 29, 'fallback UTR length includes the cleavage-window offset');

  ($end, $pas_pos, $cleavage_pos) = $runnable->_calculate_3prime_utr_end(
    ('G' x 10) . $pas . ('T' x 40), 20, $pas, $cleavage,
  );
  is($end, 1000, 'uses the maximum endpoint when PAS is before the CDS end');
  is($cleavage_pos, undef, 'does not search for cleavage before the CDS end');

  ($end, $pas_pos, $cleavage_pos) = $runnable->_calculate_3prime_utr_end(
    ('G' x 20), 20, $pas, $cleavage,
  );
  is($end, 1000, 'uses the maximum endpoint when no PAS is present');
  is($pas_pos, -1, 'reports that no PAS is present');
  is($cleavage_pos, undef, 'does not search for cleavage without a PAS');

  my @warnings;
  {
    local $SIG{__WARN__} = sub { push @warnings, @_ };
    ($end, $pas_pos, $cleavage_pos) = $runnable->_calculate_3prime_utr_end(
      ('G' x 20) . $pas,
      20, $pas, $cleavage,
    );
  }
  is($cleavage_pos, -1, 'reports that cleavage is absent when the PAS is near the exon boundary');
  is_deeply(\@warnings, [], 'does not search beyond the exon sequence');

  my ($start, $exon_end) = $runnable->_calculate_3prime_utr_exon_bounds(
    100, 199, 1, 20, 24,
  );
  is_deeply([$start, $exon_end], [100, 143], 'trims the forward-strand exon at the calculated endpoint');

  ($start, $exon_end) = $runnable->_calculate_3prime_utr_exon_bounds(
    100, 199, -1, 20, 24,
  );
  is_deeply([$start, $exon_end], [156, 199], 'trims the reverse-strand exon at the calculated endpoint');

  ($start, $exon_end) = $runnable->_calculate_3prime_utr_exon_bounds(
    100, 1199, 1, 20, 1000,
  );
  is_deeply([$start, $exon_end], [100, 1119], 'retains exactly 1,000 UTR bases for a long fallback exon');

  ($start, $exon_end) = $runnable->_calculate_3prime_utr_exon_bounds(
    100, 199, 1, 20, 1000,
  );
  is_deeply([$start, $exon_end], [100, 199], 'does not extend beyond the existing exon');
};

subtest 'trim_3prime_utr_short_read' => sub {
  my $pas = 'AATAAA';
  my $cleavage = 'CA';
  my $sequence = ('ATG' x 7) . $pas . ('T' x 18) . $cleavage . ('G' x 20);
  my $slice = Bio::EnsEMBL::Slice->new(
    -SEQ => $sequence,
    -SEQ_REGION_NAME => 'test',
    -SEQ_REGION_LENGTH => length($sequence),
    -START => 1,
    -END => length($sequence),
    -STRAND => 1,
  );
  my $exon = Bio::EnsEMBL::Exon->new(
    -START => 1,
    -END => length($sequence),
    -STRAND => 1,
    -SLICE => $slice,
    -PHASE => 0,
    -END_PHASE => 0,
  );
  my $transcript = Bio::EnsEMBL::Transcript->new(
    -EXONS => [$exon],
    -STRAND => 1,
    -SLICE => $slice,
  );
  $transcript->translation(Bio::EnsEMBL::Translation->new(
    -START_EXON => $exon,
    -END_EXON => $exon,
    -SEQ_START => 1,
    -SEQ_END => 21,
  ));

  my $protein = $transcript->translation->seq;
  my $runnable = bless {}, 'LocalHiveUTRAddition';
  my $trimmed = $runnable->trim_3prime_utr_short_read($transcript);

  is($trimmed->get_all_Exons->[0]->start, 1, 'keeps the coding start coordinate');
  is($trimmed->get_all_Exons->[0]->end, 45, 'trims the exon immediately before the cleavage motif');
  is($trimmed->translation->seq, $protein, 'keeps the translation sequence unchanged');
  is($trimmed->translate->seq, $protein, 'the trimmed transcript translates to the same protein');
};

TODO: {
  local $TODO = 'Proper tests needed';
  note($TODO);
}

####
# The code and data below is the test case which was in the module. A proper test needs to be done
####
#
#my %source_db = (
#);
#my %dna_db = (
#);
#my %target_db = (
#);
#
#standaloneJob(
#	'Bio::EnsEMBL::Analysis::Hive::RunnableDB::HiveUTRAddition', # module
#	{ # input param hash
#    dna_db => \%dna_db,
#    donor_dbs => $self->o('utr_donor_dbs'),
#    acceptor_dbs => $self->o('utr_acceptor_dbs'),
#    utr_biotype_priorities => $self->o('utr_biotype_priorities'),
#    target_db => \%target_db,
#    iid => $input_id,
#    iid_type => 'slice',
#	},
#);
#
#
#
#sub donor_test_cases {
#  my ($self) = @_;
#
#  my $dba = $self->hrdb_get_con('target_db');
#  my $slice_adaptor = $dba->get_SliceAdaptor();
#  my $slice = $slice_adaptor->fetch_by_name('chromosome:Mmul_8.0.1:9:1:129882849:1');
#
#  my $exon_1 = new Bio::EnsEMBL::Exon(
#                                       -START     => 100,
#                                       -END       => 199,
#                                       -STRAND    => 1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_2 = new Bio::EnsEMBL::Exon(
#                                       -START     => 300,
#                                       -END       => 399,
#                                       -STRAND    => 1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_3 = new Bio::EnsEMBL::Exon(
#                                       -START     => 500,
#                                       -END       => 599,
#                                       -STRAND    => 1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_4 = new Bio::EnsEMBL::Exon(
#                                       -START     => 700,
#                                       -END       => 799,
#                                       -STRAND    => 1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_5 = new Bio::EnsEMBL::Exon(
#                                       -START     => 900,
#                                       -END       => 999,
#                                       -STRAND    => 1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my  @exons_set_1 = ($exon_1,$exon_2,$exon_3,$exon_4,$exon_5);
#
#  my $transcript_1 = new Bio::EnsEMBL::Transcript(
#                                                   -EXONS => \@exons_set_1,
#                                                   -STRAND    => 1,
#                                                   -SLICE     => $slice,
#                                                   -ANALYSIS  => $self->analysis);
#
#
#  my $exon_6 = new Bio::EnsEMBL::Exon(
#                                       -START     => 900,
#                                       -END       => 999,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_7 = new Bio::EnsEMBL::Exon(
#                                       -START     => 1100,
#                                       -END       => 1199,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_8 = new Bio::EnsEMBL::Exon(
#                                       -START     => 1300,
#                                       -END       => 1399,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_9 = new Bio::EnsEMBL::Exon(
#                                       -START     => 1500,
#                                       -END       => 1599,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_10 = new Bio::EnsEMBL::Exon(
#                                       -START     => 1700,
#                                       -END       => 1799,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_11 = new Bio::EnsEMBL::Exon(
#                                       -START     => 1900,
#                                       -END       => 1999,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_12 = new Bio::EnsEMBL::Exon(
#                                       -START     => 2100,
#                                       -END       => 2199,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my $exon_13 = new Bio::EnsEMBL::Exon(
#                                       -START     => 2300,
#                                       -END       => 2399,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => -1);
#
#  my  @exons_set_2 = ($exon_12,$exon_11,$exon_10,$exon_9,$exon_8,$exon_7,$exon_6);
#
#  my $transcript_2 = new Bio::EnsEMBL::Transcript(
#                                                   -EXONS => \@exons_set_2,
#                                                   -STRAND    => -1,
#                                                   -SLICE     => $slice,
#                                                   -ANALYSIS  => $self->analysis);
#
#  my  @exons_set_3 = ($exon_13,$exon_12,$exon_11,$exon_10,$exon_9,$exon_8,$exon_7,$exon_6);
#
#  my $transcript_3 = new Bio::EnsEMBL::Transcript(
#                                                   -EXONS => \@exons_set_3,
#                                                   -STRAND    => -1,
#                                                   -SLICE     => $slice,
#                                                   -ANALYSIS  => $self->analysis);
#
#  $transcript_1->biotype('cdna');
#  $transcript_2->biotype('cdna');
#  $transcript_3->biotype('cdna_predicted');
#
#  say "Created the following test donor transcripts: ";
#  say "DONOR T1: (".$transcript_1->start.":".$transcript_1->end.":".$transcript_1->strand.")";
#  my $exons = $transcript_1->get_all_Exons();
#  foreach my $exon (@{$exons}) {
#    print "(".$exon->start."..".$exon->end.")";
#  }
#  print "\n";
#
#  say "DONOR T2: (".$transcript_2->start.":".$transcript_2->end.":".$transcript_2->strand.")";
#  $exons = $transcript_2->get_all_Exons();
#  foreach my $exon (@{$exons}) {
#    print "(".$exon->start."..".$exon->end.")";
#  }
#  print "\n";
#
#  say "DONOR T3: (".$transcript_3->start.":".$transcript_3->end.":".$transcript_3->strand.")";
#  $exons = $transcript_3->get_all_Exons();
#  foreach my $exon (@{$exons}) {
#    print "(".$exon->start."..".$exon->end.")";
#  }
#  print "\n";
#
#  return([$transcript_1,$transcript_2,$transcript_3]);
#}
#
#sub acceptor_test_cases {
#  my ($self) = @_;
#
#  my $dba = $self->hrdb_get_con('target_db');
#  my $slice_adaptor = $dba->get_SliceAdaptor();
#  my $slice = $slice_adaptor->fetch_by_name('chromosome:Mmul_8.0.1:9:1:129882849:1');
#
#  my $exon_1 = new Bio::EnsEMBL::Exon(
#                                       -START     => 550,
#                                       -END       => 599,
#                                       -STRAND    => 1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => 0,
#                                       -END_PHASE => 0);
#
#  my $exon_2 = new Bio::EnsEMBL::Exon(
#                                      -START     => 700,
#                                      -END       => 759,
#                                      -STRAND    => 1,
#                                      -SLICE     => $slice,
#                                      -ANALYSIS  => $self->analysis,
#                                      -PHASE     => 0,
#                                      -END_PHASE => 0);
#
#  my $translation_1 = new Bio::EnsEMBL::Translation(
#                                                     -START_EXON => $exon_1,
#                                                     -END_EXON => $exon_2,
#                                                     -SEQ_START => 1,
#                                                     -SEQ_END => 49,
#                                                   );
#  my  @exons_set_1 = ($exon_1,$exon_2);
#
#  my $transcript_1 = new Bio::EnsEMBL::Transcript( -DBID  => 1,
#                                                   -EXONS => \@exons_set_1,
#                                                   -STRAND    => 1,
#                                                   -SLICE     => $slice,
#                                                   -ANALYSIS  => $self->analysis);
#
#  $transcript_1->translation($translation_1);
#
#  my $exon_3 = new Bio::EnsEMBL::Exon(
#                                       -START     => 1350,
#                                       -END       => 1399,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => 0,
#                                       -END_PHASE => 0);
#
#  my $exon_4 = new Bio::EnsEMBL::Exon(
#                                      -START     => 1500,
#                                      -END       => 1599,
#                                      -STRAND    => -1,
#                                      -SLICE     => $slice,
#                                      -ANALYSIS  => $self->analysis,
#                                      -PHASE     => 0,
#                                      -END_PHASE => 0);
#
#  my $exon_5 = new Bio::EnsEMBL::Exon(
#                                      -START     => 1700,
#                                      -END       => 1759,
#                                      -STRAND    => -1,
#                                      -SLICE     => $slice,
#                                      -ANALYSIS  => $self->analysis,
#                                      -PHASE     => 0,
#                                      -END_PHASE => 0);
#
#  my $translation_2 = new Bio::EnsEMBL::Translation(
#                                                     -START_EXON => $exon_5,
#                                                     -END_EXON => $exon_3,
#                                                     -SEQ_START => 1,
#                                                     -SEQ_END => 49,
#                                                   );
#  my  @exons_set_2 = ($exon_5,$exon_4,$exon_3);
#
#  my $transcript_2 = new Bio::EnsEMBL::Transcript( -DBID  => 2,
#                                                   -EXONS => \@exons_set_2,
#                                                   -STRAND    => -1,
#                                                   -SLICE     => $slice,
#                                                   -ANALYSIS  => $self->analysis);
#
#  $transcript_2->translation($translation_2);
#
#
#  my $exon_6 = new Bio::EnsEMBL::Exon(
#                                       -START     => 1910,
#                                       -END       => 1989,
#                                       -STRAND    => -1,
#                                       -SLICE     => $slice,
#                                       -ANALYSIS  => $self->analysis,
#                                       -PHASE     => 0,
#                                       -END_PHASE => 0);
#
#  my $translation_3 = new Bio::EnsEMBL::Translation(
#                                                     -START_EXON => $exon_6,
#                                                     -END_EXON => $exon_6,
#                                                     -SEQ_START => 1,
#                                                     -SEQ_END => 49,
#                                                   );
#
#  my  @exons_set_3 = ($exon_6);
#
#  my $transcript_3 = new Bio::EnsEMBL::Transcript( -DBID  => 3,
#                                                   -EXONS => \@exons_set_3,
#                                                   -STRAND    => -1,
#                                                   -SLICE     => $slice,
#                                                   -ANALYSIS  => $self->analysis);
#
#  $transcript_3->translation($translation_3);
#
#  say "ACCEPTOR T1: (".$transcript_1->start.":".$transcript_1->end.":".$transcript_1->strand.")";
#  my $exons = $transcript_1->get_all_Exons();
#  foreach my $exon (@{$exons}) {
#    print "(".$exon->start."..".$exon->end.")";
#  }
#  print "\n";
#  say "ACCEPTOR TN1: ".$transcript_1->translation()->seq();
#
#
#  say "ACCEPTOR T2: (".$transcript_2->start.":".$transcript_2->end.":".$transcript_2->strand.")";
#  $exons = $transcript_2->get_all_Exons();
#  foreach my $exon (@{$exons}) {
#    print "(".$exon->start."..".$exon->end.")";
#  }
#  print "\n";
#  say "ACCEPTOR TN2: ".$transcript_2->translation()->seq();
#
#
#  say "ACCEPTOR T3: (".$transcript_3->start.":".$transcript_3->end.":".$transcript_3->strand.")";
#  $exons = $transcript_3->get_all_Exons();
#  foreach my $exon (@{$exons}) {
#    print "(".$exon->start."..".$exon->end.")";
#  }
#  print "\n";
#  say "ACCEPTOR TN3: ".$transcript_3->translation()->seq();
#
#
#  return([$transcript_1,$transcript_2,$transcript_3]);
#}
done_testing();
