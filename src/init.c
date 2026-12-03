#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
extern SEXP C_gsim_breeding_pool_values(SEXP,SEXP,SEXP,SEXP);
extern SEXP C_gsim_breeding_checksum(SEXP);
extern SEXP C_gsim_metadata_sample_create_external(SEXP,SEXP,SEXP,SEXP,SEXP);
extern SEXP C_gsim_metadata_read_fam_external(SEXP);
#include <R_ext/Visibility.h>

extern SEXP C_gsim_hapnest_founders(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                     SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                     SEXP, SEXP, SEXP);
extern SEXP C_gsim_hapnest_plan(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_hapnest_chromosome_keys(SEXP);
extern SEXP C_gsim_hapnest_segment_endpoint(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_hapnest_copy_segment(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_hapnest_pair(SEXP, SEXP);
extern SEXP C_gsim_meiosis_materialize(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_meiosis_draw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP);
extern SEXP C_gsim_meiosis_plan(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_pedigree_fill(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_pack(SEXP);
extern SEXP C_gsim_packed_zero(SEXP, SEXP);
extern SEXP C_gsim_packed_set_marker(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_unpack(SEXP);
extern SEXP C_gsim_packed_info(SEXP);
extern SEXP C_gsim_packed_close(SEXP);
extern SEXP C_gsim_packed_word(SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_copy_interval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_materialize_founders(SEXP, SEXP, SEXP, SEXP, SEXP,
                                               SEXP, SEXP, SEXP, SEXP, SEXP,
                                               SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_make_gamete(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                     SEXP);
extern SEXP C_gsim_packed_decode_genotypes(SEXP, SEXP);
extern SEXP C_gsim_packed_bed_sink_create(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_bed_sink_append(SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_bed_sink_finalize(SEXP);
extern SEXP C_gsim_packed_bed_sink_cancel(SEXP);
extern SEXP C_gsim_packed_bed_sink_info(SEXP);
extern SEXP C_gsim_packed_hap_sink_create(SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_hap_sink_append(SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_hap_sink_begin(SEXP, SEXP);
extern SEXP C_gsim_packed_hap_sink_write_batch(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_packed_hap_sink_finalize(SEXP);
extern SEXP C_gsim_packed_hap_sink_cancel(SEXP);
extern SEXP C_gsim_packed_hap_sink_info(SEXP);
extern SEXP C_gsim_packed_hap_reader_open(SEXP);
extern SEXP C_gsim_packed_hap_reader_close(SEXP);
extern SEXP C_gsim_packed_hap_reader_info(SEXP);
extern SEXP C_gsim_packed_hap_reader_load(SEXP, SEXP);
extern SEXP C_gsim_packed_bed_read_all(SEXP, SEXP, SEXP);
extern SEXP C_gsim_metadata_variant_create(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_metadata_sample_create(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_metadata_write_bim(SEXP, SEXP);
extern SEXP C_gsim_metadata_write_fam(SEXP, SEXP);
extern SEXP C_gsim_metadata_read_bim(SEXP);
extern SEXP C_gsim_metadata_read_fam(SEXP);
extern SEXP C_gsim_vcf_sites_open(SEXP);
extern SEXP C_gsim_vcf_sites_close(SEXP);
extern SEXP C_gsim_vcf_sites_next(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_metadata_vcf_open(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_metadata_vcf_start(SEXP, SEXP);
extern SEXP C_gsim_metadata_vcf_next(SEXP);
extern SEXP C_gsim_metadata_vcf_close(SEXP);

extern SEXP C_gsim_bed_read_selected(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_bed_accumulate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_breeding_order(SEXP, SEXP, SEXP);
extern SEXP C_gsim_breeding_select(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_breeding_mate(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_breeding_records(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_breeding_normalize(SEXP, SEXP, SEXP);
extern SEXP C_gsim_breeding_pool_bed(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gsim_breeding_pool_covariance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

extern SEXP C_gsim_boa_values(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);

extern SEXP C_gsim_bed_dominance(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);
extern SEXP C_gsim_packed_mutate(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);
extern SEXP C_gsim_simulation_workflow(SEXP, SEXP);

static const R_CallMethodDef call_methods[] = {
    {"C_gsim_simulation_workflow", (DL_FUNC) &C_gsim_simulation_workflow, 2},
    {"C_gsim_bed_dominance", (DL_FUNC) &C_gsim_bed_dominance, 7},
    {"C_gsim_packed_mutate", (DL_FUNC) &C_gsim_packed_mutate, 7},
    {"C_gsim_boa_values", (DL_FUNC) &C_gsim_boa_values, 8},
    {"C_gsim_breeding_checksum", (DL_FUNC) &C_gsim_breeding_checksum, 1},
    {"C_gsim_metadata_sample_create_external", (DL_FUNC) &C_gsim_metadata_sample_create_external, 5},
    {"C_gsim_metadata_read_fam_external", (DL_FUNC) &C_gsim_metadata_read_fam_external, 1},
    {"C_gsim_breeding_pool_values", (DL_FUNC) &C_gsim_breeding_pool_values, 4},
    {"C_gsim_breeding_order", (DL_FUNC) &C_gsim_breeding_order, 3},
    {"C_gsim_breeding_select", (DL_FUNC) &C_gsim_breeding_select, 6},
    {"C_gsim_breeding_mate", (DL_FUNC) &C_gsim_breeding_mate, 4},
    {"C_gsim_breeding_records", (DL_FUNC) &C_gsim_breeding_records, 11},
    {"C_gsim_breeding_normalize", (DL_FUNC) &C_gsim_breeding_normalize, 3},
    {"C_gsim_breeding_pool_bed", (DL_FUNC) &C_gsim_breeding_pool_bed, 11},
    {"C_gsim_breeding_pool_covariance", (DL_FUNC) &C_gsim_breeding_pool_covariance, 11},
    {"C_gsim_bed_read_selected", (DL_FUNC) &C_gsim_bed_read_selected, 5},
    {"C_gsim_bed_accumulate", (DL_FUNC) &C_gsim_bed_accumulate, 7},
    {"C_gsim_hapnest_founders", (DL_FUNC) &C_gsim_hapnest_founders, 17},
    {"C_gsim_hapnest_plan", (DL_FUNC) &C_gsim_hapnest_plan, 13},
    {"C_gsim_hapnest_chromosome_keys", (DL_FUNC) &C_gsim_hapnest_chromosome_keys, 1},
    {"C_gsim_hapnest_segment_endpoint", (DL_FUNC) &C_gsim_hapnest_segment_endpoint, 4},
    {"C_gsim_hapnest_copy_segment", (DL_FUNC) &C_gsim_hapnest_copy_segment, 5},
    {"C_gsim_hapnest_pair", (DL_FUNC) &C_gsim_hapnest_pair, 2},
    {"C_gsim_meiosis_materialize", (DL_FUNC) &C_gsim_meiosis_materialize, 5},
    {"C_gsim_meiosis_draw", (DL_FUNC) &C_gsim_meiosis_draw, 8},
    {"C_gsim_meiosis_plan", (DL_FUNC) &C_gsim_meiosis_plan, 5},
    {"C_gsim_packed_pedigree_fill", (DL_FUNC) &C_gsim_packed_pedigree_fill, 11},
    {"C_gsim_packed_pack", (DL_FUNC) &C_gsim_packed_pack, 1},
    {"C_gsim_packed_zero", (DL_FUNC) &C_gsim_packed_zero, 2},
    {"C_gsim_packed_set_marker", (DL_FUNC) &C_gsim_packed_set_marker, 5},
    {"C_gsim_packed_unpack", (DL_FUNC) &C_gsim_packed_unpack, 1},
    {"C_gsim_packed_info", (DL_FUNC) &C_gsim_packed_info, 1},
    {"C_gsim_packed_close", (DL_FUNC) &C_gsim_packed_close, 1},
    {"C_gsim_packed_word", (DL_FUNC) &C_gsim_packed_word, 3},
    {"C_gsim_packed_copy_interval", (DL_FUNC) &C_gsim_packed_copy_interval, 6},
    {"C_gsim_packed_materialize_founders", (DL_FUNC) &C_gsim_packed_materialize_founders, 14},
    {"C_gsim_packed_make_gamete", (DL_FUNC) &C_gsim_packed_make_gamete, 7},
    {"C_gsim_packed_decode_genotypes", (DL_FUNC) &C_gsim_packed_decode_genotypes, 2},
    {"C_gsim_packed_bed_sink_create", (DL_FUNC) &C_gsim_packed_bed_sink_create, 4},
    {"C_gsim_packed_bed_sink_append", (DL_FUNC) &C_gsim_packed_bed_sink_append, 3},
    {"C_gsim_packed_bed_sink_finalize", (DL_FUNC) &C_gsim_packed_bed_sink_finalize, 1},
    {"C_gsim_packed_bed_sink_cancel", (DL_FUNC) &C_gsim_packed_bed_sink_cancel, 1},
    {"C_gsim_packed_bed_sink_info", (DL_FUNC) &C_gsim_packed_bed_sink_info, 1},
    {"C_gsim_packed_hap_sink_create", (DL_FUNC) &C_gsim_packed_hap_sink_create, 3},
    {"C_gsim_packed_hap_sink_append", (DL_FUNC) &C_gsim_packed_hap_sink_append, 3},
    {"C_gsim_packed_hap_sink_begin", (DL_FUNC) &C_gsim_packed_hap_sink_begin, 2},
    {"C_gsim_packed_hap_sink_write_batch", (DL_FUNC) &C_gsim_packed_hap_sink_write_batch, 4},
    {"C_gsim_packed_hap_sink_finalize", (DL_FUNC) &C_gsim_packed_hap_sink_finalize, 1},
    {"C_gsim_packed_hap_sink_cancel", (DL_FUNC) &C_gsim_packed_hap_sink_cancel, 1},
    {"C_gsim_packed_hap_sink_info", (DL_FUNC) &C_gsim_packed_hap_sink_info, 1},
    {"C_gsim_packed_hap_reader_open", (DL_FUNC) &C_gsim_packed_hap_reader_open, 1},
    {"C_gsim_packed_hap_reader_close", (DL_FUNC) &C_gsim_packed_hap_reader_close, 1},
    {"C_gsim_packed_hap_reader_info", (DL_FUNC) &C_gsim_packed_hap_reader_info, 1},
    {"C_gsim_packed_hap_reader_load", (DL_FUNC) &C_gsim_packed_hap_reader_load, 2},
    {"C_gsim_packed_bed_read_all", (DL_FUNC) &C_gsim_packed_bed_read_all, 3},
    {"C_gsim_metadata_variant_create", (DL_FUNC) &C_gsim_metadata_variant_create, 6},
    {"C_gsim_metadata_sample_create", (DL_FUNC) &C_gsim_metadata_sample_create, 5},
    {"C_gsim_metadata_write_bim", (DL_FUNC) &C_gsim_metadata_write_bim, 2},
    {"C_gsim_metadata_write_fam", (DL_FUNC) &C_gsim_metadata_write_fam, 2},
    {"C_gsim_metadata_read_bim", (DL_FUNC) &C_gsim_metadata_read_bim, 1},
    {"C_gsim_metadata_read_fam", (DL_FUNC) &C_gsim_metadata_read_fam, 1},
    {"C_gsim_vcf_sites_open", (DL_FUNC) &C_gsim_vcf_sites_open, 1},
    {"C_gsim_vcf_sites_close", (DL_FUNC) &C_gsim_vcf_sites_close, 1},
    {"C_gsim_vcf_sites_next", (DL_FUNC) &C_gsim_vcf_sites_next, 6},
    {"C_gsim_metadata_vcf_open", (DL_FUNC) &C_gsim_metadata_vcf_open, 5},
    {"C_gsim_metadata_vcf_start", (DL_FUNC) &C_gsim_metadata_vcf_start, 2},
    {"C_gsim_metadata_vcf_next", (DL_FUNC) &C_gsim_metadata_vcf_next, 1},
    {"C_gsim_metadata_vcf_close", (DL_FUNC) &C_gsim_metadata_vcf_close, 1},
    {NULL, NULL, 0}
};

void attribute_visible R_init_gsim(DllInfo *dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
