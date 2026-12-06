# Builds data/luad_gene_audit.rda from the frozen genome-wide audit output
# (reference_results_v8_4/genome_wide_audit.csv) of the reproducibility
# archive for the high-dimensional mediation paper
# (Zenodo, doi:10.5281/zenodo.23106680). Only gene-level summaries are kept.
a <- read.csv("reference_results_v8_4/genome_wide_audit.csv")
luad_gene_audit <- data.frame(
  gene = a$gene,
  p = as.integer(a$p),
  n_prom = as.integer(a$n_prom),
  kappa = a$kappa,
  kappaB_mean = a$kappaB_mean,
  kappaB_prom = a$kappaB_prom,
  kappaB_prom_nonprom = a$kappaB_prom_nonprom,
  stringsAsFactors = FALSE
)
save(luad_gene_audit, file = "data/luad_gene_audit.rda", compress = "xz")
