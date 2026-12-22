# Supplementary figures in manuscript citation order.
# The manuscript checks this order against the actual first citations.
supp_figure_stems <- c(
  platform = "platform",
  library_design = "library_design",
  guide_model = "guide_model",
  screen_design = "screen_design",
  reproducibility = "reproducibility",
  external = "external",
  volcano = "volcano",
  power = "power",
  bystander = "bystander",
  offtarget = "offtarget",
  validation = "validation",
  hdr = "hdr",
  ptc_position = "ptc_position",
  effectdist = "effect_distribution",
  predictor_auroc = "predictor_auroc",
  scr1cons = "scr1_conservation",
  genescore = "gene_level",
  gal_condition = "gal_condition",
  ipl1 = "ipl1"
)

supp_figure_stem <- function(key) {
  number <- match(key, names(supp_figure_stems))
  if (is.na(number)) stop("Unknown supplementary figure: ", key)
  file.path("supplementary", sprintf("figS%02d_%s", number, supp_figure_stems[[key]]))
}

supp_figure_path <- function(key) {
  file.path("figures_final", paste0(supp_figure_stem(key), ".png"))
}
