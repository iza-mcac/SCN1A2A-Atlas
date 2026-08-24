library(shiny); library(bslib); library(DT)
library(ggplot2); library(dplyr); library(readr); library(tidyr)
# ---- resolve conflitos se o pacote 'conflicted' estiver ativo na sessão ------
if ("conflicted" %in% loadedNamespaces() || requireNamespace("conflicted", quietly = TRUE)) {
  conflicted::conflicts_prefer(
    dplyr::filter, dplyr::lag, dplyr::setdiff, dplyr::intersect, dplyr::union,
    dplyr::rename, dplyr::count, dplyr::slice, dplyr::first, dplyr::last,
    dplyr::between, dplyr::desc, .quiet = TRUE
  )
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
DATA_DIR <- if (dir.exists("data")) "data" else if (dir.exists(file.path("app","data"))) file.path("app","data") else "."
p  <- function(f) file.path(DATA_DIR, f)
rt <- function(f) suppressMessages(readr::read_tsv(f, show_col_types = FALSE))

# ---- resource identity -------------------------------------------------------
APP_NAME   <- "NaVscape"
GH_URL     <- "https://github.com/iza-mcac/NaVscape"
APP_URL    <- "https://iza-mamede.shinyapps.io/NaVscape/"

datasets_all <- rt(p("datasets_master.tsv"))
datasets <- datasets_all %>% filter(assay %in% c("RNA-seq","ATAC-seq"))
tsne_df     <- rt(p("tsne_coords.tsv"))
de_df       <- rt(p("de_all_datasets.tsv"))
paths_df    <- rt(p("pathways.tsv"))
det_df      <- rt(p("det_all.tsv"))
tsne_det_df <- rt(p("tsne_det_coords.tsv"))
gene_model  <- rt(p("gene_model.tsv"))
gene_mut    <- rt(p("gene_mutations.tsv"))
pca_df      <- tryCatch(rt(p("pca_coords.tsv")), error=function(e) NULL)
pca_var     <- tryCatch(rt(p("pca_variance.tsv")), error=function(e) NULL)

sc_files <- setdiff(list.files(DATA_DIR, pattern = "^sc_.*\\.tsv$", full.names = TRUE), list.files(DATA_DIR, pattern = "^sc_genes_.*\\.tsv$", full.names = TRUE))
sc_list <- setNames(lapply(sc_files, rt), sub("^sc_", "", sub("\\.tsv$", "", basename(sc_files))))
# lista de genes por dataset single-cell (pro seletor de expressão)
sc_gene_files <- list.files(DATA_DIR, pattern = "^sc_genes_.*\\.tsv$", full.names = TRUE)
sc_genes <- setNames(lapply(sc_gene_files, rt),
                     sub("^sc_genes_", "", sub("\\.tsv$", "", basename(sc_gene_files))))

# ---- cores padronizadas: up = vermelho, down = azul --------------------------
COL_UP   <- "#CD5241"
COL_DOWN <- "#207394"
gene_pal <- c(SCN1A = "#207394", SCN2A = "#CD5241")

# mecanismos que exigem aviso de interpretação (contagem do gene-alvo enganosa)
RISK_MECH <- "gene-trap|stoptag|stop-tag|poison|tm1a|hypomorph"

# formata número em notação científica compacta
sci <- function(x) ifelse(is.na(x), "NA", formatC(x, format = "e", digits = 2))

keep_val <- function(x) !is.null(x) && length(x) == 1 && !is.na(x) && x != "All"
make_url <- function(pmid_doi, accession) {
  x <- as.character(pmid_doi)
  if (is.na(x) || x == "" || grepl("^PMID \\(", x)) {
    acc <- as.character(accession)
    if (grepl("^GSE", acc)) return(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", acc))
    sr <- sub("[;,-].*$", "", acc)
    if (grepl("^SRR|^SRX", sr)) return(paste0("https://www.ncbi.nlm.nih.gov/sra/?term=", sr))
    return(NA_character_) }
  if (grepl("^10\\.", x))   return(paste0("https://doi.org/", x))
  if (grepl("^PMID:", x))  return(paste0("https://pubmed.ncbi.nlm.nih.gov/", sub("PMID:","",x)))
  if (grepl("^PMC", x))    return(paste0("https://www.ncbi.nlm.nih.gov/pmc/articles/", sub(" ","",x)))
  if (grepl("^eLife:", x)) return(paste0("https://elifesciences.org/articles/", sub("eLife:","",x)))
  NA_character_ }
datasets$url <- mapply(make_url, datasets$pmid_doi, datasets$accession)
datasets_all$url <- mapply(make_url, datasets_all$pmid_doi, datasets_all$accession)
make_raw_url <- function(accession) {
  acc <- as.character(accession); if (is.na(acc) || acc=="") return(NA_character_)
  first <- sub("[;, ].*$", "", acc); first <- sub("-.*$", "", first)
  if (grepl("^GSE", first)) return(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", first))
  if (grepl("^SR[RX]", first)) return(paste0("https://www.ncbi.nlm.nih.gov/sra/?term=", first))
  if (grepl("^PRJ", first)) return(paste0("https://www.ncbi.nlm.nih.gov/bioproject/", first))
  if (grepl("^GSM", first)) return(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", first))
  NA_character_ }
datasets$raw_url <- sapply(datasets$accession, make_raw_url)
datasets_all$raw_url <- sapply(datasets_all$accession, make_raw_url)

# helper: coluna de gene harmonizada (ortologia). usa gene_key se existir.
de_gcol  <- if ("gene_key" %in% names(de_df)) "gene_key" else "gene"
det_gcol <- if ("gene_key" %in% names(det_df)) "gene_key" else "gene_name"

org_ch  <- c("All", sort(unique(datasets$organism)))
chan_ch <- c("All","SCN1A","SCN2A")
study_ch <- sort(unique(de_df$dataset))
sc_ch <- names(sc_list)

# DT com botão de export CSV (Buttons extension)
dt_csv <- function(df, ...) {
  datatable(df, extensions = "Buttons", rownames = FALSE,
            options = list(dom = "Bfrtip", buttons = c("csv"), ...))
}

# ---- helper de download de plots em PDF -------------------------------------
# guarda o último objeto ggplot de cada output pra servir no downloadHandler
.plot_store <- new.env(parent = emptyenv())
render_dl <- function(id, expr, env = parent.frame()) {
  # avalia a expressão do plot, guarda o objeto e devolve pro renderPlot
  force(id)
  pl <- eval(expr, envir = env)
  assign(id, pl, envir = .plot_store)
  pl
}
dl_handler <- function(id, width = 10, height = 7) {
  downloadHandler(
    filename = function() paste0(id, ".pdf"),
    content = function(file) {
      pl <- tryCatch(get(id, envir = .plot_store), error = function(e) NULL)
      validate(need(!is.null(pl), "Generate the plot first."))
      ggplot2::ggsave(file, plot = pl, device = grDevices::cairo_pdf,
                      width = width, height = height)
    })
}
# botão pequeno pra por no header de cada card de plot
dl_btn <- function(id) downloadButton(paste0("dl_", id), "PDF",
                                      class = "btn-sm btn-outline-secondary",
                                      style = "float:right;margin-top:-4px;")

# ---- helpers do User guide (guia da Bárbara) --------------------------------
gt_ <- function(term, def) tags$tr(
  tags$td(tags$b(term), style = "padding:5px 14px 5px 0;vertical-align:top;white-space:nowrap;color:#36464d;border-bottom:1px solid #f0f0f0"),
  tags$td(def, style = "padding:5px 0;vertical-align:top;border-bottom:1px solid #f0f0f0"))
note_ <- function(label, txt, bar = "#d0d0d0", bg = "#f5f5f5") div(
  style = sprintf("border-left:3px solid %s;background:%s;padding:6px 12px;margin:4px 0 8px;", bar, bg),
  tags$b(label), " ", txt)
mod_ <- function(title, body, ...) tagList(
  tags$h5(title), tags$p(class = "just", body), ...)
guide_css_ <- tags$style(HTML("
  .guide-panel { font-size: 0.95rem; }
  .guide-panel p, .guide-panel li, .guide-panel td {
    font-size: 0.95rem; line-height: 1.5; }
  .guide-panel > .card > .card-body > p,
  .guide-panel p.just { text-align: justify; }
  .guide-panel p { margin-bottom: 0.5rem; }
  .guide-panel p.just { margin-bottom: 0.4rem; }
  .guide-panel li { margin-bottom: 0.25rem; }
  .guide-panel .card-header { font-size: 1.1rem; font-weight: 600; }
  .guide-panel h5 { font-size: 1rem; font-weight: 600; margin: 1rem 0 0.35rem; }
  .guide-panel h5:first-child { margin-top: 0; }"))

ui <- page_navbar(
  title = APP_NAME, theme = bs_theme(version = 5, primary = "#207394"),
  
  # ---------------- User guide (Bárbara) ----------------
  nav_panel("User guide", icon = icon("book-open"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             guide_css_,
                                             helpText(tags$b("Notation")),
                                             helpText(tags$span(style = "color:#207394", "SCN1A"), " and ",
                                                      tags$span(style = "color:#CD5241", "SCN2A"), " keep the same colours throughout the application."),
                                             helpText("log2FC < 0 = lower abundance in the perturbed arm."),
                                             helpText("Opaque bars meet the significance threshold; translucent bars do not."),
                                             hr(),
                                             helpText("Full guide and data dictionary:"),
                                             helpText(tags$a(href = GH_URL, target = "_blank", "GitHub repository"))),
                           div(class = "guide-panel",
                               card(card_header("About this resource"),
                                    tags$p(APP_NAME, " is a manually curated collection of functional-genomics datasets addressing ",
                                           tags$b("SCN1A"), " and ", tags$b("SCN2A"), ", the paralogous genes encoding the voltage-gated sodium channels NaV1.1 and NaV1.2. Every dataset was selected through a systematic review and reprocessed from raw reads through a single quantification pipeline, so that differences between studies reflect biology and design rather than the processing convention of each laboratory."),
                                    tags$p("The allele mechanism of every record was curated from the full text of the source publication, so that studies can be grouped by what was actually perturbed rather than by how the accession was labelled. Gene identifiers are resolved through one-to-one orthologue groups, so a single query returns human and mouse records together."),
                                    tags$p(style = "color:#6c757d;font-size:0.9em", "18 datasets (10 SCN1A, 8 SCN2A; 8 human, 10 mouse). No programming or prior download of data is required.")),
                               card(card_header("Recommended workflow"),
                                    tags$ol(
                                      tags$li(tags$b("Define the context."), " Select organism, channel and gene in the sidebar of the module."),
                                      tags$li(tags$b("Read the main panel."), " Each module below carries a note on how the plot should be interpreted."),
                                      tags$li(tags$b("Verify the source."), " Consult the Datasets module for sample size, curated allele mechanism and tissue. The allele mechanism determines what a measurement at the perturbed locus can report, and no result should be interpreted without it."))),
                               card(card_header("Modules"),
                                    mod_("Datasets \u2014 curated master table",
                                         "Filters the collection by gene, organism, assay, mechanism and processing status. The gene-model map places each allele on the exon structure of the canonical transcripts, with gene-wide perturbations drawn as a track beneath the point variants."),
                                    mod_("Gene DE \u2014 gene-level differential expression",
                                         "Returns the gene-level result for the selected gene across all contrasts at once. Each bar is one contrast, defined as perturbation versus the matched control arm designated by the original authors.",
                                         note_("Interpretation:", "bars to the left indicate lower abundance in the perturbed arm; bars to the right, higher abundance.")),
                                    mod_("DET \u2014 transcript-level differential expression",
                                         "Resolves changes gene-level analysis does not detect, since total abundance may remain constant while the proportion between isoforms shifts. Tested with swish, which propagates inferential replicate uncertainty; transcripts the expectation-maximisation step cannot separate were grouped with Terminus into a single testable unit.",
                                         note_("Interpretation:", "identify the transcripts with the largest change and verify, in the Datasets module, whether the study design addressed that mechanism.")),
                                    mod_("t-SNE \u2014 sample-level structure",
                                         "Projects all samples in two dimensions, with the colouring switchable between gene, organism, dataset and mutation, and the feature space switchable between gene-level and transcript-level.",
                                         note_("Interpretation:", "begin by colouring the embedding by dataset. This module is descriptive: samples were quantified through a common pipeline, but no cross-study batch correction was applied and contrasts are never constructed across studies. Structure following the dataset annotation reflects study of origin rather than biology.")),
                                    mod_("Single-cell \u2014 cell-type resolution",
                                         "Processed droplet single-cell and single-nucleus embeddings, quantified with alevin and harmonised to a common schema with a standardised per-cell channel-expression column.",
                                         note_("Interpretation:", "consult the per-type cell counts. Cell types represented by few cells do not support conclusions.")),
                                    mod_("Studies \u2014 per-study view",
                                         "The complete result of a single study, combining gene- and transcript-level volcano plots with enrichment summaries for the selected contrast."),
                                    mod_("Pathways \u2014 processes recurring across studies",
                                         "Pathways altered in more than one study, with a control for the minimum number of studies required.")),
                               card(card_header("Glossary"),
                                    tags$table(style = "width:100%",
                                               gt_("Allele mechanism", "What was actually perturbed: gene trap, engineered protein-null, patient nonsense or frameshift, knock-in missense, poison-exon knock-in, regulatory-interval deletion, or conditional knockout. Curated from the full text of each publication."),
                                               gt_("Contrast", "Perturbation versus the matched control arm designated by the original authors. Defined within a study, never across studies."),
                                               gt_("DEG / DET", "Differentially expressed gene / transcript. A transcript may differ between arms while the gene-level total remains unchanged."),
                                               gt_("log2FC", "Log2 of the ratio between perturbation and control. Zero indicates no change; +1 a doubling; \u22121 a halving."),
                                               gt_("padj / qvalue", "The p-value adjusted for multiple testing. The conventional threshold is 0.05."),
                                               gt_("Poison exon", "An exon whose inclusion introduces a premature termination codon, directing the transcript to nonsense-mediated decay rather than translation."),
                                               gt_("Haploinsufficiency", "A single functional copy of the gene is insufficient for normal function."),
                                               gt_("Orthologue mapping", "One-to-one correspondence between human and mouse genes, so that a query returns records from both species together."),
                                               gt_("t-SNE / UMAP", "Dimensionality reduction to two dimensions. Proximity indicates similarity of profile; axis values have no biological interpretation."))),
                               card(card_header("Interpretation and limitations"),
                                    tags$p(tags$b("Expected concordance between studies."), " Liao and colleagues perturbed SCN2A by three independent strategies in the same system and laboratory, and reported expression profiles correlating at 0.202 between the two CRISPR edits and at 0.343 and 0.335 between CRISPR interference and each edit. Two of those perturbations correspond to datasets in this collection. Concordance between studies that differ additionally in species, tissue, developmental stage and allele class should therefore be read against 0.2 to 0.35 rather than against zero, and low convergence is the expected outcome."),
                                    tags$ul(
                                      tags$li(tags$b("No gain-of-function perturbation is represented."), " The records model loss of function, haploinsufficiency, a hypomorphic allele and regulatory changes; no study addressing the gain-versus-loss axis deposited reprocessable raw data."),
                                      tags$li(tags$b("Coverage is stated as of the search date."), " Candidate datasets were identified between 2 and 6 May 2025 and the table is re-queried at each release. Exhaustiveness is not claimed."),
                                      tags$li(tags$b("Author-processed outputs were not aggregated."), " Records deposited only as count matrices are curated for mechanism but carry no differential expression results."),
                                      tags$li(tags$b("The resource does not establish causality"), " and is not intended for diagnostic or therapeutic decisions."),
                                      tags$li(tags$b("The resource is not a meta-analysis."), " Presenting contrasts alongside one another is not equivalent to combining them statistically."))),
                               card(card_header("Methods, code and citation"),
                                    tags$p("Bulk reads were quantified with Salmon v1.10.9 in selective-alignment mode with Gibbs posterior sampling (100 replicates) against GENCODE v49 (human) and vM39 (mouse). Transcript-level estimates were imported with tximport and tximeta, summarised to gene level and tested with DESeq2; transcript-level testing used swish (fishpond) with Terminus grouping. Droplet single-cell and single-nucleus data were quantified with alevin. All application inputs are produced by a single reproducible build script."),
                                    tags$p(tags$b("Citation: "), "[full reference]"),
                                    tags$p(tags$b("Code, curated table and data dictionary: "),
                                           tags$a(href = GH_URL, target = "_blank", GH_URL)))))),
  
  nav_panel("Datasets", icon = icon("table"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             selectInput("f_org","Organism",org_ch),
                                             selectInput("f_chan","Channel (SCN1A/SCN2A)",chan_ch),
                                             selectInput("f_sub","Assay subtype",c("All", sort(unique(datasets$assay_subtype)))),
                                             hr(), helpText("Organism then channel. Link column opens the paper.")),
                           card(card_header("Master dataset table"), DTOutput("dt_datasets")),
                           card(card_header("Row detail"), uiOutput("row_detail")),
                           card(card_header(span("Gene map \u2014 mutation location per dataset", dl_btn("gene_map"))),
                                helpText("Click a marker to identify the dataset."),
                                plotOutput("gene_map", click = "map_click", height = "340px"),
                                verbatimTextOutput("map_info")))),
  
  nav_panel("t-SNE", icon = icon("braille"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             radioButtons("tsne_space","Feature space",
                                                          c("Gene-level (DEG)"="gene", "Transcript-level (DET)"="det")),
                                             radioButtons("tsne_color","Color by",c("Gene"="gene","Organism"="organism","Dataset"="dataset","Mutation"="mutation")),
                                             conditionalPanel("input.tsne_space == 'det'",
                                                              radioButtons("tsne_det_color","Transcript-level color by",
                                                                           c("Mutation"="mutation","Zygosity"="zygosity","Allele"="allele",
                                                                             "Species"="species","Background"="background"))),
                                             checkboxInput("tsne_nowt","Hide controls (WT)",FALSE),
                                             hr(), helpText("Switch between gene-level and transcript-level embeddings. Click a point.")),
                           card(card_header(span(textOutput("tsne_head", inline = TRUE), dl_btn("tsne_plot"))),
                                plotOutput("tsne_plot", click="tsne_click", height="560px")),
                           card(card_header("Selected sample"), verbatimTextOutput("tsne_info")))),
  
  nav_panel("PCA", icon = icon("chart-scatter"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             radioButtons("pca_org","Organism", c("mouse","human")),
                                             radioButtons("pca_corr","Correction",
                                                          c("Uncorrected (raw structure)"="uncorrected",
                                                            "Dataset-corrected"="corrected")),
                                             selectInput("pca_color","Color by",
                                                         c("Dataset"="dataset","Gene"="gene","Genotype"="genotype","Mutation"="mutation")),
                                             hr(),
                                             helpText("Uncorrected: dataset explains ~93\u201399% of PC1 \u2014 absolute expression is structured by study, not by perturbation. The atlas therefore compares paired effects (log2FC within contrast), not absolute expression between studies.")),
                           navset_tab(
                             nav_panel("PCA plot",
                                       card(card_header(span(textOutput("pca_title", inline = TRUE), dl_btn("pca_plot"))), plotOutput("pca_plot", height="540px"))),
                             nav_panel("Variance explained (R\u00b2)",
                                       card(card_header("How much of each PC each covariate explains"),
                                            helpText("ANOVA R\u00b2 of each covariate on PC1\u2013PC5 (uncorrected embedding). High dataset R\u00b2 on PC1 = technical structure dominates."),
                                            DTOutput("pca_var_table")))))),
  
  nav_panel("Gene DE", icon = icon("dna"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             selectInput("de_org","Organism",org_ch),
                                             selectInput("de_chan","Channel (SCN1A/SCN2A)",chan_ch),
                                             selectizeInput("de_gene","Search gene (ortholog-harmonized)",choices=NULL,options=list(placeholder="e.g. SCN2A")),
                                             sliderInput("de_padj","padj",0,1,0.05,step=0.01),
                                             hr(), helpText("Gene search is harmonized across species: SCN2A and Scn2a are the same key.")),
                           card(card_header(span(textOutput("de_title", inline = TRUE), dl_btn("de_plot"))), uiOutput("de_allele_note"),
                                plotOutput("de_plot", height="540px")),
                           card(card_header("Values"), DTOutput("de_table")))),
  
  nav_panel("DET", icon = icon("wave-square"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             selectInput("det_org","Organism",org_ch),
                                             selectInput("det_chan","Channel (SCN1A/SCN2A)",chan_ch),
                                             selectizeInput("det_gene","Search gene (ortholog-harmonized)",choices=NULL,options=list(placeholder="e.g. SCN2A")),
                                             sliderInput("det_q","qvalue",0,1,0.05,step=0.01),
                                             hr(), helpText("Organism -> channel -> gene. The transcript-level t-SNE lives in the t-SNE tab.")),
                           card(card_header(span(textOutput("det_title", inline = TRUE), dl_btn("det_plot"))), plotOutput("det_plot",height="560px")),
                           card(card_header("Transcripts"), DTOutput("det_table")))),
  
  nav_panel("Single-cell", icon = icon("circle-nodes"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             selectInput("sc_ds","Dataset", sc_ch),
                                             radioButtons("sc_color","Color by",
                                                          c("Cell type"="cell_type","Sample"="sample","Cluster"="cluster",
                                                            "Channel expr"="expr","Gene expr"="gene")),
                                             conditionalPanel("input.sc_color == 'gene'",
                                                              selectizeInput("sc_gene","Gene", choices=NULL, options=list(placeholder="e.g. Scn2a"))),
                                             hr(), helpText("Per-dataset UMAP. Colour by cell type, channel, or any curated / cluster-variable gene.")),
                           card(card_header(span(textOutput("sc_title", inline = TRUE), dl_btn("sc_umap"))), plotOutput("sc_umap", height="600px")),
                           card(card_header("Cells per type"), DTOutput("sc_table")))),
  
  nav_panel("Studies", icon = icon("book"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             selectInput("st_study","Study", study_ch),
                                             uiOutput("st_contrast_ui"),
                                             hr(), helpText("Volcano (DEG & DET, top 30 labelled) + top pathways for this study.")),
                           card(card_header(textOutput("st_head")), uiOutput("st_link")),
                           navset_tab(
                             nav_panel("Volcano DEG", card(card_header(span("Volcano DEG", dl_btn("volcano_deg"))), plotOutput("volcano_deg", height="560px"))),
                             nav_panel("Volcano DET", card(card_header(span("Volcano DET", dl_btn("volcano_det"))), plotOutput("volcano_det", height="560px"))),
                             nav_panel("Top pathways", card(card_header(span("Top pathways", dl_btn("st_paths"))), plotOutput("st_paths", height="520px")))))),
  
  nav_panel("Pathways", icon = icon("diagram-project"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             sliderInput("path_min","Min. datasets sharing",1,6,1),
                                             hr(), helpText("Pathways across datasets = shared biology.")),
                           card(card_header(span("Shared pathways", dl_btn("path_plot"))), plotOutput("path_plot", height="620px")),
                           card(card_header("Pathway x dataset"), DTOutput("path_table")))),
  
  nav_panel("About", icon = icon("circle-info"),
            layout_sidebar(sidebar = sidebar(width = 260,
                                             helpText("Methods, versions, and how to cite.")),
                           card(card_header(APP_NAME), uiOutput("about_body")))),
  
  nav_spacer(),
  nav_item(tags$a(href=GH_URL, target="_blank", "GitHub"))
)

server <- function(input, output, session) {
  
  # ---------------- Datasets ----------------
  ds_filt <- reactive({ d <- datasets
  if (keep_val(input$f_org))  d <- d[d$organism == input$f_org, ]
  if (keep_val(input$f_chan)) d <- d[d$gene == input$f_chan, ]
  if (keep_val(input$f_sub))  d <- d[d$assay_subtype == input$f_sub, ]
  d })
  output$dt_datasets <- renderDT({ d <- ds_filt()
  d$Link <- ifelse(is.na(d$url),"",paste0("<a href='",d$url,"' target='_blank'>open</a>"))
  d$Raw <- ifelse(is.na(d$raw_url),"",paste0("<a href='",d$raw_url,"' target='_blank'>SRA/GEO</a>"))
  d$InHouse <- ifelse(isTRUE(d$in_house) | d$in_house %in% c("TRUE","true"), "yes","")
  d %>% select(any_of(c("dataset_id","gene","organism","assay_subtype","n_samples",
                        "mechanism","processing_status","readout_target","gene_DE_available",
                        "transcript_DE_available","InHouse","Link","Raw"))) %>%
    datatable(selection="single",rownames=FALSE,escape=FALSE, extensions="Buttons",
              options=list(pageLength=18,scrollX=TRUE,scrollY="420px",
                           dom="Bfrtip", buttons=c("csv"))) %>%
    formatStyle("gene",target="row",backgroundColor=styleEqual(c("SCN1A","SCN2A"),c("#eaf3f7","#fdeeea"))) })
  output$row_detail <- renderUI({ sel <- input$dt_datasets_rows_selected
  if (is.null(sel)) return(em("Select a row above."))
  r <- ds_filt()[sel, ]
  link <- if (!is.na(r$url)) tags$a(href=r$url,target="_blank","Open paper/data") else "no link"
  rawlink <- if (!is.na(r$raw_url)) tags$a(href=r$raw_url,target="_blank","SRA/GEO raw") else "no raw link"
  badges <- tagList()
  if (isTRUE(r$in_house) || r$in_house %in% c("TRUE","true")) badges <- tagList(badges, span(class="badge bg-primary","in-house"))
  if (isTRUE(r$needs_check) || r$needs_check %in% c("TRUE","true")) badges <- tagList(badges, " ", span(class="badge bg-warning text-dark","needs check"))
  dc <- if (!is.na(r$design_caveat)) tags$li(strong("Design caveat: "), r$design_caveat) else NULL
  tagList(h5(strong(r$dataset_id), " ", badges),
          tags$ul(tags$li(strong("Paper: "),link), tags$li(strong("Raw data: "),rawlink),
                  tags$li(strong("Source: "),r$source_paper),
                  tags$li(strong("Genotypes: "),r$genotypes), tags$li(strong("System: "),r$tissue_system),
                  tags$li(strong("Readout: "), r$readout_target),
                  tags$li(strong("Accessions: "),tags$code(r$accession)),
                  tags$li(strong("Mechanism: "),r$mechanism),
                  tags$li(strong("Processing: "), r$processing_status), dc)) })
  
  output$gene_map <- renderPlot({ render_dl("gene_map", quote({
    yb <- c(SCN1A=2, SCN2A=1); ex <- gene_model; mk <- gene_mut
    pl <- ggplot() + xlim(-0.05,1.20) + ylim(0.55,2.75)
    for (g in c("SCN1A","SCN2A")) { y <- yb[[g]]; e <- ex[ex$gene==g,]
    pl <- pl + annotate("segment",x=0,xend=1,y=y,yend=y,color="grey70",linewidth=0.8) +
      annotate("rect",xmin=e$x0,xmax=pmax(e$x1,e$x0+0.004),ymin=y-0.08,ymax=y+0.08,fill=gene_pal[[g]]) +
      annotate("text",x=-0.03,y=y+0.22,label=g,hjust=0,fontface="bold",size=5)
    gw <- mk[mk$gene==g & mk$kind=="genewide",]
    if (nrow(gw)>0) pl <- pl + annotate("segment",x=0,xend=1,y=y-0.20,yend=y-0.20,color=gene_pal[[g]],linewidth=2,alpha=0.25)
    pts <- mk[mk$gene==g & mk$kind %in% c("point","promoter"),]
    if (nrow(pts)>0){ pts$xx <- ifelse(is.na(pts$frac),0,pts$frac)
    pl <- pl + annotate("point",x=pts$xx,y=y+0.08,shape=25,size=3.2,fill="black") +
      annotate("text",x=pts$xx,y=y+0.38,label=pts$label,angle=25,hjust=0,size=3.2) } }
    pl + coord_cartesian(clip="off") + theme_void() + theme(plot.margin=margin(40,60,20,20)) })) })
  output$dl_gene_map <- dl_handler("gene_map", width = 11, height = 4)
  output$map_info <- renderText({ cl <- input$map_click
  if (is.null(cl)) return("Click a mutation marker (triangle).")
  g <- if (cl$y > 1.5) "SCN1A" else "SCN2A"
  pts <- gene_mut[gene_mut$gene==g & gene_mut$kind %in% c("point","promoter"),]
  if (nrow(pts)==0) return("No point markers on this gene.")
  pts$xx <- ifelse(is.na(pts$frac),0,pts$frac); i <- which.min(abs(pts$xx-cl$x))
  if (abs(pts$xx[i]-cl$x) > 0.06) return("No marker near the click.")
  paste0("Dataset: ",pts$dataset[i],"\nMutation: ",pts$label[i],"\nGene: ",g,"\nNote: ",pts$note[i]) })
  
  # ---------------- t-SNE (gene-level + transcript-level unified) ----------------
  tsne_view <- reactive({
    if (identical(input$tsne_space, "det")) {
      df <- tsne_det_df
      if (isTRUE(input$tsne_nowt) && "mutation" %in% names(df)) df <- df %>% filter(mutation!="WT")
    } else {
      df <- tsne_df
      if (isTRUE(input$tsne_nowt)) df <- df %>% filter(mutation!="WT")
    }
    df })
  output$tsne_head <- renderText({
    if (identical(input$tsne_space, "det")) "Sample embedding (transcript-level)" else "Sample embedding (gene-level)" })
  output$tsne_plot <- renderPlot({ render_dl("tsne_plot", quote({
    df <- tsne_view(); validate(need(nrow(df)>0,"No samples."))
    if (identical(input$tsne_space, "det")) {
      cc <- input$tsne_det_color %||% "mutation"; if (!cc %in% names(df)) cc <- "mutation"
      ggplot(df, aes(TSNE1,TSNE2,color=.data[[cc]])) + geom_point(size=3,alpha=0.85) +
        labs(color=tools::toTitleCase(cc), subtitle="transcript-level") +
        theme_minimal(base_size=14) + theme(panel.grid.minor=element_blank())
    } else {
      cc <- input$tsne_color %||% "gene"
      ggplot(df, aes(TSNE1,TSNE2,color=.data[[cc]])) + geom_point(size=3,alpha=0.85) +
        { if (cc=="gene") scale_color_manual(values=gene_pal) else NULL } +
        labs(color=tools::toTitleCase(cc), subtitle="gene-level") +
        theme_minimal(base_size=14) + theme(panel.grid.minor=element_blank())
    } })) })
  output$dl_tsne_plot <- dl_handler("tsne_plot", width = 9, height = 7)
  output$tsne_info <- renderText({ cl <- input$tsne_click; if (is.null(cl)) return("Click a point.")
  df <- tsne_view()
  np <- nearPoints(df,cl,xvar="TSNE1",yvar="TSNE2",threshold=20,maxpoints=1)
  if (nrow(np)==0) return("No point nearby.")
  if (identical(input$tsne_space, "det")) {
    paste0("Sample: ",np$sample,"\nDataset: ",np$dataset,"\nMutation: ",np$mutation,
           "\nZygosity: ",np$zygosity %||% "NA","\nAllele: ",np$allele %||% "NA")
  } else {
    paste0("Sample: ",np$sample,"\nDataset: ",np$dataset,"\nGene: ",np$gene,"\nMutation: ",np$mutation)
  } })
  
  # ---------------- PCA ----------------
  pca_view <- reactive({ req(pca_df)
    pca_df %>% filter(organism == input$pca_org, correction == input$pca_corr) })
  output$pca_title <- renderText(sprintf("%s \u2014 %s (PC1 vs PC2)", input$pca_org, input$pca_corr))
  output$pca_plot <- renderPlot({ render_dl("pca_plot", quote({
    d <- pca_view(); validate(need(!is.null(d) && nrow(d)>0,"No PCA data."))
    cc <- input$pca_color %||% "dataset"
    ve <- NULL
    if (!is.null(pca_var)) {
      v1 <- pca_var$R2[pca_var$organism==input$pca_org & pca_var$PC=="PC1" & pca_var$variable=="dataset"]
      v2 <- pca_var$R2[pca_var$organism==input$pca_org & pca_var$PC=="PC2" & pca_var$variable=="dataset"]
      if (length(v1)) ve <- sprintf("dataset R\u00b2: PC1=%.2f  PC2=%.2f", v1[1], v2[1])
    }
    ggplot(d, aes(PC1, PC2, color=.data[[cc]])) + geom_point(size=3, alpha=0.85) +
      { if (cc=="gene") scale_color_manual(values=gene_pal) else NULL } +
      labs(color=tools::toTitleCase(cc), subtitle=ve) +
      theme_minimal(base_size=14) + theme(panel.grid.minor=element_blank()) })) })
  output$dl_pca_plot <- dl_handler("pca_plot", width = 9, height = 7)
  output$pca_var_table <- renderDT({ req(pca_var)
    pca_var %>% filter(organism==input$pca_org) %>%
      mutate(R2=round(R2,3)) %>% arrange(PC, desc(R2)) %>%
      dt_csv(pageLength=20, scrollX=TRUE) })
  
  # ---------------- Gene DE (ortholog-harmonized) ----------------
  de_ids <- reactive({ ids <- datasets_all$dataset_id
  if (keep_val(input$de_org))  ids <- ids[datasets_all$organism==input$de_org]
  if (keep_val(input$de_chan)) ids <- intersect(ids, datasets_all$dataset_id[datasets_all$gene==input$de_chan])
  ids })
  de_genes <- reactive({ sort(unique(de_df[[de_gcol]][de_df$dataset %in% de_ids()])) })
  observeEvent(de_genes(), { g <- de_genes(); updateSelectizeInput(session,"de_gene",choices=g,
                                                                   selected=if ("SCN2A" %in% g) "SCN2A" else g[1], server=TRUE) })
  de_sub <- reactive({ req(input$de_gene)
    de_df %>% filter(.data[[de_gcol]]==input$de_gene, dataset %in% de_ids()) %>%
      mutate(sig=padj<input$de_padj, label=paste(dataset,contrast,sep=" - ")) })
  output$de_title <- renderText(sprintf("%s - log2FC across datasets", input$de_gene %||% ""))
  # nota condicional: se o gene consultado É o alvo E algum dataset tem mecanismo de risco
  output$de_allele_note <- renderUI({ d <- de_sub(); req(nrow(d)>0)
  tgt <- toupper(input$de_gene %||% "") %in% c("SCN1A","SCN2A")
  if (!tgt) return(NULL)
  risky <- datasets_all %>% filter(dataset_id %in% d$dataset,
                                   grepl(RISK_MECH, mechanism, ignore.case=TRUE))
  if (nrow(risky)==0) return(NULL)
  div(class="alert alert-warning", style="font-size:0.9em",
      strong("Allele-type caution: "),
      "for the target gene, some datasets use gene-trap / poison-exon / hypomorph alleles where a truncated transcript upstream of the cassette is still counted \u2014 the gene-level value may not reflect functional dosage. Affected: ",
      paste(risky$dataset_id, collapse=", "), ".") })
  output$de_plot <- renderPlot({ render_dl("de_plot", quote({
    d <- de_sub(); validate(need(nrow(d)>0,"No data."))
    d$label <- factor(d$label, levels=d$label[order(d$log2FoldChange)])
    d$dir <- ifelse(d$log2FoldChange >= 0, "up", "down")
    ggplot(d, aes(log2FoldChange,label,fill=dir,alpha=sig)) + geom_col() + geom_vline(xintercept=0,linewidth=0.3) +
      scale_fill_manual(values=c(up=COL_UP, down=COL_DOWN), name="direction") +
      scale_alpha_manual(values=c(`TRUE`=1,`FALSE`=0.35),guide="none") +
      labs(x="log2 fold change",y=NULL,caption="Solid = passes padj; red = up, blue = down") +
      theme_minimal(base_size=13) })) })
  output$dl_de_plot <- dl_handler("de_plot", width = 9, height = 7)
  output$de_table <- renderDT({ de_sub() %>% arrange(padj) %>%
      select(any_of(c("dataset","contrast","gene",de_gcol,"log2FoldChange","padj"))) %>%
      mutate(padj = sci(padj)) %>% dt_csv(pageLength=10) })
  
  # ---------------- DET ----------------
  det_ids <- reactive({ ids <- datasets_all$dataset_id
  if (keep_val(input$det_org))  ids <- ids[datasets_all$organism==input$det_org]
  if (keep_val(input$det_chan)) ids <- intersect(ids, datasets_all$dataset_id[datasets_all$gene==input$det_chan])
  ids })
  det_genes <- reactive({ sort(unique(det_df[[det_gcol]][det_df$dataset %in% det_ids()])) })
  observeEvent(det_genes(), { g <- det_genes(); updateSelectizeInput(session,"det_gene",choices=g,
                                                                     selected=if ("SCN2A" %in% g) "SCN2A" else g[1], server=TRUE) })
  det_sub <- reactive({ req(input$det_gene)
    det_df %>% filter(.data[[det_gcol]]==input$det_gene, dataset %in% det_ids()) %>%
      mutate(sig=qvalue<input$det_q, label=paste(transcript_name,dataset,contrast,sep=" - ")) })
  output$det_title <- renderText(sprintf("%s - transcripts (DET)", input$det_gene %||% ""))
  output$det_plot <- renderPlot({ render_dl("det_plot", quote({
    d <- det_sub(); validate(need(nrow(d)>0,"No transcripts."))
    d <- d %>% arrange(desc(abs(log2FC))) %>% head(40); d$label <- factor(d$label,levels=d$label[order(d$log2FC)])
    d$dir <- ifelse(d$log2FC >= 0, "up", "down")
    ggplot(d, aes(log2FC,label,fill=dir,alpha=sig)) + geom_col() + geom_vline(xintercept=0,linewidth=0.3) +
      scale_fill_manual(values=c(up=COL_UP, down=COL_DOWN), name="direction") +
      scale_alpha_manual(values=c(`TRUE`=1,`FALSE`=0.35),guide="none") +
      labs(x="log2FC (transcript)",y=NULL,caption="top 40 by |log2FC|; red = up, blue = down") +
      theme_minimal(base_size=11) })) })
  output$dl_det_plot <- dl_handler("det_plot", width = 9, height = 7)
  output$det_table <- renderDT({ det_sub() %>% arrange(qvalue) %>%
      select(any_of(c("transcript_name","dataset","contrast","log2FC","qvalue"))) %>%
      mutate(qvalue = sci(qvalue)) %>% dt_csv(pageLength=10, scrollX=TRUE) })
  
  # ---------------- Single-cell ----------------
  sc_cur <- reactive({ req(input$sc_ds); sc_list[[input$sc_ds]] })
  # atualiza o seletor de gene com os genes disponíveis do dataset
  observeEvent(input$sc_ds, {
    gl <- sc_genes[[input$sc_ds]]
    choices <- if (!is.null(gl)) gl$gene else character(0)
    sel <- if (length(choices)) {
      cand <- intersect(c("Scn2a","SCN2A","Scn1a","SCN1A"), choices); if (length(cand)) cand[1] else choices[1]
    } else NULL
    updateSelectizeInput(session, "sc_gene", choices = choices, selected = sel, server = TRUE)
  })
  output$sc_title <- renderText(sprintf("%s - single-cell UMAP (%s cells)", input$sc_ds %||% "", nrow(sc_cur() %||% data.frame())))
  output$sc_umap <- renderPlot({ render_dl("sc_umap", quote({
    d <- sc_cur(); req(!is.null(d)); cc <- input$sc_color
    if (cc == "expr") {
      ggplot(d, aes(UMAP1, UMAP2, color = expr)) + geom_point(size=0.5, alpha=0.6) +
        scale_color_gradient(low="grey85", high=COL_UP) +
        labs(color="channel\nexpr") + theme_minimal(base_size=13) + theme(panel.grid.minor=element_blank())
    } else if (cc == "gene") {
      g <- input$sc_gene; validate(need(!is.null(g) && g %in% names(d), "Pick a gene."))
      ggplot(d, aes(UMAP1, UMAP2, color = .data[[g]])) + geom_point(size=0.5, alpha=0.6) +
        scale_color_gradient(low="grey85", high=COL_DOWN) +
        labs(color=paste0(g,"\nlog1p")) + theme_minimal(base_size=13) + theme(panel.grid.minor=element_blank())
    } else {
      ggplot(d, aes(UMAP1, UMAP2, color = .data[[cc]])) + geom_point(size=0.5, alpha=0.6) +
        guides(color=guide_legend(override.aes=list(size=3))) +
        theme_minimal(base_size=13) + theme(panel.grid.minor=element_blank()) } })) })
  output$dl_sc_umap <- dl_handler("sc_umap", width = 9, height = 7)
  output$sc_table <- renderDT({ d <- sc_cur(); req(!is.null(d))
  d %>% count(cell_type, name="cells") %>% arrange(desc(cells)) %>% dt_csv(pageLength=10) })
  
  # ---------------- Studies ----------------
  st_contrasts <- reactive({ req(input$st_study)
    sort(unique(de_df$contrast[de_df$dataset == input$st_study])) })
  output$st_contrast_ui <- renderUI({ ct <- st_contrasts()
  selectInput("st_contrast","Contrast", if (length(ct)) ct else "n/a") })
  st_meta <- reactive({ datasets_all[datasets_all$dataset_id == input$st_study, ] })
  output$st_head <- renderText(sprintf("%s", input$st_study %||% ""))
  output$st_link <- renderUI({ r <- st_meta(); if (nrow(r)==0) return(NULL)
  u <- r$url[1]; if (is.na(u)) return(em(r$source_paper[1]))
  tagList(tags$a(href=u, target="_blank", r$source_paper[1] %||% "paper"), " \u00b7 ", r$mechanism[1]) })
  volcano <- function(df, fc, q, lab, ttl) {
    df <- df %>% mutate(neglogq = -log10(pmax(.data[[q]], 1e-300)),
                        dir = ifelse(.data[[fc]] >= 0, "up", "down"),
                        sig = .data[[q]] < 0.05 & abs(.data[[fc]]) > 1,
                        col = ifelse(sig, dir, "ns"))
    top <- df %>% arrange(.data[[q]]) %>% filter(sig) %>% head(30)
    ggplot(df, aes(.data[[fc]], neglogq)) +
      geom_point(aes(color=col), size=1, alpha=0.6) +
      scale_color_manual(values=c(up=COL_UP, down=COL_DOWN, ns="grey80"), name=NULL,
                         breaks=c("up","down"), labels=c("up","down")) +
      ggrepel::geom_text_repel(data=top, aes(label=.data[[lab]]), size=3, max.overlaps=30) +
      geom_vline(xintercept=c(-1,1), linetype="dashed", color="grey60") +
      geom_hline(yintercept=-log10(0.05), linetype="dashed", color="grey60") +
      labs(x="log2FC", y="-log10(q)", title=ttl) + theme_minimal(base_size=13) }
  output$volcano_deg <- renderPlot({ render_dl("volcano_deg", quote({
    req(input$st_study, input$st_contrast)
    d <- de_df %>% filter(dataset==input$st_study, contrast==input$st_contrast)
    validate(need(nrow(d)>0, "No DEG for this contrast."))
    volcano(d, "log2FoldChange", "padj", "gene", paste("DEG:", input$st_contrast)) })) })
  output$dl_volcano_deg <- dl_handler("volcano_deg", width = 9, height = 7)
  output$volcano_det <- renderPlot({ render_dl("volcano_det", quote({
    req(input$st_study)
    d <- det_df %>% filter(dataset == input$st_study)
    validate(need(nrow(d)>0, "No DET for this study."))
    d <- d %>% mutate(facet = sub("^mut_vs_ctrl_?", "", contrast),
                      facet = ifelse(facet=="", contrast, facet),
                      neglogq = -log10(pmax(qvalue, 1e-300)),
                      dir = ifelse(log2FC >= 0, "up", "down"),
                      sig = qvalue < 0.05 & abs(log2FC) > 1,
                      col = ifelse(sig, dir, "ns"))
    top <- d %>% group_by(facet) %>% filter(sig) %>% arrange(qvalue) %>% slice_head(n=15) %>% ungroup()
    ggplot(d, aes(log2FC, neglogq)) +
      geom_point(aes(color=col), size=1, alpha=0.6) +
      scale_color_manual(values=c(up=COL_UP, down=COL_DOWN, ns="grey80"), name=NULL, breaks=c("up","down")) +
      ggrepel::geom_text_repel(data=top, aes(label=transcript_name), size=2.6, max.overlaps=20) +
      geom_vline(xintercept=c(-1,1), linetype="dashed", color="grey60") +
      geom_hline(yintercept=-log10(0.05), linetype="dashed", color="grey60") +
      facet_wrap(~facet, scales="free_y") +
      labs(x="log2FC", y="-log10(q)", title=paste("DET:", input$st_study)) +
      theme_minimal(base_size=12) })) })
  output$dl_volcano_det <- dl_handler("volcano_det", width = 10, height = 7)
  output$st_paths <- renderPlot({ render_dl("st_paths", quote({
    req(input$st_study)
    d <- paths_df %>% filter(dataset == input$st_study | grepl(paste0("^",input$st_study), dataset))
    validate(need(nrow(d)>0, "No pathways for this study."))
    d <- d %>% arrange(padj) %>% head(12) %>%
      mutate(pw = stringr::str_wrap(pathway, 40),
             pw = factor(pw, levels=rev(pw)))
    ggplot(d, aes(-log10(padj), pw, fill=direction)) + geom_col() +
      scale_fill_manual(values=c(up=COL_UP, down=COL_DOWN, `NA`="grey70")) +
      labs(x="-log10(padj)", y=NULL, title="Top pathways") +
      theme_minimal(base_size=12) + theme(axis.text.y=element_text(size=9)) })) })
  output$dl_st_paths <- dl_handler("st_paths", width = 9, height = 6)
  
  # ---------------- Pathways ----------------
  path_shared <- reactive({ paths_df %>% group_by(pathway) %>%
      summarise(n_datasets=n_distinct(dataset), datasets=paste(sort(unique(dataset)),collapse=", "), .groups="drop") %>%
      filter(n_datasets >= input$path_min) %>% arrange(desc(n_datasets)) })
  output$path_plot <- renderPlot({ render_dl("path_plot", quote({
    ps <- path_shared(); validate(need(nrow(ps)>0,"No pathways.")); ps <- head(ps,30)
    ps$pw <- stringr::str_wrap(ps$pathway, 45)
    ps$pw <- factor(ps$pw, levels=ps$pw[order(ps$n_datasets)])
    ggplot(ps, aes(n_datasets,pw,fill=n_datasets)) + geom_col() +
      scale_fill_gradient(low="#a9cfdf",high="#207394") + labs(x="number of datasets",y=NULL) +
      theme_minimal(base_size=11) + theme(legend.position="none", axis.text.y=element_text(size=9)) })) })
  output$dl_path_plot <- dl_handler("path_plot", width = 9, height = 8)
  output$path_table <- renderDT(path_shared() %>% dt_csv(pageLength=10, scrollX=TRUE))
  
  # ---------------- About ----------------
    output$about_body <- renderUI({
    tagList(
      h4(sprintf("%s: a manually curated, uniformly reprocessed transcriptomic resource for SCN1A- and SCN2A-related disorders", APP_NAME)),
      tags$p(tags$b("Izabela Mamede"), tags$sup("1,2"), ", Bárbara Marinho", tags$sup("3"),
             ", Bruno Solano de Freitas Souza", tags$sup("2,4"),
             ", Marilia Z. P. Guimarães", tags$sup("5,6"), " & Erik Aranha Rossi", tags$sup("2,7")),
      tags$ol(style="font-size:0.85em;color:#555",
        tags$li("Laboratory of Bioinformatics and Computational Biology, Division of Experimental and Translational Research, Brazilian National Cancer Institute (INCA), Rio de Janeiro, RJ, 20231-050, Brazil"),
        tags$li("Pioneer Science Initiative, D’Or Institute for Research and Education (IDOR), São Paulo, SP, 01401-002, Brazil"),
        tags$li("Laboratory of Genetics Biochemistry, Department of Biochemistry and Immunology, Institute of Biological Sciences, Universidade Federal de Minas Gerais, Belo Horizonte, MG, 31270-901, Brazil"),
        tags$li("Gonçalo Moniz Institute, FIOCRUZ, Salvador, Brazil"),
        tags$li("Instituto de Ciências Biomédicas, Universidade Federal do Rio de Janeiro, Rio de Janeiro, RJ, Brazil"),
        tags$li("Instituto D’Or de Pesquisa e Ensino (IDOR), Rio de Janeiro, RJ, Brazil"),
        tags$li("Instituto D’Or de Pesquisa e Ensino (IDOR), São Paulo, SP, Brazil")),
      hr(),
      tags$p(APP_NAME, " collects functional-genomics datasets perturbing SCN1A or SCN2A, reprocessed through a single pipeline so gene- and transcript-level results are directly comparable across studies and species."),
      h5("Pipeline"),
      tags$ul(
        tags$li("Bulk RNA-seq: salmon → tximport → DESeq2 (gene-level DEG); swish/Fishpond (transcript-level DET)."),
        tags$li("Single-nucleus: quantified per dataset; UMAP + curated / cluster-variable gene expression."),
        tags$li("Embeddings: VST, dataset-effect removal (limma removeBatchEffect, ~genotype), PCA/t-SNE."),
        tags$li("Ortholog harmonization: gene symbols keyed across mouse/human so SCN2A and Scn2a query together.")),
      h5("Reference / annotation"),
      tags$ul(
        tags$li("Human: GENCODE v49."),
        tags$li("Mouse: GENCODE vM39."),
        tags$li("Differential expression: DESeq2 (gene), swish (transcript).")),
      h5("Contents"),
      tags$ul(
        tags$li(sprintf("%d curated datasets (%d with gene-level DE, %d with transcript-level DE).",
                        nrow(datasets_all),
                        sum(datasets_all$gene_DE_available %in% c(TRUE,"TRUE","true")),
                        sum(datasets_all$transcript_DE_available %in% c(TRUE,"TRUE","true")))),
        tags$li("3 single-nucleus datasets with per-cell expression."),
        tags$li("In-house dataset: Lima & Rossi 2026 (SCN2A LoF hiPSC neurons).")),
      h5("Suggested citation"),
      tags$p(em(sprintf("Mamede I, Marinho B, Souza BSF, Guimarães MZP, Rossi EA. %s: a curated, uniformly reprocessed transcriptomic resource for SCN1A- and SCN2A-related disorders. (2026).", APP_NAME))),
      h5("Source"),
      tags$p(tags$a(href=GH_URL, target="_blank", GH_URL)),
      hr(),
      tags$p(class="text-muted", style="font-size:0.85em",
        sprintf("Because constituent studies model SCN1A/SCN2A disruption through different mechanisms and systems, some cross-study comparisons are inherently confounded; %s surfaces these groupings (mechanism, readout target, design caveats) rather than obscuring them.", APP_NAME)))
  })
}

shinyApp(ui, server)
