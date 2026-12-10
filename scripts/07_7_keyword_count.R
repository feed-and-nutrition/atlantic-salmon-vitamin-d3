# How many genes a text search of gene descriptions returns. The genes of the manuscript were found by searching
# NCBI Gene by hand, so the exact hits of that search were not recorded. This script repeats the search on the
# RS_2025_05 feature table with the keywords of Table S1, as an illustration of how many unrelated genes such a
# search returns. Matching is case-insensitive and ignores commas ("cytochrome P450, family 24, ..." matches
# "cytochrome P450 family 24"). All gene classes are searched, including pseudogenes.
# Not part of run_all.R: it needs the RS_2025_05 feature table downloaded by 07_1 to annotation/.
# Input:  vd3_genes/vd3_gene_list.tsv (keywords, the rows of the seven human genes are Table S1),
#         vd3_genes/salmon_vd3_orthologs_v1.tsv, annotation/RS_2025_05/*_feature_table.txt.gz
# Output: vd3_genes/annotation_check/{keyword_search,keyword_hits}.tsv

source(if (file.exists("00_config.R")) "00_config.R" else "scripts/00_config.R")

ann_file <- file.path(proj_dir, "annotation", "RS_2025_05", "GCF_905237065.1_Ssal_v3.1_feature_table.txt.gz")
if (!file.exists(ann_file)) stop("Run 07_1_annotation_check.R first to download ", basename(ann_file))
out_dir <- file.path(vd3_dir, "annotation_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

human_genes <- c("DHCR7", "GC", "CYP2R1", "CYP27A1", "CYP27B1", "CYP24A1", "VDR")
keywords <- read_tsv(file.path(vd3_dir, "vd3_gene_list.tsv"), col_types = cols(.default = "c")) %>%
  mutate(Gene = str_trim(Gene), Keyword = str_trim(Keyword)) %>%
  filter(Gene %in% human_genes, !is.na(Keyword)) %>%
  distinct(keyword = Keyword, .keep_all = TRUE) %>%
  select(human_gene = Gene, keyword)

# The 14 orthologs: the 16 genes without the two albumins (found by BLAST, not by name) and the excluded genes
orthologs <- read_tsv(file.path(vd3_dir, "salmon_vd3_orthologs_v1.tsv"), col_types = cols(.default = "c")) %>%
  filter(!name %in% c(names(excluded_genes), "alb1", "alb2")) %>%
  select(gene_id, name)
stopifnot(nrow(orthologs) == 14)

cols <- str_split(str_remove(readLines(ann_file, n = 1), "^# "), "\t")[[1]]
genes <- read_tsv(ann_file, skip = 1, col_names = cols, col_types = cols(.default = "c"),
                  col_select = c(feature, class, name, symbol, GeneID)) %>%
  filter(feature == "gene") %>%
  distinct(gene_id = GeneID, class, symbol, description = name)

norm <- function(x) str_to_lower(str_remove_all(x, ","))
hits <- keywords %>%
  mutate(match = map(keyword, \(k) genes %>% filter(str_detect(norm(description), fixed(norm(k)))))) %>%
  unnest(match) %>%
  left_join(orthologs, by = "gene_id") %>%
  mutate(ortholog = !is.na(name))

per_keyword <- keywords %>%
  left_join(hits %>% group_by(keyword) %>%
              summarise(genes = n(), orthologs = sum(ortholog),
                        ortholog_names = paste(sort(name[ortholog]), collapse = ","), .groups = "drop"),
            by = "keyword") %>%
  mutate(across(c(genes, orthologs), \(x) coalesce(x, 0L)))
all_hits <- hits %>% distinct(gene_id, .keep_all = TRUE)
missed <- paste(setdiff(orthologs$name, all_hits$name), collapse = ",")
total <- tibble(human_gene = "All", keyword = "Any keyword", genes = nrow(all_hits),
                orthologs = sum(all_hits$ortholog), ortholog_names = paste0("not matched: ", missed))

write_tsv(bind_rows(per_keyword, total), file.path(out_dir, "keyword_search.tsv"), na = "")
write_tsv(hits %>% select(keyword, gene_id, class, symbol, description, ortholog = name),
          file.path(out_dir, "keyword_hits.tsv"), na = "")
message(sprintf("%d genes matched a keyword, %d of them among the 14 orthologs", total$genes, total$orthologs))
