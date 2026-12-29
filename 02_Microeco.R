```R
library(microeco)
OTU <- read.table("feature-table.txt")
head(data)


tax <- read.csv("taxonomy.tsv", header = T, row.names = 1, sep = "\t")
tax <- tax %>% select(1) %>%  separate(Taxon,into = c("d", "p", "c", "o", "f", "g", "s"),
                                       sep = ";") %>% select(1:6)

colnames( tax)
colnames(tax) <-c("Kingdom","Phylum","Class","Order","Family","Genus")
tax <- tax %>% tidy_taxonomy()

met <- read.csv("met.csv", header = T) %>% column_to_rownames(var = "id")
head(met)

seq_set <- microtable$new(otu_table = otu,
                          tax_table = tax,
                          sample_table = met)

seq_set$tax_table %>% base::subset(Kingdom == "k__Archaea"|Kingdom =="k__Bacteria")

seq_set$filter_pollution(taxa = c("mitochondria","chloroplast"))

seq_set$sample_table
seq_set$otu_table
seq_set$tidy_dataset()

seq_set$sample_sums() %>% range()

mix_set$rarefy_samples(sample.size = 50000)

seq_set$save_table(dirpath = "basic_files", sep = ",")

seq_set$cal_abund()
seq_set$save_abund(dirpath = "abundance_files", sep = ",")

seq_set$cal_alphadiv(PD = FALSE)
seq_set$save_alphadiv(dirpath = "alpha_files")

seq_set$cal_betadiv(unifrac = F)
seq_set$save_betadiv(dirpath = "beta_files")
```

