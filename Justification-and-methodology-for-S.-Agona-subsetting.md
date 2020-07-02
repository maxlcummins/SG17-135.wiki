Downloading metadata and barcodes/accessions of Enterobase
Metadata sheet for all strains identified where SISTR serovar was determined == "Agona" (Enterobase).

~/Dropbox/Doctorate/Manuscripts/Salmonella_AMR/Submission_2-mSphere/New_analysis/S.agona-3-6-20.txt

Note: there is also a file at the path below that lists strains not included in this database as the release date for these strains was greater than the access date (Jun 3 2020)

~/Dropbox/Doctorate/Manuscripts/Salmonella_AMR/Submission_2-mSphere/New_analysis/S.agona-3-6-20.txt_problems
A custom script ("~/Dropbox/Doctorate/Manuscripts/Salmonella_AMR/Submission_2-mSphere/New_analysis/scripts/Subset_Enterobase_Metadata.R") was used to filter out strains which did not have data on their Source Niche, Source details or Collection year.

The sheet when first downloaded contained 4146 strains. After subsetting, the sheet contained 3168.

```

library(readr)
library(dplyr)
library(magrittr)

setwd("~/Dropbox/Doctorate/Manuscripts/Salmonella_AMR/Submission_2-mSphere/")

#Metadata sheet for all strains identified where SISTR serovar was determined == "Agona" (Enterobase).
#Note there is also a file at the path below that lists strains not included in
#this database as the release date for these strains was greater than the access
#date (Jun 3 2020)
#"~/Dropbox/Doctorate/Manuscripts/Salmonella_AMR/Submission_2-mSphere/New_analysis/S.agona-3-6-20.txt_problems"
meta <-
  read_delim(
    "New_analysis/S.agona-3-6-20.txt",
    "\t",
    escape_double = FALSE,
    trim_ws = TRUE
  )

#cgMLST sheet downloaded on the same access date
cgMLST <-
  read_delim("New_analysis/cgMLST.txt",
             "\t",
             escape_double = FALSE,
             trim_ws = TRUE)

#remove duplicate columns from cgMLST sheet
cgMLST <- cgMLST[1:nrow(cgMLST), c(1, 34:ncol(cgMLST))]

#join the two sheets
meta <- left_join(meta, cgMLST)

#save original colnames so we can reassign them later.
#this can prevent headaches later - best to change colnames in script to let us
#do what we need to do and then change them back at the end
original_colnames <- colnames(meta)

#Remove underscores from column names
colnames(meta) <- gsub(" ",
                       "_",
                       colnames(meta))

#change column name with illegal characters
colnames(meta) <-
  gsub("Contig_Number.*",
       "contig_num_greater_than_200_bp",
       colnames(meta))

#Remove strains with dodgy assembly stats (check min and max of length,
#coverage, and contig number and know the right range for your species!)
meta <- meta %>% filter(
  Length >= 4500000,
  Length <= 6500000,
  Coverage >= 20,
  contig_num_greater_than_200_bp <= 600
)

colnames(meta) <- original_colnames

#unhash the following line if a directory called delims doesn't exist
if (!dir.exists("delims")) {
  dir.create("delims")
}

#reassign old colnames
colnames(meta) <- original_colnames

#EnterobaseGenomeAssemblyDownload.py was raising an error:
#"  File "EnterobaseGenomeAssemblyDownload.py", line 109, in barcode_search
# raise ValueError('Assembly barcode could not be found in header')
# ValueError: Assembly barcode could not be found in header"
#
#Therefore I have edited the column name to fix this
colnames(meta) <-
  gsub("Assembly Barcode", "Assembly barcode", colnames(meta))

colnames(meta)[3] <-
  "Data Source(Accession No.;Sequencing Platform;Sequencing Library;Insert Size;Experiment;Status)"

#Make a dataframe of just the barcodes
barcodes <-
  meta %>% select(starts_with("Assembly barcode"), starts_with("Data Source"))

#Write our metadata sheet to file.
if (!file.exists("delims/metadata_subset.txt")) {
  write_delim(x = meta,
              path = "delims/metadata_subset.txt",
              delim = "\t")
}

#Write our accession list to file.
if (!file.exists("delims/assembly_barcodes.txt")) {
  write_delim(x = barcodes,
              path = "delims/assembly_barcodes.txt",
              delim = "\t")
}

#read in abricate sheet from previous submission (for sample names)
abricate_HC5_4181 <-
  read_delim(
    "~/Dropbox/Doctorate/Manuscripts/Salmonella_AMR/SG17-135/abricate_HC5-4181.txt",
    "\t",
    escape_double = FALSE,
    trim_ws = TRUE
  )

#clean the fasta names
abricate_HC5_4181$`#FILE` <-
  gsub("\\..*", "", abricate_HC5_4181$`#FILE`)

#Change the assembly barcode from the short read to long read data for SG17-135
abricate_HC5_4181$`#FILE` <-
  gsub("SAL_PB9279AA_AS", "SAL_HC4750AA_AS", abricate_HC5_4181$`#FILE`)

#Remove duplicate header from abricate file
abricate_HC5_4181 <- abricate_HC5_4181 %>% filter(`#FILE` != "#FILE")

#Change the assembly barcode from the short read to long read data for SG17-135
HC5_4181s <- data.frame(gsub("SAL_PB9279AA_AS", "SAL_HC4750AA_AS",unique(abricate_HC5_4181$`#FILE`)))

#change the complex column name to something more informative and simple
colnames(HC5_4181s) <- c("Assembly barcode")

#make a list of the "other" (non-4181 strains)
non_HC5_4181 <-
  meta %>%
  filter(HC5 != "4181") %>%
  filter(`Release Date` < "2019-08-29") %>%
  filter(is.na(`Source Details`) == FALSE & is.na(`Source Niche`) == FALSE) %>%
  filter(is.na(`Collection Year`) == FALSE)

#preliminary analysis to check the distribution of strains between HC50s
#unhash below to run
#non_HC5_4181 %>% group_by(HC50) %>% summarise(counts_ = n()) %>% arrange(desc(counts_))

#reduce the meta sheet down to strains that are not HC50-28 and HC50-29
non_28_non_29 <- non_HC5_4181 %>% filter(HC50 != 28 & HC50 != 29) %>% select(`Assembly barcode`)

#create separate lists of HC50-28 and HC50-29 assembly barcodes
#HC5_4181 is 29 - we will take 43 HC50-28s and 40 HC50-29s
HC50_28 <- non_HC5_4181 %>% filter(HC50 == 28) %>% select(`Assembly barcode`)

HC50_29 <- non_HC5_4181 %>% filter(HC50 == 29) %>% select(`Assembly barcode`)

#set the seed for reproducibility
set.seed(seed = 112)

#select 43 random HC5-28 and 40 random HC5-29 strains
HC50_28_barcodes <- base::sample(HC50_28$`Assembly barcode`, size = 43)
HC50_29_barcodes <- base::sample(HC50_29$`Assembly barcode`, size = 40)

#make a single column dataframe containing the assembly barcodes for our non-HC50-28/29 strains, as well as our HC50-28 and HC50-29 strains
extras <- data.frame(c(non_28_non_29$`Assembly barcode`, HC50_28_barcodes, HC50_29_barcodes))

colnames(extras) <- "Assembly barcode"

extras_meta <- non_HC5_4181 %>% filter(`Assembly barcode` %in% extras$`Assembly barcode`)

table(extras_meta$HC50) %>% View()
  
if (!file.exists("delims/non-HC5-4181_assembly_labels.tsv")) {
  write_delim(x = extras,
              path =  "delims/non-HC5-4181_assembly_labels.tsv",
              delim = "\t")
}

if (!file.exists("delims/non-HC5-4181_assembly_labels.tsv.bk")) {
  write_delim(x = extras,
              path =  "delims/non-HC5-4181_assembly_labels.tsv.bk",
              delim = "\t")
}

if (!file.exists("delims/HC5-4181_assembly_labels.tsv")) {
  write_delim(x = HC5_4181s,
              path = "delims/HC5-4181_assembly_labels.tsv",
              delim = "\t")
}

  if (!file.exists("delims/HC5-4181_assembly_labels.tsv.bk")) {
    write_delim(x =HC5_4181s,
                path = "delims/HC5-4181_assembly_labels.tsv.bk",
                delim = "\t")
}
```