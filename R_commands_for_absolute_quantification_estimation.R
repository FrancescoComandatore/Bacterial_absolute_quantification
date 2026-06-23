
library(reshape2)

# Function to assign the number of 16S rRNA gene copies to each taxon
 
add_16s_num <- function(inp){

	# Table showing the number of 16S sequences for each genus (and other taxonomic levels)
	tab_num16s_tmp <- read.delim("SILVA_n16S_for_species.sel_cols.ranks.tab")

	colnames(tab_num16s_tmp) <- c("extended_taxon", "median_num16S", "min_num16S", "max_num16S", "rank")

	tab_num16s <- tab_num16s_tmp[!duplicated(apply(tab_num16s_tmp, 1, function(x) paste(x, collapse=""))),]

	tab_num16s$extended_taxon <- paste0("Root;", tab_num16s$extended_taxon)

	inp$taxon <- as.character(inp$taxon)

	max_level <- max(inp$taxlevel)
  
	path <- rep("", max_level + 1)
  
	lineage <- character(nrow(inp))
  
	for (i in 1:nrow(inp))
	{
	    lvl <- inp$taxlevel[i]
	    
	    if (!grepl("_unclassified", inp$taxon[i]))
	    {
	    	path[lvl + 1] <- inp$taxon[i]
	    }
    	   
	    if (lvl < max_level)
	    {
	      path[(lvl + 2):(max_level + 1)] <- NA
	    }
    
	    # build string
	    lineage[i] <- paste(na.omit(path), collapse = ";")
	}
  
	inp$extended_taxon <- lineage

	m <- merge(inp, tab_num16s, by="extended_taxon", all.x=T)

	m
}

# INPUTS

# Mothur OTU count table
otu_tmp <- read.delim("All_ctrl_with16S.trim.contigs.good.unique.good.filter.precluster.pick.pick.opti_mcc.unique_list.0.03.cons.tax.summary", check.names=F)

# Mothur reads count table
reads_tmp <- read.delim("All_ctrl_with16S.trim.contigs.good.unique.good.filter.precluster.pick.nr_v138_1.wang.tax.summary", check.names=F)

# qPCR quantifications
qpcr <- read.delim("Quantification_16S_qPCR.tab")

# Taxa frequencies from OTU and reads

otu_name <- otu_tmp[, 1:4]
otu_count <- otu_tmp[, 6:ncol(otu_tmp)]
otu_freq <- apply(otu_count, 2, function(x) x/x[1])
otu <- cbind.data.frame(otu_name, otu_freq)

reads_name <- reads_tmp[, 1:4]
reads_count <- reads_tmp[, 6:ncol(reads_tmp)]
reads_freq <- apply(reads_count, 2, function(x) x/x[1])
reads <- cbind.data.frame(reads_name, reads_freq)

# Add number of 16S per taxon
otu2 <- add_16s_num(otu)
reads2 <- add_16s_num(reads)

# remove lines without 16S num
otu3 <- droplevels(otu2[!is.na(otu2$rank),])
reads3 <- droplevels(reads2[!is.na(reads2$rank),])

####################################
### INFER QUANTIFIATION FOR OTU
####################################

# Genus only
df <- droplevels(otu3[otu3$taxlevel == 6,])
df$daughterlevels <- NULL
df$total <- NULL
df$rank <- NULL

# Long format
dfm <- melt(df, id.var = c("extended_taxon", "taxlevel", "rankID", "taxon", "median_num16S", "min_num16S", "max_num16S"))
colnames(dfm)[ncol(dfm)] <- "freq"
colnames(dfm)[ncol(dfm)-1] <- "Sample"

# compute fi*ni
dfm$fi_ni <- dfm$freq * dfm$median_num16S

# Compute sum fi*ni
Pat_table_OTU <- aggregate(dfm$fi_ni, list(dfm$Sample), sum)
colnames(Pat_table_OTU) <- c("Sample", "Sum_fi_ni_OTU")

# Add qPCR 16S quant from qpcr
Pat_table_OTU$qPCR_Quant_16S_Univ <- qpcr[match(Pat_table_OTU$Sample, qpcr$Sample), "Quant_16S_Univ"]

# Infer bacteria quantication
Pat_table_OTU$Inferred_num_bacteria_OTU <- Pat_table_OTU$qPCR_Quant_16S_Univ / Pat_table_OTU$Sum_fi_ni_OTU

####################################
### INFER QUANTIFIATION FOR Reads
####################################

# Genus only
df <- droplevels(reads3[reads3$taxlevel == 6,])
df$daughterlevels <- NULL
df$total <- NULL
df$rank <- NULL

# Long format
dfm <- melt(df, id.var = c("extended_taxon", "taxlevel", "rankID", "taxon", "median_num16S", "min_num16S", "max_num16S"))
colnames(dfm)[ncol(dfm)] <- "freq"
colnames(dfm)[ncol(dfm)-1] <- "Sample"

# compute fi*ni
dfm$fi_ni <- dfm$freq / dfm$median_num16S

# Compute sum fi*ni
Pat_table_READS <- aggregate(dfm$fi_ni, list(dfm$Sample), sum)
colnames(Pat_table_READS) <- c("Sample", "Sum_fi_ni_READS")

# Add qPCR 16S quant from qpcr
Pat_table_READS$qPCR_Quant_16S_Univ <- qpcr[match(Pat_table_READS$Sample, qpcr$Sample), "Quant_16S_Univ"]

# Infer bacteria quantication
Pat_table_READS$Inferred_num_bacteria_READS <- Pat_table_READS$qPCR_Quant_16S_Univ * Pat_table_READS$Sum_fi_ni_READS

####################################
### Merge tables
####################################

out <- merge(Pat_table_OTU, Pat_table_READS, by = "Sample")
out$qPCR_Quant_16S_Univ.x <- NULL
colnames(out)[colnames(out) == "qPCR_Quant_16S_Univ.y"] <- "qPCR_Quant_16S_Univ"
out$Final_inferred_num_bacteria <- (out$Inferred_num_bacteria_READS + out$Inferred_num_bacteria_OTU)/2

write.table(out, "Table_inferred_bacteria_number.tab", quote=F, sep="\t", row.names=F)
