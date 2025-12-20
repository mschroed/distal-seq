suppressPackageStartupMessages(library("optparse"))
option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL,
              help="Output file from TALEN blender", metavar="character"),
  make_option(c("-m", "--macs"), type="character", default=NULL,
              help="MACS3 blacklist filtered narrowPeak file", metavar="character"),
  make_option(c("-n", "--name"), type="character", default=NULL,
              help="Sample name", metavar="character"),
  make_option(c("-f", "--folder"), type="character", default="blender",
              help="Folder for output files", metavar="character"),
  make_option(c("-o", "--output"), type="character", default="blender_clustered",
              help="Prefix for output files", metavar="character"),
  make_option(c("-d", "--mode"), type="character", default="substitution",
              help="Method for alignment scoring. Either substitution or mismatches", metavar="character"),
  make_option(c("-s", "--minscore"), type="integer", default=23,
              help="Minimum substitution score threshold. Only used in substitution mode", metavar="character"),
  make_option(c("-c", "--cutoffdiscoscore"), type="integer", default=15,
              help="Minimum disco score", metavar="character")
); 

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if(is.null(opt$input)){
  stop("No TALEN blender input file defined.")
}

if(!opt$mode %in% c("substitution","mismatches")){
  stop("Only substitution or mismatches mode are supported")
}

#load libraries
suppressWarnings(suppressPackageStartupMessages(library("vcfR")))
suppressWarnings(suppressPackageStartupMessages(library("dplyr")))
suppressWarnings(suppressPackageStartupMessages(library("GenomicRanges")))

infile = opt$input
baseoutput = sprintf("%s/%s_%s.txt", opt$folder, opt$name, opt$output)
macsoutput = sprintf("%s/%s_%s_macs.txt", opt$folder, opt$name, opt$output)
filteroutput = sprintf("%s/%s_%s_macs_filtered.txt", opt$folder, opt$name, opt$output)
processedoutput = sprintf("%s/%s_%s_macs_filtered_processed.txt", opt$folder, opt$name, opt$output)
indelsoutput = sprintf("%s/%s_%s_macs_indels.txt", opt$folder, opt$name, opt$output)

blender = tibble::as_tibble(read.table(file=infile, header=TRUE, stringsAsFactors = FALSE))

if(nrow(blender) == 0){
  stop("No blender hits found.")
}

#function to process final blender output for figure generation
process_blender_df <- function(df){
  colnames(df) = gsub("Arm","a",colnames(df))
  colnames(df) = gsub("RC","rc",colnames(df))
  
  df$left_ID = as.character(sapply(X = df$PAIR_IDs, FUN=function(x){unlist(strsplit(x,"_"))[1]}))
  df$left_Seq = ""
  df$left_Alignment = ""
  df$left_Pos = 0
  df$left_MM = 0
  df$left_Score = 0
  df$left_qc = ""
  for(i in 1:nrow(df)){
    if(df$left_ID[i] == "NA"){
      df$left_Seq[i] = "-"
      df$left_Alignment[i] = "-"
      df$left_Pos[i] = -1
      df$left_MM[i] = -1
      df$left_Score[i] = -1
      df$left_qc[i] = "NA"
    } else {
      df$left_Seq[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Seq",df$left_ID[i]))])
      df$left_Alignment[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Alignment",df$left_ID[i]))])
      df$left_Pos[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Pos",df$left_ID[i]))])
      df$left_MM[i] = unlist(df[i,which(colnames(df) == sprintf("%s_MM",df$left_ID[i]))])
      df$left_Score[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Score", df$left_ID[i]))])
      df$left_qc[i] = unlist(df[i,which(colnames(df) == sprintf("%s_qc",df$left_ID[i]))])
    }
  }
  
  df$right_ID = as.character(sapply(X = df$PAIR_IDs, FUN=function(x){unlist(strsplit(x,"_"))[2]}))
  df$right_Seq = ""
  df$right_Alignment = ""
  df$right_Pos = 0
  df$right_MM = 0
  df$right_Score = 0
  df$right_qc = ""
  for(i in 1:nrow(df)){
    if(df$right_ID[i] == "NA"){
      df$right_Seq[i] = "-"
      df$right_Alignment[i] = "-"
      df$right_Pos[i] = -1
      df$right_MM[i] = -1
      df$right_Score[i] = -1
      df$right_qc[i] = "NA"
    } else {
      df$right_Seq[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Seq",df$right_ID[i]))])
      df$right_Alignment[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Alignment",df$right_ID[i]))])
      df$right_Pos[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Pos",df$right_ID[i]))])
      df$right_MM[i] = unlist(df[i,which(colnames(df) == sprintf("%s_MM",df$right_ID[i]))])
      df$right_Score[i] = unlist(df[i,which(colnames(df) == sprintf("%s_Score",df$right_ID[i]))])
      df$right_qc[i] = unlist(df[i,which(colnames(df) == sprintf("%s_qc",df$right_ID[i]))])
    }
  }
  return(df)
}


#identify clusters
blender$cluster = NA
blender$cluster[1] = 1
if(nrow(blender) > 1){
  for(i in 2:nrow(blender)){
    pos_str = unlist(strsplit(blender$Chr.Start.End[i],split = "\\W", perl = TRUE))
    pre_pos_str = unlist(strsplit(blender$Chr.Start.End[i-1],split = "\\W", perl = TRUE))
    if(pos_str[1] != pre_pos_str[1]){
      blender$cluster[i] = blender$cluster[i-1]+1
      next
    }
    if(as.integer(pos_str[2]) <= as.integer(pre_pos_str[3])){
      blender$cluster[i] = blender$cluster[i-1]
    } else {
      blender$cluster[i] = blender$cluster[i-1]+1
    }
  }
}

blender_summary = subset(blender, FALSE)
for(i in unique(blender$cluster)){
  cl = blender[blender$cluster == i,]
  #only one hit in cluster, save and next
  if(nrow(cl) == 1){
    blender_summary = rbind(blender_summary, cl)
    next
  }
  ds.rank = order(cl$Discoscore, decreasing = TRUE)
  #check best arms mismatches
  pair_ids = as.data.frame(do.call(rbind,strsplit(cl$PAIR_IDs,"_")), stringsAsFactors=FALSE)
  colnames(pair_ids) = c("upstream","downstream")
  #get mismatches and scores of each arm pair
  mm.df = score.df = NULL
  for(j in 1:nrow(pair_ids)){
    if(pair_ids$upstream[j] == "NA"){
      myup = mysup = -1
    } else {
      myup = which(cl[j,] == pair_ids$upstream[j])+4
      mysup = which(cl[j,] == pair_ids$upstream[j])+5
    }
    if(pair_ids$downstream[j] == "NA"){
      mydown = mysdown = -1
    } else {
      mydown = which(cl[j,] == pair_ids$downstream[j])+4
      mysdown = which(cl[j,] == pair_ids$downstream[j])+5
    }
    mm.df = rbind(mm.df, c(as.numeric(cl[j,c(myup, mydown)])))
    score.df = rbind(score.df, c(as.numeric(cl[j,c(mysup, mysdown)])))
  }
  #summarize clusters with more than 1 hit
  if(any(pair_ids$upstream != "NA" & pair_ids$downstream != "NA")){
    #both arms found at least once
    min.upstream = which(mm.df[,1] == min(mm.df[,1][mm.df[,1] >= 0], na.rm=TRUE))
    min.downstream = which(mm.df[,2] == min(mm.df[,2][mm.df[,2] >= 0], na.rm=TRUE))
    min.both = intersect(min.upstream,min.downstream)
    
    if(opt$mode == "mismatches"){
      if(length(min.both) > 0){
        #at least one hit with min MM scores in both arms
        myx = min.both[order(cl$Discoscore[min.both],decreasing = TRUE)[1]]
        blender_summary = rbind(blender_summary, cl[myx,])
        next
      } else {
        #choose best hit with two arms over better alignments or higher discoscore
        myx = which(pair_ids$upstream != "NA" & pair_ids$downstream != "NA")
        myx.rank = match(myx, ds.rank)
        myx = which(myx.rank == min(myx.rank))
        blender_summary = rbind(blender_summary, cl[myx,])
        next
      }
    }
    
    max.upstream = which(score.df[,1] == max(score.df[,1][score.df[,1] >= 0], na.rm=TRUE))
    max.downstream = which(score.df[,2] == max(score.df[,2][score.df[,2] >= 0], na.rm=TRUE))
    max.both = intersect(max.upstream,max.downstream)
    if(opt$mode == "substitution"){
      if(length(max.both) > 0){
        #at least one hit with max scores in both arms
        myx = max.both[order(cl$Discoscore[max.both],decreasing = TRUE)[1]]
        blender_summary = rbind(blender_summary, cl[myx,])
        next
      } else {
        #choose best hit with two arms over better alignments or higher discoscore
        myx = which(pair_ids$upstream != "NA" & pair_ids$downstream != "NA")
        myx.rank = match(myx, ds.rank)
        myx = which(myx.rank == min(myx.rank))
        blender_summary = rbind(blender_summary, cl[myx,])
        next
      }
    }
  }
  
  if(any(pair_ids$upstream == "NA" | pair_ids$downstream == "NA")){
    #no cases with two arms, check which single arm hit is best
    if(opt$mode == "mismatches"){
      my_min = NULL
      for(j in 1:nrow(cl)){
        my_min = c(my_min, mm.df[which(mm.df[j,] > 0)[1]])
      }
      min.overall = which(my_min == min(my_min[my_min >= 0]))
      if(length(min.overall) > 0){
        #at least one hit with alignment
        myx = order(cl$Discoscore[min.overall],decreasing = TRUE)[1]
        blender_summary = rbind(blender_summary, cl[myx,])
        next
      }
    }
    if(opt$mode == "substitution"){
      my_max = NULL
      for(j in 1:nrow(cl)){
        my_max = c(my_max, score.df[which(score.df[j,] > 0)[1]])
      }
      max.overall = which(my_max == max(my_max[my_max >= 0]))
      if(length(max.overall) > 0){
        #at least one hit with alignment
        myx = order(cl$Discoscore[max.overall],decreasing = TRUE)[1]
        blender_summary = rbind(blender_summary, cl[myx,])
        next
      }
    }
  }
  #cut site found, but no arms. choose highest discoscore hit as representative
  blender_summary = rbind(blender_summary, cl[ds.rank[1],])
}

blender_summary_out = blender_summary[order(blender_summary$Discoscore, decreasing = TRUE),]
write.table(blender_summary_out, baseoutput, quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)


#annotate blender hits with macs3 peaks
if(!is.null(opt$macs)){
  #check if file exists
  if(!file.exists(opt$macs)){
    stop(sprintf("MACS3 output file does not exist, but macs option specified: %s",opt$macs))
  }
  macs = tibble::as_tibble(read.table(file=opt$macs, header=FALSE, stringsAsFactors = FALSE)) %>%
    dplyr::rename("chr" = V1) %>% dplyr::rename("start" = V2) %>% dplyr::rename("end" = V3) %>% dplyr::rename("score" = V5) %>% dplyr::rename("pos" = V11)

  gr_macs = GRanges(seqnames=macs$chr,ranges=IRanges(start=as.integer(macs$start),end=as.integer(macs$end)))
  values(gr_macs) = macs[,c("score","pos")]

  blender_summary_chr = unlist(lapply(X = strsplit(blender_summary$Chr.Start.End,"\\W"), FUN = function(x){x[1]}))
  blender_summary$macs_score = NA
  blender_summary$macs_pos = NA
  gr_blender = GRanges(seqnames=blender_summary_chr,ranges=IRanges(start=as.integer(blender_summary$Cutsite),end=as.integer(blender_summary$Cutsite)))
  for(i in 1:length(gr_blender)){
    hits = findOverlaps(gr_blender[i], gr_macs)
    if(length(hits@to)==0){
      next
    }
    if(length(hits@to)==1){
      blender_summary$macs_score[i] = gr_macs[hits@to]$score
      blender_summary$macs_pos[i] = gr_macs[hits@to]$pos
    } else {
      warning(sprintf("multiple mac hits for i=%s",i))
    }
  }

  blender_summary_out_macs = blender_summary[order(blender_summary$Discoscore, decreasing = TRUE),]
  write.table(blender_summary_out_macs, macsoutput, quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
  
  pair_ids = as.data.frame(do.call(rbind,strsplit(blender_summary_out_macs$PAIR_IDs,"_")), stringsAsFactors=FALSE)
  colnames(pair_ids) = c("upstream","downstream")
  
  mm.df = NULL
  score.df = NULL
  pos.df = NULL
  for(j in 1:nrow(pair_ids)){
    if(pair_ids$upstream[j] == "NA"){
      myup.mm = -1
      myup.score = -1
      myup.pos = -1
    } else {
      myup.score = which(blender_summary_out_macs[j,] == pair_ids$upstream[j])+5
      myup.mm = which(blender_summary_out_macs[j,] == pair_ids$upstream[j])+4
      myup.pos = which(blender_summary_out_macs[j,] == pair_ids$upstream[j])+3
    }
    if(pair_ids$downstream[j] == "NA"){
      mydown.mm = -1
      mydown.score = -1
      mydown.pos = -1
    } else {
      mydown.score = which(blender_summary_out_macs[j,] == pair_ids$downstream[j])+5
      mydown.mm = which(blender_summary_out_macs[j,] == pair_ids$downstream[j])+4
      mydown.pos = which(blender_summary_out_macs[j,] == pair_ids$downstream[j])+3
    }
    mm.df = rbind(mm.df, c(as.numeric(blender_summary_out_macs[j,c(myup.mm, mydown.mm)])))
    score.df = rbind(score.df, c(as.numeric(blender_summary_out_macs[j,c(myup.score, mydown.score)])))
    pos.df = rbind(pos.df, c(as.numeric(blender_summary_out_macs[j,c(myup.pos, mydown.pos)])))
  }
  
  myMM = mm.df[,1] < 12 & mm.df[,2] < 12 & rowSums(mm.df) < 18
  myScore = score.df[,1] >= opt$minscore & score.df[,2] >= opt$minscore #& rowSums(score.df) > 48
  # mySpacer = blender_summary_out_macs$BpsBetween>0
  if(opt$mode == "mismatches"){
    myIdentifiedArms = mm.df[,1] >= 0 & mm.df[,2] >= 0
  } else {
    myIdentifiedArms = score.df[,1] > 0 & score.df[,2] > 0
  }
  start_and_end = as.numeric(unlist(strsplit(unlist(strsplit(blender_summary_out_macs$Chr.Start.End[1], ":"))[2],"-")))
  blender_window_size = (start_and_end[2] - start_and_end[1]) / 2
  myCutInbetweenArms = pos.df[,1] < blender_window_size & blender_window_size <= pos.df[,2]
  
  if(opt$mode == "mismatches"){
    myx = myMM & myIdentifiedArms & myCutInbetweenArms #& mySpacer
  } else {
    myx = myScore & myIdentifiedArms & myCutInbetweenArms #& mySpacer)
  }
  
  blender_summary_out_macs_filtered = blender_summary_out_macs[myx,]
  blender_summary_out_macs_filtered$OverallConfidence = "Low"
  my_HC_pairs = blender_summary_out_macs_filtered$Discoscore > opt$cutoffdiscoscore
  blender_summary_out_macs_filtered$OverallConfidence[my_HC_pairs] = "High"
  write.table(blender_summary_out_macs_filtered, filteroutput, quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
  
  blender_summary_out_macs_filtered_processed = process_blender_df(blender_summary_out_macs_filtered)
  str(blender_summary_out_macs_filtered_processed)
  write.table(blender_summary_out_macs_filtered_processed, processedoutput, quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
}
