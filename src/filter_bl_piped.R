suppressPackageStartupMessages(library("GenomicRanges"))
suppressPackageStartupMessages(library("optparse"))
option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL,
              help="Input file (macs3 callpeak narrowpeak)", metavar="character"),
  make_option(c("-o", "--output"), type="character", default=NULL, 
              help="Output file path for blacklist filtered peak table. If empty, output goes to stdout", metavar="character")
); 

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if(is.null(opt$input)){
  stop("No input file defined.")
}

#read blacklist
bl = read.table("data/hg38-blacklist.v2.bed", stringsAsFactors=FALSE, sep="\t", header=FALSE)
colnames(bl) = c("chr","start","end","name")
grbl = makeGRangesFromDataFrame(bl)
main.chr = sprintf("chr%s",c(1:22,"X","Y"))

#pipe narrowPeak file
res = NULL
f <- file(opt$input)
open(f)
while(length(line <- readLines(f,n=1)) > 0) {
  dat = unlist(strsplit(line,"\t"))
  df = data.frame("chr"=dat[1],"start"=dat[2],"end"=dat[3],"name"=dat[4],"a"=dat[5],"strand"=dat[6],"fc"=dat[7],"plog10"=dat[8],"minusplog10"=dat[9],"width"=dat[10])
  res = rbind(res,df)
}

#filter against blacklist
gr = makeGRangesFromDataFrame(res)
gr.out = setdiff(gr,grbl)
gr.df = as.data.frame(gr.out, stringsAsFactors=FALSE)

gr.df$id = sprintf("%s_%s_%s",gr.df$seqnames, gr.df$start, gr.df$end)
res$id = sprintf("%s_%s_%s",res$chr, res$start, res$end)
res.out = res[res$id %in% gr.df$id,]
res.out.f = res.out[res.out$chr %in% main.chr ,]

#pipe non blacklist regions to stdout
if(is.null(opt$output)){
  write.table(res.out.f, stdout(), sep="\t", col.names=FALSE, row.names=FALSE, quote=FALSE)
} else {
  write.table(res.out.f, opt$output, sep="\t", col.names=FALSE, row.names=FALSE, quote=FALSE)
}
