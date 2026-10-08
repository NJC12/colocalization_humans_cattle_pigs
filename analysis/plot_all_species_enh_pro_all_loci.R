#!/usr/bin/env Rscript
# Exact base-count-weighted density; all inputs are local, no sampling.
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
results_dir <- normalizePath(args[1], mustWork = TRUE)
output_dir <- file.path(results_dir, "density_plots")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
species_colors <- c(Human="firebrick1", Cattle="purple", Pig="royalblue1")
species_order <- names(species_colors)
element_order <- c("Promoter", "Enhancer")
freq <- read.delim(gzfile(file.path(results_dir,"score_frequencies.tsv.gz")))
pooled <- read.delim(gzfile(file.path(results_dir,"bandwidth_score_frequencies.tsv.gz")))
summary <- read.delim(file.path(results_dir,"main_summary.tsv"))
stopifnot(!anyDuplicated(freq[c("species","element","phylop")]),
          all(is.finite(freq$phylop)), all(freq$bases>0), nrow(summary)==6L)

weighted_quantile <- function(x,w,q) {
  order <- order(x); x <- x[order]; w <- w[order]; cumulative <- cumsum(w)
  at <- (sum(w)-1)*q; lo <- floor(at); hi <- ceiling(at)
  low <- x[which(cumulative>=lo+1)[1]]; high <- x[which(cumulative>=hi+1)[1]]
  low+(high-low)*(at-lo)
}
weighted_nrd0 <- function(x,w) {
  n <- sum(w); mean <- sum(x*w)/n
  sd <- sqrt(sum(w*(x-mean)^2)/(n-1))
  iqr <- diff(vapply(c(.25,.75),function(q) weighted_quantile(x,w,q),numeric(1)))
  .9*min(sd,iqr/1.34)*n^(-.2)
}
# Independent small expanded-data equivalence check for frequency compression.
toy_x <- c(-1,0,2.27,4.5); toy_w <- c(3,5,4,1); expanded <- rep(toy_x,toy_w)
toy_bw <- weighted_nrd0(toy_x,toy_w)
stopifnot(abs(toy_bw-bw.nrd0(expanded))<1e-14)
weighted_toy <- density(toy_x,weights=toy_w/sum(toy_w),bw=toy_bw,n=2048,from=-5,to=9)
expanded_toy <- density(expanded,bw=toy_bw,n=2048,from=-5,to=9)
stopifnot(max(abs(weighted_toy$y-expanded_toy$y))<1e-12)
bandwidths <- vapply(species_order,function(sp) {
  p <- pooled[pooled$species==sp,]
  weighted_nrd0(p$phylop,p$bases)
},numeric(1))
stopifnot(all(is.finite(bandwidths)),all(bandwidths>0))
score_range <- range(freq$phylop)+c(-1,1)*3*max(bandwidths)
curves <- list(); polygons <- list(); audit <- list()
for(sp in species_order) for(element in element_order) {
  f <- freq[freq$species==sp & freq$element==element,]
  expected <- summary[summary$species==sp & summary$element==element,]
  n <- sum(f$bases)
  stopifnot(n==expected$scored_bases,
    abs(weighted_quantile(f$phylop,f$bases,.5)-expected$median_phylop)<1e-10,
    abs(sum(f$phylop*f$bases)/n-expected$mean_phylop)<1e-10,
    abs(sum(f$bases[f$phylop>=2.27])/n-expected$proportion_ge_2_27)<1e-10)
  # Manual bandwidth uses the true number of native bases, not the number of
  # distinct score values. Integer frequencies are an exact compression.
  kde <- density(f$phylop,weights=f$bases/n,bw=bandwidths[sp],kernel="gaussian",
                 n=16384,from=score_range[1],to=score_range[2])
  integral <- sum(diff(kde$x)*(head(kde$y,-1)+tail(kde$y,-1))/2)
  stopifnot(abs(integral-1)<.005,all(kde$y>=0))
  side <- if(element=="Promoter") -1 else 1
  key <- paste(sp,element)
  curves[[key]] <- data.frame(species=sp,element=element,score=kde$x,density=kde$y,x=side*kde$y)
  polygons[[key]] <- data.frame(species=sp,element=element,
    score=c(score_range[1],kde$x,score_range[2]),x=c(0,side*kde$y,0))
  audit[[key]] <- data.frame(species=sp,element=element,n=n,bandwidth=bandwidths[sp],density_integral=integral)
}
curves <- do.call(rbind,curves); polygons <- do.call(rbind,polygons); counts <- do.call(rbind,audit)
polygons$species <- factor(polygons$species,levels=species_order)
polygons$element <- factor(polygons$element,levels=element_order)
counts$species <- factor(counts$species,levels=species_order)
counts$element <- factor(counts$element,levels=element_order)
peak <- max(curves$density)
counts$x <- ifelse(counts$element=="Promoter",-.56,.56)*peak
counts$label <- paste0("n = ",format(counts$n,big.mark=",",trim=TRUE,scientific=FALSE))
common <- ggplot(polygons,aes(x=x,y=score,group=interaction(species,element),fill=species,linetype=element))+
  geom_polygon(color="black",linewidth=.4)+geom_vline(xintercept=0,color="black",linewidth=.35)+
  facet_grid(cols=vars(species))+scale_fill_manual(values=species_colors,guide="none")+
  scale_linetype_manual(values=c(Promoter="solid",Enhancer="dashed"),guide="none")+
  scale_x_continuous(breaks=c(-.56,.56)*peak,labels=element_order,
    limits=c(-1.08,1.08)*peak,expand=expansion(mult=0))+
  scale_y_continuous(expand=expansion(mult=0))+labs(x=NULL,y="Mammalian phyloP")+
  theme_classic(base_size=11,base_family="sans")+
  theme(strip.background=element_blank(),strip.text=element_text(face="bold"),
    panel.spacing=grid::unit(1.2,"lines"),axis.text=element_text(color="black"),
    axis.ticks.x=element_blank(),plot.margin=margin(8,10,8,8))
focused <- common+geom_text(data=counts,aes(x=x,y=3.55,label=label),inherit.aes=FALSE,size=2.7)+
  coord_cartesian(ylim=c(-4,4))
span <- diff(score_range)
full <- common+geom_text(data=counts,aes(x=x,y=score_range[2]+.07*span,label=label),inherit.aes=FALSE,size=2.7)+
  coord_cartesian(ylim=score_range+c(-.02,.14)*span)+
  theme(plot.margin=margin(8,10,8,20))
for(suffix in c("","_full_range")) {
  plot <- if(suffix=="") focused else full
  for(ext in c("png","pdf")) {
    filename <- file.path(output_dir,paste0("phylop_split_density",suffix,".",ext))
    if(ext=="png") ggsave(filename,plot,width=8,height=4.2,units="in",dpi=300,bg="white") else
      ggsave(filename,plot,width=8,height=4.2,units="in",device=grDevices::cairo_pdf,bg="white")
  }
}
write.table(curves,file.path(output_dir,"phylop_split_density_density.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(counts,file.path(output_dir,"phylop_split_density_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write_json(list(R=R.version.string,ggplot2=as.character(packageVersion("ggplot2")),
  colors=as.list(species_colors),bandwidth=as.list(bandwidths),density_grid_points=16384,
  bandwidth_method="bw.nrd0 equivalent on all scored unique native union bases; shared within species",
  weighting="Exact integer score frequencies; every native base has unit weight",
  focused_view_limits=c(-4,4),full_density_range=score_range),
  file.path(output_dir,"plot_manifest.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(output_dir,"R_session_info.txt"))
writeLines(c("All native autosomal bases within the existing promoter/enhancer intervals; no eQTL filter or 500-bp flank.",
  "Vertical split densities share x=0: promoters left (solid outline), enhancers right (dashed outline).",
  "Human firebrick1, cattle purple, pig royalblue1 match the project's eQTL colors.",
  "Exact integer score frequencies compress observations without sampling or rounding.",
  "Gaussian densities use a shared bandwidth within species, derived from scored unique native union bases.",
  "Every group integrates to one and all six groups share a density-width scale.",
  "Central view -4 to 4; full-range companion includes all observed scores and Gaussian tails.",
  "Counts are scored native bases. Bases in both classes enter both groups.",
  "Livestock scores describe uniquely aligned hg38 homologs; unmapped and scoreless bases are excluded, not zero-filled."),
  file.path(output_dir,"figure_legend.txt"))
cat("Six exact weighted densities and summaries validated.\n")
