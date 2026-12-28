# Draw both file types from the same geometry and gene order.
ink <- "#182D44"
muted <- "#49657A"
paper <- "#FFFFFF"
pair_plot <- function(name, w, h, draw) {
  for (type in c("pdf","png")) {
    path <- file.path(out,paste0(name,".",type))
    if (type=="pdf") pdf(path, width=w,height=h,useDingbats=FALSE) else
      png(path,width=w,height=h,units="in",res=220,bg="white",type="cairo")
    tryCatch({
      par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",fg=ink,col=ink,ps=12)
      plot.new()
      plot.window(c(0,w*100),c(0,h*100))
      draw()
    },finally=dev.off())
  }
}
label <- function(x,y,s,size=1,bold=FALSE,color=ink,align=0)
  text(x,y,s,cex=size,font=if(bold) 2 else 1,col=color,adj=c(align,0.5))
if (identical(de$method, "pairwise")) {
  total <- format(length(ids),big.mark=",")
  significance_label <- if (identical(de$metric, "padj")) "BH-adjusted P" else "raw P"
  subtitle <- sprintf("%s    /    %s unique genes    /    %s < %g    /    absolute log2 fold change > %.3f",
                      config$plotting$dataset,total,significance_label,de$cutoff,de$lfc)
  pair_labels <- vapply(contrasts_by_name, function(g) {
    paste0(toupper(substr(g[1], 1, 1)), substring(g[1], 2), " vs ", g[2])
  }, character(1))
  venn_plot <- function(freq,n) {
  # getICoords identifies each region by the ordinal numbers of its sets.
  coords <- subset(venn::getICoords(), s==n & v==0 & l!=0)
  keys <- vapply(strsplit(as.character(coords$l),""),function(z)
    paste(as.integer(seq_len(n) %in% as.integer(z)),collapse=""), character(1))
  stopifnot(setequal(keys,names(freq)),!anyDuplicated(keys))
  x <- function(u) 10+u*.71
  y <- function(v) 50+v*.71
  count <- unname(freq[keys])
  colors <- colorRampPalette(c("#FFF6EF","#F2B49B","#CF4F39"))(101)
  for (i in seq_along(keys)) {
    path <- venn::getZones(keys[i])[[1]]
    fill <- if (count[i]==0) paper else colors[1+round(sqrt(count[i]/max(count))*100)]
    polygon(x(path$x),y(path$y),col=fill,border="#536577",lwd=.9)
  }
  label(x(coords$x),y(coords$y),ifelse(count>0,count,""),
        if(n==6) .87 else 1.22,TRUE,ink,.5)
  tags <- subset(venn::getSCoords(), s==n & v==0)
  mark <- function(cx,cy,txt,clr) {
    symbols(cx,cy,circles=rep(14,length(cx)),inches=FALSE,bg=clr,fg=NA,add=TRUE)
    label(cx,cy,txt,.86,TRUE,paper,.5)
  }
  cols <- if(n==6) rep(c("#B83D2A","#1D6292"),each=3) else rep("#234A60",3)
  mark(x(tags$x),y(tags$y),LETTERS[1:n],cols)
  label(43,846,if(n==6) "Directional overlaps" else "Overlap across contrasts",1.74,TRUE)
  label(44,807,subtitle,.95,FALSE,muted)
  segments(43,780,1112,780,col="#D0DCE2")
  ypos <- if(n==6) c(635,571,507,365,301,237) else c(558,475,392)
  sizes <- if(n==6) lengths(sets) else lengths(all_pairs)
  if(n==6) {
    label(758,697,"UPREGULATED",.85,TRUE,cols[1])
    label(758,427,"DOWNREGULATED",.85,TRUE,cols[4])
  } else label(758,632,"BOTH DIRECTIONS",.88,TRUE,cols[1])
  mark(rep(772,n),ypos,LETTERS[1:n],cols)
  label(rep(801,n),ypos,rep(pair_labels,length.out=n),.95)
  label(rep(1105,n),ypos,format(sizes,big.mark=","),1,TRUE,ink,1)
  segments(758,179,1105,179,col="#D0DCE2")
  label(758,142,"Unique genes",1.03,TRUE)
  label(1105,142,total,1.11,TRUE,ink,1)
  label(43,26,"Each region shows an exclusive count. Blank regions contain no genes. Set totals include overlaps.",.85,FALSE,muted)
  }
  pair_plot("venn6",11.5,8.95,function() venn_plot(six,6))
  pair_plot("venn3",11.5,8.95,function() venn_plot(three,3))
}

trajectory <- colorRampPalette(c("#267A50","#9ECD6A","#FFEC95","#F39634","#B02E15"))(256)
heat <- colorRampPalette(c("#126392","#77B8D6","#FFFEFB","#EB9982","#B53419"))(256)
pick <- function(x,pal) pal[1L+round(pmin(1,pmax(0,x))*255)]
gradient <- function(a,b,y,pal,ticks) {
  p <- seq(a,b,length.out=257)
  rect(p[-257],y,p[-1],y+12,col=pal,border=NA)
  label(seq(a,b,length.out=length(ticks)),y-18,ticks,.81,FALSE,muted,.5)
}
extra_height <- (n_clusters - 4L) * 201
draw_heatmap <- function() {
  label(38,1053+extra_height,config$plotting$title,1.57,TRUE)
  label(39,1015+extra_height,sprintf("Mfuzz    /    %s genes    /    group mean TPM    /    %s, n = %s",
    format(nrow(z),big.mark=","), paste(stages,collapse=", "), paste(as.integer(table(factor(de$samples$desc,levels=stages))),collapse=", ")),.93,FALSE,muted)
  segments(38,986+extra_height,961,986+extra_height,col="#D0DCE2")
  xs <- c(187,366,545)
  xr <- seq(595,958,length.out=4)
  label(c(xs,(xr[1:3]+xr[2:4])/2),rep(952+extra_height,6),rep(stages,2),.97,TRUE,ink,.5)
  for (k in seq_len(n_clusters)) {
    top <- 924+extra_height-(k-1)*201
    bot <- top-183
    mid <- (bot+top)/2
    yy <- function(q) mid+(q*68)
    ix <- ord[cluster[ord]==k]
    label(37,mid+14,paste("C",k,sep=""),1.35,TRUE)
    label(37,mid-15,sprintf("n = %d",length(ix)),.9,FALSE,muted)
    rect(xs[1],bot,xs[3],top,col="#F8FAFB",border=NA)
    segments(xs[1],yy(-1:1),xs[3],yy(-1:1),col="#DCE4EB")
    segments(xs[2],bot,xs[2],top,col="#93A6AF",lty=3)
    label(rep(xs[1]-13,3),yy(-1:1),c("-1","0","1"),.77,FALSE,muted,1)
    for (j in rev(ix)) lines(xs,yy(z[j,]),col=pick(score[j],trajectory),lwd=.65)
    lines(xs,yy(centers[k,]),lwd=2.1,col=ink)
    points(xs,yy(centers[k,]),pch=21,bg="white",cex=.78,lwd=1.4,col=ink)
    cuts <- seq(top,bot,length.out=length(ix)+1)
    for (j in 1:3) {
      fill <- pick((z[ix,j]+1.5)/3,heat)
      rect(xr[j],cuts[-1],xr[j+1],cuts[-length(cuts)],col=fill,border=NA)
    }
    segments(xr[2:3],bot,xr[2:3],top,col=paper,lwd=.85)
  }
  label(366,104,"Cluster membership",.94,TRUE,ink,.5)
  label(776,104,"Expression (row Z-score)",.94,TRUE,ink,.5)
  gradient(240,492,73,trajectory,c("0","0.25","0.5","0.75","1"))
  gradient(650,902,73,heat,c("-1.5","-0.75","0","0.75","1.5"))
  label(38,20,"Dark lines show cluster centers. Rows within each cluster are ordered by decreasing membership.",.83,FALSE,muted)
}
pair_plot("mfuzz_heatmap",10,11+extra_height/100,draw_heatmap)
