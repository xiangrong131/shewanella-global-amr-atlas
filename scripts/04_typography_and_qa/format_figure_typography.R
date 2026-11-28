#!/usr/bin/env Rscript
# A typography-only exception to plotting-package-first policy: existing vector
# scientific panels are retained. R edits only allowlisted text/path operators
# and draws a native Cairo/Arial text layer at verified PDF baseline coordinates.
args <- commandArgs(TRUE)
root <- if (length(args)) normalizePath(args[1]) else dirname(normalizePath(sub('^--file=', '', grep('^--file=',commandArgs(FALSE),value=TRUE)[1])))
inputs <- file.path(root,'operator_inputs'); outputs <- file.path(root,'r_outputs')
dir.create(outputs,recursive=TRUE,showWarnings=FALSE)
taxa <- c('Shewanella','Ferrimonas','Providencia','Klebsiella','Salmonella',
 'Escherichia','Enterobacter','Citrobacter','Proteus','Raoultella','Aeromonas',
 'Vibrio','Acinetobacter','Leclercia','Pseudomonas','Serratia','Shigella')
epithets <- c('algae','baltica','chilikensis','frigidimarina','indica','oncorhynchi',
 'putrefaciens','vesiculosa','xiamenensis','carassii','cutis','decolorationis',
 'mangrovisoli','oneidensis','scandinavica','seohaensis','septentrionalis',
 'vaxholmensis','basaltis','colwelliana','glacialipiscicola','marisflavi','psychromarinicola')
taxon <- paste0('\\b(?:',paste(taxa,collapse='|'),')\\b|\\bS\\. (?:',paste(epithets,collapse='|'),')\\b')
genes <- "\\b(?:qnrA[0-9]*|qnrVC[0-9]+|gshB|pcp|sprT|endA|rsmE|accADCB|intI[0-9]*|qacE|sul[12]|floR|ble|aadA[0-9]+|dfrA[0-9]+|arr-[0-9]+|cat[AB][0-9]*|cmlA[0-9]+|erm\\([0-9]+\\)|mcr-[0-9]+(?:\\.[0-9]+)?(?:/-[0-9]+\\.[0-9]+)?|tet\\([AX][^)]*\\)|(?:aph|aac|ant)\\([^)]*\\)-[A-Za-z0-9]+|(?:mph|msr|mrx)\\([AE]\\))(?![A-Za-z0-9])"
bla <- '\\bbla(?:OXA|NDM|CARB|TEM|CMY)(?:-[0-9]+)?'
upright <- '\\b(?:PER|VEB|CTX-M|QnrA|regulator|adhesin|curlin)\\b|Fis regulator|C39 peptidase|Curlin-associated|reg\\.'
styles <- function(s,italic,bold,size) {
 n <- nchar(s,type='chars'); z <- data.frame(ch=strsplit(s,'',fixed=TRUE)[[1]],italic=rep(italic,length.out=n),bold=rep(bold,length.out=n),size=rep(size,length.out=n),sub=FALSE,span=0L)
 applymatch <- function(pattern,fun) {
  m <- gregexpr(pattern,s,perl=TRUE)[[1]]; lens <- attr(m,'match.length')
  if (m[1]>=0) for (j in seq_along(m)) { a<-m[j];b<-a+lens[j]-1;z <<- fun(z,a,b,substr(s,a,b)) }
 }
 applymatch(taxon,function(z,a,b,t){z$italic[a:b]<-1;z})
 if(s %in% epithets) z$italic[]<-1
 applymatch(genes,function(z,a,b,t){z$italic[a:b]<-1;if(startsWith(t,'tet('))z$italic[(a+3):b]<-0;z})
 applymatch(upright,function(z,a,b,t){z$italic[a:b]<-0;z})
 applymatch(bla,function(z,a,b,t){z$italic[a:(a+2)]<-1;z$italic[(a+3):b]<-0;z$sub[(a+3):b]<-TRUE;z$span[(a+3):b]<-a+3;z})
 applymatch('(?<![A-Za-z0-9_])[PqEkn](?=\\s*[=<>≤≥])',function(z,a,b,t){z$italic[a:b]<-1;z})
 if(s=='n')z$italic[]<-1
 z
}
fontcode <- function(i,b) 1L+as.integer(b)+2L*as.integer(i)
drawrun <- function(x,y,label,size,italic,bold,color,rotation=0,halo=FALSE) {
 if(!nzchar(label))return()
 if(halo)for(a in seq(0,2*pi,length.out=13)[-13])graphics::text(x+0.52*cos(a),y+0.52*sin(a),label,adj=c(0,0),font=fontcode(italic,bold),cex=size/12,col='white',srt=rotation)
 graphics::text(x,y,label,adj=c(0,0),font=fontcode(italic,bold),cex=size/12,col=color,srt=rotation)
}
inventory <- read.csv(file.path(inputs,'inventory.csv'),stringsAsFactors=FALSE,check.names=FALSE)
allchanges <- list(); pathchanges <- list(); labelrecords <- list()
for(ri in seq_len(nrow(inventory))) {
 row<-inventory[ri,];key<-row$key; d<-file.path(inputs,key)
 seg<-read.csv(file.path(d,'segments.csv'),stringsAsFactors=FALSE,check.names=FALSE,na.strings=NULL)
 cc<-read.csv(file.path(d,'chars.csv'),stringsAsFactors=FALSE,check.names=FALSE,na.strings=NULL)
 groups<-read.csv(file.path(d,'bt_groups.csv'),stringsAsFactors=FALSE)
 ops<-readLines(file.path(d,'ops.txt'),encoding='latin1',warn=FALSE)
 planned<-list();changedgroups<-integer();changes<-list()
 for(g in unique(seg$group)) {
  ss<-seg[seg$group==g,]; inds<-which(cc$segment %in% ss$id);c<-cc[inds,]
  if(!nrow(c))next
  s<-paste(c$char,collapse='');z<-styles(s,c$italic,c$bold,c$size)
  if(any(z$italic!=c$italic|z$sub)) {
   changedgroups<-c(changedgroups,g);z$x<-c$x;z$y<-c$y;z$segment<-c$segment;z$color<-c$color;z$dx<-c$dx;z$dy<-c$dy
   for(sp in unique(z$span[z$sub])) {ii<-which(z$span==sp);ang<-atan2(z$dy[ii[1]],z$dx[ii[1]]);ox<-z$x[ii[1]];oy<-z$y[ii[1]];z$x[ii]<-ox+(z$x[ii]-ox)*0.72+sin(ang)*0.18*z$size[ii];z$y[ii]<-oy+(z$y[ii]-oy)*0.72-cos(ang)*0.18*z$size[ii];z$size[ii]<-z$size[ii]*0.72}
   planned[[length(planned)+1]]<-z
   changes[[length(changes)+1]]<-data.frame(key=key,kind='extractable_text',id=g,text=s,stringsAsFactors=FALSE)
  }
 }
 # Only erase painting operators for complete outlined TextPaths. Scientific
 # polygons, ribbons, trees, symbols, and image operators are never touched.
 pathops<-integer();pathplans<-list()
 pf<-file.path(d,'path_labels.csv')
 if(file.exists(pf)) {
  ll<-read.csv(pf,stringsAsFactors=FALSE,check.names=FALSE)
  pp<-read.csv(file.path(d,'paths.csv'),stringsAsFactors=FALSE,check.names=FALSE)
  for(j in seq_len(nrow(ll))) {
   l<-ll[j,];s<-l$text
   # This is a gene-arrow annotation, established by the source artist context.
   if(key=='F4' && s=='NDM-1')s<-'blaNDM-1'
   z<-styles(s,l$italic,l$bold,l$size)
   if(s==l$text && !any(z$italic!=l$italic|z$sub))next
   ix<-which(pp$x0>=l$x0-1.2 & pp$x1<=l$x1+1.2 & pp$y0>=l$y0-1.2 & pp$y1<=l$y1+1.2 & (pp$curves>0 | pp$moves>3))
   if(!length(ix))stop('No safe glyph painting operators: ',key,' ',l$id,' ',l$text)
   if(length(ix)>5)stop('Ambiguous glyph operator selection: ',key,' ',l$id)
   pathops<-c(pathops,pp$op[ix]);pathplans[[length(pathplans)+1]]<-list(label=l,text=s,styles=z)
   pathchanges[[length(pathchanges)+1]]<-cbind(data.frame(key=key,label_id=l$id,old_text=l$text,new_text=s),pp[ix,])
   changes[[length(changes)+1]]<-data.frame(key=key,kind='outlined_text',id=l$id,text=paste0(l$text,if(s!=l$text)paste0(' -> ',s)else''))
  }
 }
 if(!length(changes))next
 od<-file.path(outputs,key);dir.create(od,showWarnings=FALSE)
 rmidx<-unlist(lapply(changedgroups,function(g){b<-groups[groups$id==g,];seq(b$start,b$end)}))
 opout<-ops
 if(length(pathops))opout[unique(pathops)+1]<-'n'
 if(length(rmidx))opout<-opout[-(rmidx+1)]
 writeLines(opout,file.path(od,'ops.txt'),useBytes=TRUE)
 # Ceiling canvas preserves an identity pt coordinate transform despite Cairo's
 # integer MediaBox. The original fractional scientific page crop is retained.
 w<-ceiling(row$width);h<-ceiling(row$height)
 grDevices::cairo_pdf(file.path(od,'labels.pdf'),width=w/72,height=h/72,family='Arial',bg='transparent',onefile=TRUE)
 graphics::par(mar=c(0,0,0,0),xaxs='i',yaxs='i',xpd=NA)
 graphics::plot.new();graphics::plot.window(xlim=c(0,w),ylim=c(0,h))
 for(z in planned) {
  runid<-cumsum(c(TRUE, z$italic[-1]!=head(z$italic,-1) | z$bold[-1]!=head(z$bold,-1) | abs(z$size[-1]-head(z$size,-1))>1e-6 | z$segment[-1]!=head(z$segment,-1) | z$color[-1]!=head(z$color,-1)))
  for(rr in unique(runid)){ii<-which(runid==rr);a<-ii[1];drawrun(z$x[a],z$y[a],paste(z$ch[ii],collapse=''),z$size[a],z$italic[a],z$bold[a],z$color[a],atan2(z$dy[a],z$dx[a])*180/pi)}
 }
 for(plan in pathplans) {
  l<-plan$label;z<-plan$styles
  # Native R font metrics determine compact styled advances. Keep old label
  # centred at the original source artist's verified baseline and text bounds.
  z$size[z$sub]<-z$size[z$sub]*0.72
  runid<-cumsum(c(TRUE,z$italic[-1]!=head(z$italic,-1)|z$bold[-1]!=head(z$bold,-1)|z$sub[-1]!=head(z$sub,-1)))
  runs<-lapply(unique(runid),function(rr){ii<-which(runid==rr);a<-ii[1];t<-paste(z$ch[ii],collapse='');width<-graphics::strwidth(t,units='user',cex=z$size[a]/12,font=fontcode(z$italic[a],z$bold[a]));list(text=t,size=z$size[a],italic=z$italic[a],bold=z$bold[a],sub=z$sub[a],width=width)})
  width<-sum(vapply(runs,function(x)x$width,0));x<-(l$x0+l$x1-width)/2;y<-l$y
  # Expanded focal gene notation needs its own label tier beside tightly packed
  # ble/catB3 labels. Shift text only; the focal gene is the black highlighted
  # arrow directly below. Scientific tracks and arrows remain unchanged.
  if(key=='F4' && l$text=='NDM-1') y<-y+7
  # A shallow halo follows the original white path effect, drawn before ink.
  for(layer in c('halo','ink')) {pos<-x;for(run in runs){yy<-y-if(run$sub)0.18*l$size else 0
   if(layer=='halo')for(a in seq(0,2*pi,length.out=13)[-13])drawrun(pos+0.52*cos(a),yy+0.52*sin(a),run$text,run$size,run$italic,run$bold,'white',l$rotation)
   else drawrun(pos,yy,run$text,run$size,run$italic,run$bold,l$color,l$rotation)
   pos<-pos+run$width
  }}
 }
 grDevices::dev.off()
 write.csv(do.call(rbind,changes),file.path(od,'changes.csv'),row.names=FALSE)
 write.csv(data.frame(operator=sort(unique(rmidx)),kind=rep('text_BT_group',length(unique(rmidx)))),file.path(od,'removed_text_operators.csv'),row.names=FALSE)
 write.csv(data.frame(operator=sort(unique(pathops)),kind=rep('outlined_label_paint',length(unique(pathops)))),file.path(od,'removed_path_operators.csv'),row.names=FALSE)
 allchanges[[length(allchanges)+1]]<-do.call(rbind,changes)
 cat(key,':',length(changedgroups),'text groups;',length(pathplans),'outlined labels;',length(unique(pathops)),'painting operators.\n')
}
write.csv(do.call(rbind,allchanges),file.path(outputs,'all_changes.csv'),row.names=FALSE)
write.csv(do.call(rbind,pathchanges),file.path(outputs,'outlined_operator_allowlist.csv'),row.names=FALSE)
cat('R-only typography complete. Original vector data, images, and page geometry were retained.\n')
