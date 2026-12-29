# DOE20224083. Run from the workspace root: Rscript <path>/run_soupx_sensitivity.R all
# Optional stages: prepare, diagnostic, original, correct, corrected, report, figure.
# R 4.5.2. Dependencies and exact versions are in sessionInfo.txt.
if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
.libPaths(c("tmp/soupwork/lib","hippocampus_stress/01_data_prep/r-library",.libPaths()))
library(Matrix)
library(data.table)
setDTthreads(4)
options(warn=1)
seed=20224083L
set.seed(seed)
stage=commandArgs(TRUE)[1]
if(is.na(stage))stage="all"
stopifnot(stage %in% c("all","prepare","diagnostic","original","correct","corrected","report","figure"))
run=function(x) stage %in% c("all",x)
out=dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
root=Sys.getenv("DOE_ROOT",Sys.glob("*/*DOE20224083_Report*/DOE20224083_Report_2022_12_02")[1])
stopifnot(dir.exists(root))
fileout=function(...) file.path(out,...)
work="tmp/soupwork/cache"
dir.create(work,recursive=TRUE,showWarnings=FALSE)
dir.create(fileout("matrices"),showWarnings=FALSE)
cache=function(s,k) file.path(work,paste0(k,"_",s,".rds"))
tab=function(d,f) write.table(d,fileout(f),sep="\t",quote=FALSE,row.names=FALSE)
csv=function(d,f) write.csv(d,fileout(f),row.names=FALSE,na="")
readtab=function(f) read.delim(f,check.names=FALSE,quote="")
S=c("M1","M2","M3","C1","C2","C3")
N=c(5746,12117,9454,2220,10831,9759)
mice=data.frame(sample=S,condition=factor(rep(c("CUMS","Control"),each=3),c("Control","CUMS")),batch=factor(ifelse(S %in% c("M1","C1"),1,2)))
D=model.matrix(~batch+condition,mice)
cl=read.csv(file.path(root,"3.Clustering/clustering_results.csv"))
u=read.csv(file.path(root,"3.Clustering/umap_Dimension_Reduction_coordination.csv"))
stopifnot(nrow(cl)==50127,nrow(u)==50127,!anyDuplicated(cl$Barcode),!anyDuplicated(u$Barcode),
 setequal(cl$Barcode,u$Barcode),all(cl$group==substr(cl$sampleid,1,1)),setequal(cl$clusters,1:30),
 all(table(factor(cl$sampleid,S))==N),all(sub(".*-","",cl$Barcode)==match(cl$sampleid,S)))
core=function(b) {stopifnot(all(grepl("^[ACGT]{16}-[0-9]+$",b)));substr(b,1,16)}
cl$key=paste0(core(cl$Barcode),"-1")
cl=cbind(cl,u[match(cl$Barcode,u$Barcode),2:3])
stopifnot(all(is.finite(as.matrix(cl[,c("UMAP_1","UMAP_2")]))))
sets=list(astrocytes=2,mature_oligodendrocytes=5,excitatory_neurons=c(3,7,9,10,13,19),
 neurons_subtype_unresolved=c(1,6),oligodendrocyte_precursors=11,microglia=12,
 inhibitory_neuron_enriched=8,endothelial_enriched=15,other_retained=c(4,14,16,17,18,20:30))
stopifnot(identical(sort(as.integer(unlist(sets))),1:30))
pop=names(sets)
cl$pop=pop[rep(seq_along(sets),lengths(sets))[match(cl$clusters,unlist(sets))]]
g=readtab(fileout("Table_S4d_verified.tsv"))
ids=g$ensembl_id
mod=ids[g$shared_15]
symbols=setNames(g$gene_symbol,ids)
stopifnot(length(ids)==155,length(mod)==15,!anyDuplicated(ids))
folder=function(s,kind) file.path(root,"1.CellRanger",s,paste0(kind,"_feature_bc_matrix"))
features=function(f) read.delim(gzfile(file.path(f,"features.tsv.gz")),header=FALSE,quote="",col.names=c("id","symbol","type"))
ft=features(folder("C1","filtered"))
stopifnot(!anyDuplicated(ft$id),all(ft$symbol[match(ids,ft$id)]==g$gene_symbol))
genes=function(x) {a=ft$id[match(x,ft$symbol)];stopifnot(!anyNA(a));a}
markers=list(neuronal=genes(c("Slc17a7","Snap25","Camk2a")),glial=genes(c("Mbp","Plp1","Aqp4")))
load10=function(s,kind,d){
  f=folder(s,kind)
  a=features(f)
  stopifnot(identical(ft$id,a$id),identical(ft$symbol,a$symbol),all(a$type=="Gene Expression"))
  b=readLines(gzfile(file.path(f,"barcodes.tsv.gz")))
  stopifnot(all(endsWith(b,"-1")),!anyDuplicated(b),!anyDuplicated(d$key))
  ix=match(d$key,b)
  stopifnot(!anyNA(ix),identical(core(b[ix]),core(d$Barcode)))
  path=file.path(f,"matrix.mtx.gz")
  dim3=scan(gzfile(path),what=integer(),skip=2,nmax=3,quiet=TRUE)
  stopifnot(dim3[1]==nrow(ft),dim3[2]==length(b))
  z=fread(file=path,skip=3,header=FALSE,showProgress=FALSE)
  stopifnot(nrow(z)==dim3[3],!is.unsorted(z[[2]]),min(z[[3]])>0)
  x=new("dgCMatrix",i=z[[1]]-1L,p=c(0L,cumsum(tabulate(z[[2]],dim3[2]))),x=as.numeric(z[[3]]),
    Dim=dim3[1:2],Dimnames=list(ft$id,b))
  validObject(x)
  if(kind=="filtered") x[,ix,drop=FALSE] else x
}
leak=function(x,d){
  ix=list(neuronal=which(d$pop %in% pop[c(1,2,5,6)]),glial=which(d$pop %in% pop[c(3,4,7)]))
  rbindlist(lapply(names(ix),function(k){
    j=ix[[k]]
    v=rowSums(x[markers[[k]],j,drop=FALSE])
    den=sum(colSums(x)[j])
    data.frame(marker_group=k,recipient=if(k=="neuronal")"glia" else "neurons",
     gene=c(ft$symbol[match(names(v),ft$id)],"combined"),nuclei=length(j),marker_UMI=c(v,sum(v)),total_UMI=den,fraction=c(v,sum(v))/den)
  }))
}
aggregatePB=function(x,d,s,method){
  stopifnot(identical(colnames(x),d$key))
  A=cbind(outer(d$pop,pop,"=="),d$clusters==1)
  colnames(A)=c(pop,"cluster1")
  pb=as.matrix(x %*% Matrix(A*1,sparse=TRUE))
  stopifnot(sum(pb[,1:9])==sum(x))
  saveRDS(list(pb=pb,n=colSums(A),leak=data.frame(sample=s,method,leak(x,d))),cache(s,method))
}
prepare=function(s){
  message(Sys.time()," filtered ",s)
  d=cl[cl$sampleid==s,]
  x=load10(s,"filtered",d)
  saveRDS(x,cache(s,"toc"),compress=FALSE)
  aggregatePB(x,d,s,"Original")
  message(s," matched ",ncol(x)," nuclei, ",sum(x)," UMI")
}
if(run("prepare")){
 tab(cl,"retained_nuclei.tsv")
 for(s in S){prepare(s);gc()}
}
if(run(c("diagnostic","correct","report","figure"))) library(SoupX)
diagnose=function(s){
 message(Sys.time()," raw ",s)
 d=cl[cl$sampleid==s,]
 x=readRDS(cache(s,"toc"))
 raw=load10(s,"raw",d)
 stopifnot(identical(raw[,d$key]@x,x@x),identical(raw[,d$key]@i,x@i),identical(raw[,d$key]@p,x@p),min(colSums(x))>100)
 sc=SoupChannel(tod=raw,toc=x,calcSoupProfile=FALSE)
 rm(raw);gc()
 sc=estimateSoup(sc,soupRange=c(0,101))
 empty=sc$nDropUMIs>=1 & sc$nDropUMIs<=100
 total=sum(sc$nDropUMIs[empty])
 stopifnot(total==sum(sc$soupProfile$counts))
 q=data.frame(sample=s,n_retained=ncol(x),filtered_match=1,raw_match=1,raw_filtered_identical=TRUE,
  n_clusters=length(unique(d$clusters)),raw_barcodes=length(empty),empty_droplets=sum(empty),empty_UMI=total,
  pathway_UMI=sum(sc$soupProfile[ids,"counts"]),module_UMI=sum(sc$soupProfile[mod,"counts"]))
 q$pathway_fraction=q$pathway_UMI/total
 q$module_fraction=q$module_UMI/total
 a=data.frame(sample=s,ensembl_id=ids,gene=symbols[ids],shared15=ids %in% mod,
              empty_UMI=sc$soupProfile[ids,"counts"],fraction=sc$soupProfile[ids,"est"])
 saveRDS(list(q=q,a=a,soup=sc$soupProfile),cache(s,"ambient"))
 message(s," empty UMI ",total," module ",q$module_fraction)
 sc=setClusters(sc,setNames(d$clusters,d$key))
 dr=as.matrix(d[,c("UMAP_1","UMAP_2")]);rownames(dr)=d$key
 sc=setDR(sc,dr)
 ### The ambient counts are now stored in soupProfile. Drop barcode totals and
 # reattach the identical, separately cached toc in correct() to bound memory.
 sc$nDropUMIs=NULL
 sc$toc=NULL
 saveRDS(sc,cache(s,"channel"))
}
selected=intersect(strsplit(Sys.getenv("DOE_SAMPLES",paste(S,collapse=",")),",")[[1]],S)
if(stage=="all")stopifnot(setequal(selected,S))
if(run("diagnostic"))for(s in selected){diagnose(s);gc()}
# Same mouse-level contrasts as project analyses 07, 09, 16 and 17.
project="hippocampus_stress"
prev=function(path) readtab(file.path(project,path))
fitScore=function(y){
 z=data.frame(mice,y=as.numeric(y))
 fit=lm(y~batch+condition,z)
 b=unname(coef(fit)[3])
 ci=confint(fit,3)
 loo=sapply(1:6,function(i) unname(coef(lm(y~batch+condition,z[-i,]))[3]))
 data.frame(diff=b,lo=ci[1],hi=ci[2],P=summary(fit)$coef[3,4],LOO_positive=sum(loo>0),
            LOO_same=sum(sign(loo)==sign(b)),LOO_min=min(loo),LOO_max=max(loo))
}
norm=function(x,design=D,whole=FALSE){
 y=edgeR::DGEList(x)
 k=edgeR::filterByExpr(y,design=design)
 edgeR::normLibSizes(y[k,,keep.lib.sizes=whole],method="TMM")
}
eff=function(x) with(norm(x)$samples,lib.size*norm.factors)
ql=function(x,i=1:6){
 design=D[i,,drop=FALSE]
 y=norm(x[,i,drop=FALSE],design)
 fit=edgeR::glmQLFit(y,design=design,robust=TRUE)
 edgeR::glmQLFTest(fit,coef="conditionCUMS")$table
}
methods3=c("Original","Auto","Stress")
analyze=function(method){
 message(Sys.time()," scoring ",method)
 data=lapply(S,function(s)readRDS(cache(s,method)))
 n=sapply(data,function(v)v$n[1:9])
 mats=lapply(1:10,function(j) {x=sapply(data,function(v)v$pb[,j]);colnames(x)=S;x})
 names(mats)=c(pop,"cluster1")
 if(method=="Original"){
   meta=subset(prev("17_composition_sensitivity/data/partition_libraries.tsv"),resolution=="all_retained")
   ref=prev("17_composition_sensitivity/data/partition_counts.tsv.gz")
   stopifnot(identical(meta$sample,rep(S,9)),all(meta$stratum==rep(pop,each=6)),all(as.vector(t(n))==meta$nuclei),
    all(do.call(cbind,mats[1:9])==as.matrix(ref[match(ft$id,ref$feature_id),meta$library])))
 }
 # edgeR prior anchored to all eight reviewed groups. Subclusters cancel in the original prior scaling.
 offsets=unlist(lapply(mats[1:8],eff),use.names=FALSE)
 mat=do.call(cbind,mats[1:8])
 lc=edgeR::cpm(mat[ids,],lib.size=offsets,log=TRUE,prior.count=1)
 z=scale(t(lc[,1:36]))
 store=list()
 rec=function(label,scale,vals,gs){
   v=data.frame(method,population=label,scale,gene_set=gs,genes=nrow(vals),mice,score=colMeans(vals))
   store[[length(store)+1L]]<<-v
 }
 for(j in 1:6){
   sub=t(z[(1:6)+6*(j-1),])
   rec(pop[j],"six_population_z",sub,"Pathway")
   rec(pop[j],"six_population_z",sub[mod,],"Module")
 }
 dg=mats[[10]]
 off=eff(dg)
 if(method=="Original"){
  shared=ids[rowSums(edgeR::cpm(dg[ids,],lib.size=off)>=1)>=2]
  stopifnot(length(shared)==152,all(mod %in% shared))
  saveRDS(shared,cache("DG","genes"))
 }
 shared=readRDS(cache("DG","genes"))
 dz=t(scale(t(edgeR::cpm(dg[shared,],lib.size=off,log=TRUE,prior.count=1))))
 rec("cluster1","cluster1_z",dz,"Pathway")
 rec("cluster1","cluster1_z",dz[mod,],"Module")
 # S8a: keep full library sizes when deriving TMM factors and reuse observed factors for fixed mixtures.
 raw=Reduce("+",mats[1:9])
 nf=norm(raw,whole=TRUE)$samples$norm.factors
 w=rowMeans(sweep(n,2,colSums(n),"/"))
 obs=sweep(raw[ids,],2,colSums(raw),"/")
 fixed=sapply(1:6,function(i){
   block=data[[i]]$pb[,1:9]
   mass=w/n[,i]
   drop(block[ids,] %*% mass)/sum(colSums(block)*mass)
 })
 expr=function(v)log2(sweep(v*1e6,2,nf,"/")+0.5)
 e=list(observed=expr(obs),fixed=expr(fixed),fixed_minus_observed=expr(fixed)-expr(obs))
 for(k in names(e)){
  rec(k,"log2_CPM",e[[k]],"Pathway")
  rec(k,"log2_CPM",e[[k]][mod,],"Module")
 }
 scores=do.call(rbind,store)
 res=do.call(rbind,lapply(store,function(v) cbind(v[1,1:5],fitScore(v$score))))
 res$Holm_P=NA_real_
 res$Holm_family="none_S8"
 for(k in c("Module","Pathway")){
   i=which(res$population %in% pop[1:6] & res$gene_set==k)
   res$Holm_P[i]=p.adjust(res$P[i],"holm")
   res$Holm_family[i]="six_populations"
 }
 i=which(res$population=="cluster1")
 res$Holm_P[i]=p.adjust(res$P[i],"holm")
 res$Holm_family[i]="two_DG_sets"
 res$CAMERA_genes=res$CAMERA_P=res$CAMERA_Holm4=res$CAMERA_Holm6=NA_real_
 res$CAMERA_direction=NA_character_
 path=which(res$gene_set=="Pathway" & res$population %in% pop[1:6])
 for(j in 1:6){
   v=limma::voom(norm(mats[[j]]),D,plot=FALSE)
   cam=limma::camera(v,list(pathway=which(rownames(v)%in%ids)),design=D,contrast="conditionCUMS",inter.gene.cor=NA_real_)
   res[path[j],c("CAMERA_genes","CAMERA_P","CAMERA_direction")]=list(cam$NGenes,cam$PValue,as.character(cam$Direction))
 }
 res$CAMERA_Holm4[path[1:4]]=p.adjust(res$CAMERA_P[path[1:4]],"holm")
 res$CAMERA_Holm6[path]=p.adjust(res$CAMERA_P[path],"holm")
 print(res[,c("population","gene_set","diff","Holm_P","CAMERA_Holm4")])
 genesOut=do.call(rbind,lapply(1:4,function(j){
   message(Sys.time()," QL ",method," ",pop[j])
   x=mats[[j]]
   full=ql(x)
   loo=sapply(1:6,function(i)ql(x,(1:6)[-i])[mod,"logFC"])
   colnames(loo)=paste0("omit_",S)
   data.frame(method,population=pop[j],gene=unname(symbols[mod]),ensembl_id=mod,
    log2FC=full[mod,"logFC"],P=full[mod,"PValue"],BH_P=p.adjust(full$PValue,"BH")[match(mod,rownames(full))],
    tested=nrow(full),LOO_estimable=rowSums(is.finite(loo)),LOO_positive=rowSums(loo>0,na.rm=TRUE),loo)
 }))
 stopifnot(all(is.finite(scores$score)),nrow(genesOut)==60)
 if(method=="Original"){
   pref="07_protein_folding_scope/data/"
   gold=prev(paste0(pref,"protein_folding_gene_effects.tsv"))
   gold=gold[match(paste(genesOut$population,genesOut$ensembl_id),paste(gold$lineage,gold$feature_id)),]
   de=prev("16_module_deepening/deletion_effects.tsv")
   de=subset(de,dataset=="CUMS" & scenario=="full")
   checks=data.frame(item=c("S3a_pathway_6","S3a_CAMERA_4","S4a_logFC_60","S4a_BH_60","S4b_DG_2","shared15_Z_4","S8a_module_2"),
    max_abs_error=c(max(abs(res$diff[path]-prev(paste0(pref,"lineage_effects.tsv"))$beta[1:6])),
    max(abs(res$CAMERA_Holm4[path[1:4]]-prev(paste0(pref,"protein_folding_camera.tsv"))$holm_p_four_lineages)),
    max(abs(genesOut$log2FC-gold$beta)),max(abs(genesOut$BH_P-gold$gene_fdr)),
    max(abs(res$diff[i]-c(.418983563412978,1.2875683355137))),
    max(abs(res$diff[seq(2,8,2)]-de$effect[match(pop[1:4],de$context)])),
    max(abs(res$diff[c(16,18)]-c(.316969142312251,.359617886881888)))))
   print(checks)
   tab(checks,"original_reproduction.tsv")
   stopifnot(all(checks$max_abs_error<1e-7),all(genesOut$log2FC>0),all(genesOut$LOO_positive==6))
 }
 saveRDS(list(res=res,genes=genesOut,scores=scores),cache(method,"fit"))
 message(Sys.time()," verified ",method)
}
if(run("original"))analyze("Original")

correct=function(s){
 stopifnot(file.exists(cache("Original","fit")))
 if(!file.exists(cache(s,"channel"))) {diagnose(s);gc()}
 sc=readRDS(cache(s,"channel"))
 sc$toc=readRDS(cache(s,"toc"))
 d=cl[cl$sampleid==s,]
 stopifnot(identical(colnames(sc$toc),rownames(sc$metaData)),all(sc$metaData$clusters==d$clusters))
 notes=character()
 log=function(x) {notes<<-c(notes,x);message(x)}
 set.seed(seed+match(s,S))
 fit=tryCatch(autoEstCont(sc,doPlot=FALSE),error=function(e){log(paste("autoEstCont error",conditionMessage(e)));NULL})
 auto=if(is.null(fit))NA_real_ else unname(unique(fit$metaData$rho))
 fallback=!is.finite(auto)||auto<=0.01
 if(fallback){
   log("Automatic fit failed or reached the 1% search floor. Using lineage-restricted non-expression sets.")
   setsNE=list(myelin=genes(c("Mbp","Plp1")),astro=genes(c("Aqp4","Aldoc")),neur=genes(c("Slc17a7","Snap25")))
   neu=d$pop %in% pop[c(3,4,7)]
   accept=cbind(myelin=neu,astro=neu,neur=d$pop %in% pop[c(1,2,5,6)])
   rownames(accept)=d$key
   fit=calculateContaminationFraction(sc,setsNE,accept)
 }
 rho=unname(unique(fit$metaData$rho))
 stress=max(0.15,if(is.finite(auto))auto else rho)
 info=data.frame(sample=s,rho_auto=auto,rho_used=rho,rho_fixed=stress,marker_fallback=fallback,
   total_original=sum(sc$toc),notes=paste(notes,collapse=" | "))
 message(s," rho=",rho," stress=",stress)
 for(m in c("Auto","Stress")){
  use=if(m=="Auto")rho else stress
  channel=if(use==rho) fit else setContaminationFraction(sc,use)
  set.seed(seed+100L*match(s,S)+as.integer(use!=rho))
  y=drop0(as(adjustCounts(channel,roundToInt=TRUE,verbose=0),"CsparseMatrix"))
  stopifnot(identical(dimnames(y),dimnames(sc$toc)),min(y@x)>=0,all(y@x==round(y@x)),all(colSums(y)<=sc$metaData$nUMIs))
  aggregatePB(y,d,s,m)
  info[[paste0("total_",m)]]=sum(y)
  colnames(y)=d$Barcode
  saveRDS(y,fileout("matrices",paste0(s,"_",m,".rds")),compress="gzip")
  message(Sys.time()," saved ",s," ",m)
  rm(y);gc()
 }
 saveRDS(info,cache(s,"rho"))
}
if(run("correct"))for(s in selected){
  warns=character()
  withCallingHandlers(correct(s),warning=function(w)warns<<-c(warns,conditionMessage(w)))
  writeLines(warns,fileout(paste0("warnings_",s,".txt")))
  gc()
}
if(run("corrected"))for(m in methods3[-1])analyze(m)
combine=function(x) as.data.frame(rbindlist(x,use.names=TRUE))
getR=function(s,k)readRDS(cache(s,k))
getAll=function(k,field=NULL)combine(lapply(S,function(s)if(is.null(field))getR(s,k) else getR(s,k)[[field]]))
# Cross-check low rho via a pooled Poisson offset; never overwrite a valid auto estimate.
markerCheck=function(s){
 sc=getR(s,"channel");sc$toc=getR(s,"toc")
 d=cl[cl$sampleid==s,]
 ne=list(myelin=genes(c("Mbp","Plp1")),astro=genes(c("Aqp4","Aldoc")),neur=genes(c("Slc17a7","Snap25")))
 neu=d$pop %in% pop[c(3,4,7)]
 accept=cbind(myelin=neu,astro=neu,neur=d$pop %in% pop[c(1,2,5,6)])
 rownames(accept)=d$key
 f=calculateContaminationFraction(sc,ne,accept,verbose=FALSE)
 data.frame(sample=s,rho_marker=unname(f$metaData$rho[1]))
}
verify=function(s,m){
 path=fileout("matrices",paste0(s,"_",m,".rds"))
 x=readRDS(path);d=cl[cl$sampleid==s,]
 stopifnot(validObject(x),identical(rownames(x),ft$id),identical(colnames(x),d$Barcode),
   all(x@x==round(x@x)),min(x@x)>=0,all(colSums(x)>0))
 A=cbind(outer(d$pop,pop,"=="),d$clusters==1)
 stopifnot(all(as.matrix(x%*%Matrix(A*1,sparse=TRUE))==getR(s,m)$pb))
 data.frame(file=basename(path),n_genes=nrow(x),n_nuclei=ncol(x),UMI=sum(x),md5=unname(tools::md5sum(path)))
}
if(run("report")){
 qc=cbind(mice,getAll("ambient","q")[,-1],getAll("rho")[,-1])
 qc$rho_marker=combine(lapply(S,markerCheck))$rho_marker
 qc$warnings=vapply(S,function(s)paste(readLines(fileout(paste0("warnings_",s,".txt"))),collapse=" | "),"")
 for(m in methods3[-1])qc[[paste0("fraction_removed_",m)]]=1-qc[[paste0("total_",m)]]/qc$total_original
 ambient=getAll("ambient","a")
 tab(ambient,"ambient_gene_fractions.tsv")
 leakD=combine(lapply(methods3,function(m)getAll(m,"leak")))
 for(k in c("glia","neurons")){
  z=subset(leakD,recipient==k & gene=="combined")
  for(m in methods3){
    b=z[z$method==m,]
    stopifnot(identical(b$sample,S))
    qc[[paste0(k,"_leak_",m)]]=b$fraction
    if(m!="Original")qc[[paste0(k,"_reduction_",m)]]=1-b$fraction/z$fraction[z$method=="Original"]
  }
 }
 csv(qc,"soupx_sample_qc_and_ambient_profile.csv")
 tab(leakD,"leakage_by_marker.tsv")
 prof=cbind(qc[,c("empty_droplets","empty_UMI","pathway_fraction","module_fraction","rho_auto","rho_marker")],
  sapply(mod,function(id) ambient$fraction[ambient$ensembl_id==id]))
 names(prof)[7:21]=symbols[mod]
 comps=combine(lapply(names(prof),function(k){
   y=prof[[k]]
   combine(lapply(c("CUMS_minus_Control","Batch1_minus_Batch2"),function(comp){
     a=if(comp=="CUMS_minus_Control")mice$condition=="CUMS" else mice$batch=="1"
     fit=lm(y~a+other,data=data.frame(y,a,other=if(comp=="CUMS_minus_Control")mice$batch else mice$condition))
     ci=confint(fit,2)
     data.frame(metric=k,contrast=comp,n_A=sum(a),n_B=sum(!a),mean_A=mean(y[a]),mean_B=mean(y[!a]),
       mean_diff=mean(y[a])-mean(y[!a]),adjusted_diff=unname(coef(fit)[2]),lo=ci[1],hi=ci[2],nominal_P=summary(fit)$coef[2,4])
   }))
 }))
 tab(comps,"ambient_condition_batch.tsv")
 fits=lapply(methods3,function(m)getR(m,"fit"))
 getField=function(k) combine(lapply(fits,"[[",k))
 tab(getField("scores"),"mouse_scores.tsv")
 tab(getField("res"),"soupx_summary.tsv")
 tab(getField("genes"),"gene_full_and_loo.tsv")
 wide=function(field,keys){
  ans=fits[[1]][[field]][keys]
  for(j in 1:3){
    a=fits[[j]][[field]]
    stopifnot(all(as.matrix(ans[keys])==as.matrix(a[keys])))
    b=a[setdiff(names(a),c(keys,"method"))]
    names(b)=paste0(methods3[j],"_",names(b))
    ans=cbind(ans,b)
  }
  ans
 }
 result=wide("res",c("population","gene_set","genes","scale","Holm_family"))
 genesD=wide("genes",c("gene","ensembl_id","population"))
 csv(result,"soupx_pathway_and_module_comparison.csv")
 csv(genesD,"soupx_15gene_log2fc_matrix.csv")
 metrics=combine(lapply(fits,function(f){
  v=f$genes
  data.frame(method=v$method[1],n=nrow(v),positive=sum(v$log2FC>0),LOO_all_positive=sum(v$LOO_positive==6),
   positive_full_and_all_LOO=sum(v$LOO_positive==6 & v$log2FC>0),same_sign=sum(sign(v$log2FC)==sign(genesD$Original_log2FC)),
   Pearson_r=cor(v$log2FC,genesD$Original_log2FC),min_BH=min(v$BH_P))
 }))
 print(metrics)
 tab(metrics,"concordance.tsv")
 tab(combine(lapply(methods3[-1],function(m)combine(lapply(S,verify,m=m)))),"matrix_manifest.tsv")
}
# Quantitative grid, 183 x 166 mm. Test whether direction persists after reducing
# marker leakage. a: exposure, b: residual leakage, c: effects by scale, d: paired estimates.
# Vector text and 300 dpi PNG; same source tables as the supplement, no jitter.
if(run("figure")){
 library(grid)
 library(edgeR)
 library(limma)
 qc=read.csv(fileout("soupx_sample_qc_and_ambient_profile.csv"))
 v=readtab(fileout("soupx_summary.tsv"))
 gd=read.csv(fileout("soupx_15gene_log2fc_matrix.csv"))
 concord=readtab(fileout("concordance.tsv"))
 pal=c("#204D79","#007F79","#D45B2A")
 ink="#1B3043";slate="#506475";faint="#DBE3E9"
 fill=ifelse(qc$condition=="Control",pal[1],pal[3])
 sh=ifelse(qc$batch==1,21,22)
 shape=c(21,22,24)
 unitmm=function(x) unit(x,"mm")
 txt=function(x,y,s,sz=7,col=ink,bold=FALSE,adj="centre",rot=0)
  grid.text(s,unitmm(x),unitmm(H-y),just=c(adj,"centre"),rot=rot,
   gp=gpar(fontfamily="Arial",fontsize=sz,fontface=if(bold)"bold" else "plain",col=col,lineheight=1.02))
 seg=function(x,y,a,b,col=faint,lw=.65,lt=1)
  grid.segments(unitmm(x),unitmm(H-y),unitmm(a),unitmm(H-b),gp=gpar(col=col,lwd=lw,lty=lt,lineend="butt"))
 pt=function(x,y,color,pch=21,size=2.2,bg=color,lw=.65)
  grid.points(unitmm(x),unitmm(H-y),pch=pch,size=unitmm(size),gp=gpar(col=color,fill=bg,lwd=lw))
 tag=function(x,y,l,t){txt(x,y,l,10,bold=TRUE,adj="left");txt(x+5,y,t,8.4,bold=TRUE,adj="left")}
 page=function(w,h){
  H<<-h
  grid.newpage()
  grid.rect(gp=gpar(col=NA,fill="white"))
 }
 draw=function(){
 page(183,166)
 tag(2,4,"a","Ambient RNA by library")
 tag(84,4,"b","Cross-lineage marker fractions")
 # a
 X=function(x)16+5.6*x
 Y=function(y)49-33*(y-.10)/.05
 for(y in seq(.10,.15,.01)){
   seg(16,Y(y),75,Y(y))
   txt(14,Y(y),sprintf("%.2f",y),6.5,slate,adj="right")
 }
 seg(16,16,16,49,slate);seg(16,49,75,49,slate)
 for(t in seq(0,10,2)){seg(X(t),49,X(t),50,slate);txt(X(t),52.5,t,6.5)}
 txt(45,57,"Estimated contamination (%)",7)
 txt(3.5,32.5,"Module in ambient UMIs (%)",7,rot=90)
 xa=X(100*qc$rho_auto);ya=Y(100*qc$module_fraction)
 pt(xa,ya,fill,sh,2.55)
 for(i in 1:6)txt(xa[i]+if(i %in% c(3,5))-2.1 else 2.1,ya[i]-.3,qc$sample[i],6.7,fill[i],TRUE,if(i %in% c(3,5))"right" else "left")
 for(i in 1:4){
  x=c(16,32,47,63)[i]
  pt(x,10.3,c(pal[1],pal[3],ink,ink)[i],c(21,21,21,22)[i],2.2,c(pal[1],pal[3],"white","white")[i])
  txt(x+2.3,10.3,c("Control","CUMS","Batch 1","Batch 2")[i],6.4,adj="left")
 }
 # b
 yB=function(z)49-33*z/400
 txt(85.3,32.5,"Marker UMIs per million",7,rot=90)
 for(t in seq(0,400,100)){
  txt(95,yB(t),t,6.5,slate,adj="right")
  for(x in c(97,141))seg(x,yB(t),x+39,yB(t))
 }
 for(k in 1:2){
   x0=c(97,141)[k];xs=x0+c(4,20,35)
   txt(x0+19.5,10.3,c("Neuronal markers in glia","Glial markers in neurons")[k],6.8,bold=TRUE)
   a=as.matrix(qc[paste0(c("glia","neurons")[k],"_leak_",methods3)])*1e6
   for(i in 1:6){
    ys=yB(a[i,])
    seg(xs[1:2],ys[1:2],xs[2:3],ys[2:3],adjustcolor(fill[i],.52),.85)
    pt(xs,ys,fill[i],sh[i],1.8,"white",.8)
   }
   txt(xs,52.9,c("Original","Auto","15%"),6.5)
   r=apply(1-a[,2:3]/a[,1],2,median)
   txt(xs[1]-.2,57.2,"Median drop",6.1,slate)
   txt(xs[2:3],57.2,sprintf("%.0f%%",100*r),6.3,slate,TRUE)
 }
 # c
 tag(2,65,"c","15-gene module differences")
 tag(103,65,"d","Gene-level concordance")
 for(j in 1:3){
   x=c(8,31,58)[j]
   pt(x,71.7,pal[j],shape[j],2.1)
   txt(x+2.5,71.7,c("Original","SoupX auto","SoupX 15%")[j],6.8,adj="left")
 }
 txt(93,71.7,"LOO +",6.5,bold=TRUE)
 f=v[v$gene_set=="Module",]
 labs=c("Astrocytes","Mature\noligodendrocytes","Excitatory neurons","Unresolved\nneurons","Observed","Fixed proportions")
 for(k in 1:2){
   groups=if(k==1)pop[1:4] else c("observed","fixed")
   times=if(k==1)c(83,95,107,119) else c(139,151)
   top=times[1]-5.5;bottom=tail(times,1)+5.5
   xt=if(k==1)seq(0,1.2,.3) else seq(0,1,.25)
   xf=function(z)36+49*z/max(xt)
   txt(5,top-1.6,c("Cell populations  ·  common z score","Whole hippocampus  ·  mean log2 CPM")[k],6.65,slate,TRUE,"left")
   for(h in xt){
     seg(xf(h),top,xf(h),bottom,if(h==0)slate else faint,if(h==0).8 else .55)
     txt(xf(h),bottom+2.2,format(h,trim=TRUE),6.2,slate)
   }
   for(i in seq_along(groups)){
     y=times[i]
     txt(5,y,labs[i+4*(k-1)],6.7,adj="left")
     sub=f[f$population==groups[i],]
     for(j in 1:3){
       yy=y+(j-2)*3.35
       seg(xf(sub$lo[j]),yy,xf(sub$hi[j]),yy,pal[j],1)
       pt(xf(sub$diff[j]),yy,pal[j],shape[j],2.1)
       txt(93,yy,paste0(sub$LOO_positive[j],"/6"),6.15,pal[j])
     }
   }
 }
 txt(60,163,"CUMS − control (95% CI)",7)
 # d. Keep the full range and magnify the near-origin region on a separate set of axes.
 for(j in 2:3){
  xx=c(0,110,147)[j];cc=pal[j]
  pt(xx,71.7,cc,shape[j],2)
  txt(xx+2.3,71.7,sprintf("%s   r = %.3f   %d/60",c("","Auto","15%")[j],concord$Pearson_r[j],concord$same_sign[j]),6.5,cc,TRUE,"left")
 }
 for(k in 1:2){
  top=c(77,122)[k];bottom=top+32
  xlim=if(k==1)c(-.05,3.6) else c(0,.8)
  ylim=if(k==1)c(-.35,4.5) else c(-.24,1.10)
  xt=if(k==1)0:3 else seq(0,.8,.2)
  yt=if(k==1)0:4 else seq(-.2,1,.2)
  xd=function(z)116+(z-xlim[1])*63/diff(xlim)
  yd=function(z)bottom-(z-ylim[1])*32/diff(ylim)
  for(h in yt){
    seg(116,yd(h),179,yd(h),if(h==0)slate else faint,.55)
    txt(114.5,yd(h),format(round(h,1),trim=TRUE),6.2,slate,adj="right")
  }
  seg(116,top,116,bottom,slate);seg(116,bottom,179,bottom,slate)
  seg(xd(0),yd(0),xd(xlim[2]),yd(xlim[2]),slate,.8,2)
  for(h in xt){seg(xd(h),bottom,xd(h),bottom+.9,slate);txt(xd(h),bottom+2.8,format(h,trim=TRUE),6.3)}
  txt(104.5,top+16,"Corrected log2 FC",7,rot=90)
  for(j in 3:2){
   x=gd$Original_log2FC;y=gd[[paste0(methods3[j],"_log2FC")]]
   ok=x<=xlim[2] & y<=ylim[2] & y>=ylim[1]
   pt(xd(x[ok]),yd(y[ok]),pal[j],shape[j],if(k==1)1.75 else 2.05,adjustcolor(pal[j],.28),.7)
  }
  if(k==1){
   txt(118,80,"All 60 pairs",6.8,bold=TRUE,adj="left")
   txt(118,84,"Dashed line indicates equality",6.2,slate,adj="left")
   txt(158,79,"Fkbp5",6.5,slate,TRUE)
   seg(162,79,xd(3.26)-1.6,yd(4.26),slate,.55)
   seg(161,80,xd(2.74)-1,yd(3.23)-.6,slate,.55)
  }else{
   txt(116,118,"Detail near zero",6.8,bold=TRUE,adj="left")
   txt(179,118,"58 pairs per correction",6.2,slate,adj="right")
   txt(117.2,yd(-.13),"Pfdn2",6.1,pal[2],TRUE,"left")
   txt(133,yd(-.15),"Hsp90aa1",6.1,pal[3],TRUE,"left")
  }
 }
 txt(147.5,163,"Original log2 FC",7)
 }
 base=fileout("Fig_S6_soupx_sensitivity")
 cairo_pdf(paste0(base,".pdf"),183/25.4,166/25.4,family="Arial")
 draw();dev.off()
 for(dpi in c(300,155)){
   png(if(dpi==300)paste0(base,".png") else file.path(work,"preview.png"),width=183,height=166,units="mm",res=dpi,type="cairo",bg="white")
   draw();dev.off()
 }
 tab(data.frame(analysis=c("all_pairs","excluding_Fkbp5"),n=c(60,56),
   auto=c(concord$Pearson_r[2],with(subset(gd,gene!="Fkbp5"),cor(Original_log2FC,Auto_log2FC))),
   stress=c(concord$Pearson_r[3],with(subset(gd,gene!="Fkbp5"),cor(Original_log2FC,Stress_log2FC)))),"correlation_check.tsv")
 writeLines(c(paste("Seed",seed),"Data input via data.table::fread",capture.output(sessionInfo())),fileout("sessionInfo.txt"))
}

if(run("figure")){
 # Compact supplement, with separate machine-readable full-precision results.
 pv=function(x) ifelse(is.na(x),"–",formatC(x,format="g",digits=3))
 label=c("Astrocytes","Mature oligodendrocytes","Excitatory neurons","Unresolved neurons","OPCs","Microglia",
  "Cluster 1 (DG)","Observed","Fixed proportions","Fixed − observed")
 header=function(i){
   page(210,270)
   txt(12,11,"Table S10",11,pal[1],TRUE,"left")
   txt(198,11,paste(i,"/ 2"),8,slate,adj="right")
   txt(12,20,"Ambient RNA and sensitivity to SoupX correction",13,ink,TRUE,"left")
   seg(12,26,198,26,pal[1],1.3)
 }
 section=function(y,s)txt(12,y,s,9.2,pal[1],TRUE,"left")
 note=function(y,s)txt(12,y,s,7.4,slate,adj="left")
 row=function(y,x,s,head=FALSE,size=7.5){
  for(j in seq_along(x))txt(x[j],y,s[j],size,if(head)pal[1] else ink,head,if(j==1)"left" else "centre")
 }
 pdfTable=function(){
  header(1)
  section(33,"a   Empty droplets and estimated contamination")
  x=c(12,34,54,76,100,124,146,167,188)
  row(41,x,c("Mouse","Batch","Nuclei","Droplets","UMIs","Pathway (%)","Module (%)","Auto (%)","Marker (%)"),TRUE)
  seg(12,44,198,44)
  for(i in 1:6){
   a=qc[order(qc$sample)[i],]
   row(41+6*i,x,c(a$sample,a$batch,format(c(a$n_retained,a$empty_droplets,a$empty_UMI),big.mark=",",trim=TRUE),
      sprintf("%.4f",100*c(a$pathway_fraction,a$module_fraction)),sprintf("%.2f",100*c(a$rho_auto,a$rho_marker))))
  }
  seg(12,81,198,81)
  note(86,"C1–C3 were controls and M1–M3 were exposed to CUMS. Droplets had 1–100 UMIs. Pathway and module percentages use all such UMIs.")
  note(90.5,"Auto denotes the SoupX estimate. Marker denotes a separate estimate from putative non-expressing populations, used as a diagnostic only.")
  section(100,"b   Batch-adjusted score differences with unadjusted 95% confidence intervals and positive refits")
  x=c(12,76,125,174)
  row(108,x,c("Population or mixture","Original","SoupX auto","SoupX 15%"),TRUE,8)
  seg(12,111,198,111)
  for(k in 1:2){
    z=v[v$gene_set==c("Pathway","Module")[k],]
    y=116+(k-1)*67
    txt(12,y,c("Protein folding pathway","Shared 15-gene module")[k],8,pal[2],TRUE,"left")
    for(i in 1:10){
      a=z[i+10*(0:2),]
      row(y+5.7*i,x,c(label[i],sprintf("%+.3f [%+.3f, %+.3f]   %d/6",a$diff,a$lo,a$hi,a$LOO_positive)),size=7.2)
    }
    seg(12,y+60,198,y+60)
  }
  note(249,"Effects are CUMS minus control (three mice per group). Refits omit one mouse at a time. The first six rows use the common z-score reference.")
  note(254,"Cluster 1 uses within-cluster z scores and the original 152 covered pathway genes. Whole-hippocampus scores use mean log2 CPM.")
  note(259,"Fixed proportions use the unweighted mean nuclear fractions of nine populations. Fixed minus observed is a within-mouse contrast.")
  header(2)
  section(33,"c   Holm-adjusted P values for pathway scores and competitive enrichment")
  x=c(12,65,90,115,142,165,189)
  txt(90,41,"Pathway score",8,slate,TRUE)
  txt(165,41,"CAMERA",8,slate,TRUE)
  seg(54,44,126,44);seg(131,44,198,44)
  row(48,x,c("Population",rep(c("Original","Auto","15%"),2)),TRUE)
  for(i in 1:6){
   z=v[v$population==pop[i] & v$gene_set=="Pathway",]
   row(48+6*i,x,c(label[i],pv(z$Holm_P),pv(z$CAMERA_Holm4)))
  }
  seg(12,88,198,88)
  note(93,"Holm adjustment covers six populations for scores and four for CAMERA. Dashes indicate populations outside the primary CAMERA family.")
  note(98,"CAMERA used the expressed subset of the 155 genes in each fit. All four primary enrichment directions were positive in all three analyses.")
  section(108,"d   Module gene log2 fold changes across the four primary populations")
  note(115,"Each cell gives the original estimate, the automatic correction and the 15% stress test, in that order. Negative estimates appear in orange.")
  x=c(12,55,96,137,178)
  row(123,x,c("Gene","Astrocytes","Mature oligodendrocytes","Excitatory neurons","Unresolved neurons"),TRUE,7.4)
  seg(12,127,198,127)
  for(i in 1:15){
   y=126+6.35*i
   txt(12,y,gd$gene[i],7.7,adj="left")
   for(j in 1:4){
    b=unlist(gd[i+15*(j-1),paste0(methods3,"_log2FC")])
    txt(x[j+1]+c(-12,0,12),y,sprintf("%.3f",b),7.4,ifelse(b<0,pal[3],ink))
   }
  }
  seg(12,225,198,225)
  for(j in 1:3){
   a=concord[j,]
   txt(12,226+6*j,c("Original","SoupX auto","SoupX 15%")[j],7.8,pal[j],TRUE,"left")
   txt(50,226+6*j,sprintf("%d/60 positive in the full fit         %d/60 positive in all six refits         Minimum BH-adjusted P = %.3f",a$positive,a$LOO_all_positive,a$min_BH),7.6,adj="left")
  }
  note(252,"Gene-level models used edgeR quasi-likelihood tests. Benjamini–Hochberg adjustment covered all tested genes within each population.")
  note(257,"Module genes were selected in these same mice. The comparisons are descriptive and the 60 estimates are statistically dependent.")
 }
 cairo_pdf(fileout("Table_S10_soupx.pdf"),210/25.4,270/25.4,family="Arial",onefile=TRUE)
 pdfTable();dev.off()
 png(file.path(work,"table-%d.png"),width=210,height=270,units="mm",res=120,type="cairo")
 pdfTable();dev.off()
 for(j in 1:3){
   x=matrix(gd[[paste0(methods3[j],"_log2FC")]],15,4,dimnames=list(NULL,pop[1:4]))
   tab(data.frame(gene=gd$gene[1:15],ensembl_id=gd$ensembl_id[1:15],x),paste0("log2FC_15x4_",methods3[j],".tsv"))
 }
}

