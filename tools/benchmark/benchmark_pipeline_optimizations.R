# Small deterministic stage timing; no downloads or shared installations.
# prepare LIBRARY FIXTURE_ROOT
# run LIBRARY FIXTURE_ROOT OUTPUT_ROOT LABEL
args<-commandArgs(TRUE);stopifnot(length(args)>=3L,args[1]%in%c("prepare","run"))
lib<-normalizePath(args[2],mustWork=TRUE);.libPaths(c(lib,.libPaths()));library(gsim,lib.loc=lib)
stopifnot(normalizePath(find.package("gsim"))==normalizePath(file.path(lib,"gsim")))
Sys.unsetenv("GSIM_HAP_STAGING_BYTES")
root<-args[3]
variants<-function(chr,m) {
  ids<-paste0("chr",chr,"_m",seq_len(m))
  data.frame(chromosome=rep(chr,m),variant_id=ids,genetic_position_cm=seq(0,90,length.out=m),
    base_pair_position=seq_len(m)*1000,alt="G",ref="A",bit1_allele="G",bit0_allele="A",stringsAsFactors=FALSE)
}
close_pair<-function(x){gsim:::.gsim_packed_close(x$h1);gsim:::.gsim_packed_close(x$h2)}
if(args[1]=="prepare") {
  stopifnot(!dir.exists(root));dir.create(root)
  n<-20000L;mc<-1024L;labels<-sprintf("%02d",1:4);q<-4L
  ped<-gsim_pedigree(n_animals=n,n_generations=5L,founder_generations=1L,
    sires_per_generation=n%/%50L,dams_per_generation=n%/%25L,
    overlapping_generation_probability=.2,unknown_sire_probability=0,unknown_dam_probability=0,
    new_founder_probability=0,unphenotyped_probability=0,seed=4401)
  tab<-ped$pedigree[match(ped$canonical_order,ped$pedigree$animal),]
  ids<-as.character(tab$animal);founders<-ids[is.na(tab$sire)&is.na(tab$dam)]
  stopifnot(length(founders)==4000L)
  raw<-maps<-list();markers<-character()
  samples<-gsim:::.gsim_plink_pedigree_metadata(ped)
  bed<-gsim:::.gsim_plink_dataset_create(file.path(root,"population"),samples)
  hap<-gsim:::.gsim_hap_dataset_create(file.path(root,"founders"),gsim:::.gsim_plink_sample_metadata(founders))
  for(k in seq_along(labels)) {
    chr<-labels[k];v<-variants(chr,mc);maps[[chr]]<-v;markers<-c(markers,v$variant_id)
    a<-outer(seq_along(founders),seq_len(mc),function(i,j)(i+j+j%/%7L+k)%%2L)
    b<-outer(seq_along(founders),seq_len(mc),function(i,j)(i*3L+j%/%3L+k)%%2L)
    storage.mode(a)<-storage.mode(b)<-"raw";dimnames(a)<-dimnames(b)<-list(founders,v$variant_id)
    raw[[chr]]<-list(h1=a,h2=b)
    h1<-gsim:::.gsim_packed_pack(a);h2<-gsim:::.gsim_packed_pack(b)
    gsim:::.gsim_hap_dataset_append(hap,chr,h1,h2,v)
    d<-gsim:::.gsim_pedigree_genotypes_packed_chromosome(ped,list(h1=h1,h2=h2),rep(chr,mc),
      v$genetic_position_cm/100,4404,return_genotypes=FALSE,return_crossovers=FALSE)
    gsim:::.gsim_plink_dataset_append(bed,chr,d$h1,d$h2,v)
    close_pair(d);close_pair(list(h1=h1,h2=h2))
  }
  gsim:::.gsim_hap_dataset_finalize(hap);gsim:::.gsim_plink_dataset_finalize(bed)
  active<-unique(as.integer(round(seq(1,length(markers),length.out=round(.1*length(markers))))))
  effects<-matrix(0,length(markers),q,dimnames=list(markers,paste0("trait",1:q)))
  for(t in 1:q)effects[active,t]<-sin(active*(t+1))/100
  state<-gsim_trait_state(effects,center=1)
  dense<-effects;for(t in 1:q)dense[,t]<-sin(seq_along(markers)*(t+1))/100
  config<-list(animals=n,founders=length(founders),chromosomes=length(labels),markers=length(markers),
    traits=q,active_markers=length(active),generations=5L,seed=4401L,meiosis_seed=4404L,founder_batch=256L,
    staging_cap_bytes=2147483648,thread_setting=1L,qualification="Synthetic packed phases; stage timing, not HAPNEST/biological calibration")
  saveRDS(list(config=config,pedigree=ped,raw=raw,maps=maps,state=state,dense_state=gsim_trait_state(dense,center=1)),file.path(root,"fixture.rds"),compress=FALSE)
  dput(config,file.path(root,"settings.R"));cat("prepared fixture\n");quit(status=0)
}
stopifnot(length(args)==5L);out<-args[4];stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
x<-readRDS(file.path(root,"fixture.rds"));labels<-names(x$raw);ids<-as.character(x$pedigree$canonical_order)
founder_ids<-rownames(x$raw[[1]]$h1);m<-ncol(x$raw[[1]]$h1)
packed<-lapply(x$raw,function(z)list(h1=gsim:::.gsim_packed_pack(z$h1),h2=gsim:::.gsim_packed_pack(z$h2)))
samples<-gsim:::.gsim_plink_pedigree_metadata(x$pedigree)
times<-list()
clock<-function(name,expr) {
  cat("BEGIN",name,"\n");flush.console();before<-proc.time();value<-force(expr);cost<-proc.time()-before
  times[[length(times)+1L]]<<-data.frame(label=args[5],stage=name,elapsed=unname(cost["elapsed"]),
    user=unname(cost["user.self"]),system=unname(cost["sys.self"]))
  cat("END",name,unname(cost["elapsed"]),"seconds\n");flush.console();value
}
invisible(gc())
# Serialize full packed outputs outside timed kernel calls, for byte parity.
sink<-gsim:::.gsim_hap_dataset_create(file.path(out,"pedigree"),samples)
for(chr in labels) {
  d<-clock(paste0("pedigree_",chr),gsim:::.gsim_pedigree_genotypes_packed_chromosome(x$pedigree,packed[[chr]],rep(chr,m),
    x$maps[[chr]]$genetic_position_cm/100,4404,return_genotypes=FALSE,return_crossovers=FALSE))
  gsim:::.gsim_hap_dataset_append(sink,chr,d$h1,d$h2,x$maps[[chr]]);close_pair(d)
}
invisible(gsim:::.gsim_hap_dataset_finalize(sink))
invisible(gc())
G<-clock("genetic_sparse",gsim_genetic_values(file.path(root,"population"),x$state,ids=ids))
saveRDS(G,file.path(out,"genetic_sparse.rds"),compress=FALSE);rm(G)
invisible(gc())
G<-clock("genetic_dense_control",gsim_genetic_values(file.path(root,"population"),x$dense_state,ids=ids))
saveRDS(G,file.path(out,"genetic_dense.rds"),compress=FALSE);rm(G)
# Prepare all packed founder batches outside the write timing.
batches<-lapply(x$raw,function(z)lapply(seq.int(1L,length(founder_ids),by=x$config$founder_batch),function(first){
  take<-first:min(length(founder_ids),first+x$config$founder_batch-1L)
  list(offset=first-1L,h1=gsim:::.gsim_packed_pack(z$h1[take,,drop=FALSE]),h2=gsim:::.gsim_packed_pack(z$h2[take,,drop=FALSE]))
}))
write_hap<-function(prefix) {
  dest<-gsim:::.gsim_hap_dataset_create(prefix,gsim:::.gsim_plink_sample_metadata(founder_ids))
  for(chr in labels) {
    gsim:::.gsim_hap_dataset_begin_chromosome(dest,chr,x$maps[[chr]])
    for(batch in batches[[chr]])gsim:::.gsim_hap_dataset_write_batch(dest,batch$h1,batch$h2,batch$offset)
  }
  gsim:::.gsim_hap_dataset_finalize(dest)
}
invisible(gc())
# Old code ignores this variable; new code admits only the actual chromosome payload.
Sys.setenv(GSIM_HAP_STAGING_BYTES="2147483648")
manifest<-clock("hap_write",write_hap(file.path(out,"founder_write")))
saveRDS(manifest,file.path(out,"hap_write_manifest.rds"),compress=FALSE)
Sys.unsetenv("GSIM_HAP_STAGING_BYTES")
invisible(gc())
# Time validation/open and loading. Verification serialization is outside timings.
reader<-clock("hap_open",gsim:::.gsim_hap_dataset_open(file.path(root,"founders")))
verify<-gsim:::.gsim_hap_dataset_create(file.path(out,"founder_read"),gsim:::.gsim_plink_sample_metadata(founder_ids))
for(chr in labels) {
  d<-clock(paste0("hap_load_",chr),gsim:::.gsim_hap_dataset_load_chromosome(reader,chr))
  gsim:::.gsim_hap_dataset_append(verify,chr,d$h1,d$h2,x$maps[[chr]]);close_pair(d)
}
gsim:::.gsim_hap_dataset_close(reader);invisible(gsim:::.gsim_hap_dataset_finalize(verify))
for(z in packed)close_pair(z);for(z in batches)for(batch in z)close_pair(batch)
write.csv(do.call(rbind,times),file.path(out,"timings.csv"),row.names=FALSE)
saveRDS(list(config=x$config,library=lib,R=R.version.string,platform=R.version$platform,
  thread_environment=Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"))),file.path(out,"runtime.rds"),compress=FALSE)
cat("WORKER_COMPLETE",args[5],"\n")