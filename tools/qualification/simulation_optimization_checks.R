# Deterministic reference checks; no downloads, benchmark or shared installation.
# Rscript --vanilla tools/qualification/simulation_optimization_checks.R ISOLATED_LIBRARY
args<-commandArgs(TRUE)
stopifnot(length(args)==1L)
lib<-normalizePath(args[1],mustWork=TRUE)
.libPaths(c(lib,.libPaths()));library(gsim,lib.loc=lib)
stopifnot(normalizePath(find.package("gsim"))==normalizePath(file.path(lib,"gsim")))
set.seed(871);rng_before<-.Random.seed
n<-130L;m<-257L;ids<-paste0("a",seq_len(n));founder<-c(seq_len(65L),130L)
sire<-dam<-rep(NA_character_,n)
for(i in 66:129){sire[i]<-ids[i-1L];dam[i]<-ids[1L+i%%63L]}
tab<-data.frame(animal=ids,sire=sire,dam=dam,stringsAsFactors=FALSE)
ped<-structure(list(pedigree=tab[rev(seq_len(n)),],canonical_order=ids,external_order=rev(ids)),class="gsim_pedigree")
fids<-rev(ids[founder]);markers<-paste0("m",seq_len(m))
a<-outer(seq_along(fids),seq_len(m),function(i,j)(i+j+j%/%3L)%%2L)
b<-outer(seq_along(fids),seq_len(m),function(i,j)(i*3L+j%/%5L)%%2L)
dimnames(a)<-dimnames(b)<-list(fids,markers)
for(seed in c(0,4401,2^53-1))for(label in c("01","chrZ"))for(flat in c(FALSE,TRUE)) {
    positions<-if(flat)rep(0,m) else floor(seq(0,64,length.out=m))/32
    common<-list(pedigree=ped,founder_haplotypes=list(h1=a,h2=b),chromosome=rep(label,m),
        genetic_position=positions,seed=seed,return_genotypes=TRUE)
    fast<-do.call(gsim:::.gsim_pedigree_genotypes_packed_chromosome,c(common,list(return_crossovers=FALSE,batch_size=1L)))
    audit<-do.call(gsim:::.gsim_pedigree_genotypes_packed_chromosome,c(common,list(return_crossovers=TRUE,batch_size=67L)))
    raw<-do.call(gsim:::.gsim_pedigree_genotypes,c(common,list(return_crossovers=TRUE,batch_size=64L)))
    stopifnot(identical(fast$settings$pedigree_execution,"shared native chromosome driver"),
              identical(fast$memory$native_pedigree_index_bytes,24*130),
              identical(fast$memory$r_bulk_index_bytes,12*130))
    for(phase in c("h1","h2")) {
        stopifnot(identical(gsim:::.gsim_packed_unpack(fast[[phase]]),raw[[phase]]),
                  identical(gsim:::.gsim_packed_unpack(fast[[phase]]),gsim:::.gsim_packed_unpack(audit[[phase]])))
        gsim:::.gsim_packed_close(fast[[phase]]);gsim:::.gsim_packed_close(audit[[phase]])
    }
    stopifnot(identical(fast$genotypes,raw$genotypes),identical(audit$crossover_audit,raw$crossover_audit))
}
# Nonzero mutation continues through the established audit/mutation route.
mutated<-lapply(c(FALSE,TRUE),function(audit)do.call(gsim:::.gsim_pedigree_genotypes_packed_chromosome,
    c(common,list(return_crossovers=audit,mutation_rate=.01))))
for(phase in c("h1","h2")) {
    stopifnot(identical(gsim:::.gsim_packed_unpack(mutated[[1]][[phase]]),
                       gsim:::.gsim_packed_unpack(mutated[[2]][[phase]])))
    for(x in mutated)gsim:::.gsim_packed_close(x[[phase]])
}
for(parent in c("absent",ids[130])) {
    bad<-ped;bad$pedigree$sire[match(ids[66],bad$pedigree$animal)]<-parent
    invalid<-common;invalid$pedigree<-bad
    stopifnot(inherits(try(do.call(gsim:::.gsim_pedigree_genotypes_packed_chromosome,
        c(invalid,list(return_crossovers=FALSE))),silent=TRUE),"try-error"))
}
stopifnot(identical(.Random.seed,rng_before))
cat("native pedigree: 12 byte-oracle/audit/map/seed/batch cases passed\n")

root<-tempfile("gsim-zero-effects-");dir.create(root)
on.exit_cleanup<-function()unlink(root,recursive=TRUE)
n<-5L;m<-8L;ids<-paste0("s",seq_len(n));markers<-paste0("v",seq_len(m))
a<-outer(seq_len(n),seq_len(m),function(i,j)(i+j)%%2L)
b<-outer(seq_len(n),seq_len(m),function(i,j)(i+j%/%2L)%%2L)
dimnames(a)<-dimnames(b)<-list(ids,markers)
h1<-gsim:::.gsim_packed_pack(a);h2<-gsim:::.gsim_packed_pack(b)
path<-file.path(root,"panel.bed");sink<-gsim:::.gsim_bed_sink_create(path,ids)
gsim:::.gsim_bed_sink_append(sink,"1",h1,h2,markers);invisible(gsim:::.gsim_bed_sink_finalize(sink))
gsim:::.gsim_packed_close(h1);gsim:::.gsim_packed_close(h2)
# One missing call, in a marker with a trait-specific nonzero effect.
packed<-readBin(path,"raw",n=100)
packed[8]<-as.raw(bitwOr(bitwAnd(as.integer(packed[8]),252L),1L))
writeBin(packed,path)
rows<-c(5L,1L,3L);spec<-list(path,n,m,rows)
center<-seq(.1,.8,length.out=m);scale<-seq(.5,1.2,length.out=m);replacement<-rep(1,m)
effects<-matrix(0,m,3);effects[c(2L,5L,7L),]<-matrix(c(.2,-.1,.4,.5,.3,-.2,.9,-.6,.1),3,3)
effects[3,]<-c(0,.7,0)
call<-function(e=effects,cols=seq_len(m),file=spec,cent=center,sc=scale,rep=replacement,dominance=FALSE) {
    symbol<-get(if(dominance)"C_gsim_bed_dominance" else "C_gsim_bed_accumulate",asNamespace("gsim"))
    .Call(symbol,list(file),rep.int(1L,m),as.integer(cols),as.double(rep),as.double(cent),as.double(sc),e)
}
for(dominance in c(FALSE,TRUE)) {
    dosage<-(a+b)[rows,,drop=FALSE]
    if(dominance)dosage<-1*(dosage==1)
    dosage[which(rows==1L),3]<-replacement[3]
    expected<-matrix(0,length(rows),3)
    for(j in seq_len(m))for(t in 1:3)expected[,t]<-expected[,t]+(dosage[,j]-center[j])/scale[j]*effects[j,t]
    stopifnot(isTRUE(all.equal(call(dominance=dominance),expected,tolerance=1e-14)),
              identical(call(e=effects*0,dominance=dominance),matrix(0,length(rows),3)))
}
# Validation still applies to zero-effect markers and files.
stopifnot(inherits(try(call(e=effects*0,cols=c(99L,2:8)),silent=TRUE),"try-error"))
bad<-file.path(root,"bad.bed");writeBin(as.raw(rep(0,3+m*ceiling(n/4))),bad)
stopifnot(inherits(try(call(e=effects*0,file=list(bad,n,m,rows)),silent=TRUE),"try-error"))
stopifnot(all(is.nan(call(e=effects*0,cent=rep(-1e308,m),sc=rep(1e-320,m)))))
on.exit_cleanup()
cat("zero effects: additive/dominance dense references, all-zero, validation and overflow checks passed\n")