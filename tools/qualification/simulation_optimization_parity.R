args<-commandArgs(TRUE)
.libPaths(c(args[1],.libPaths()));library(gsim,lib.loc=args[1])
write_lf<-function(lines,path){f<-file(path,"wb");on.exit(close(f));writeLines(lines,f,useBytes=TRUE)}
root<-tempfile("gsim-native-parity-");dir.create(root)
n<-130L;m<-257L;ids<-paste0("a",seq_len(n));founders<-c(seq_len(65L),130L)
sire<-dam<-rep("0",n)
for(i in 66:129){sire[i]<-ids[i-1];dam[i]<-ids[1L+i%%63L]}
write_lf(paste("f",ids,sire,dam,"0","-9",sep="\t"),file.path(root,"p.fam"))
markers<-paste0("m",seq_len(m));cm<-floor(seq(0,64,length.out=m))*100/32
write_lf(paste("01",markers,cm,seq_len(m),"G","A",sep="\t"),file.path(root,"v.bim"))
phase<-function(i,k)paste((i*k+seq_len(m)+seq_len(m)%/%k)%%2L,collapse="")
write_lf(vapply(rev(founders),function(i)paste(ids[i],phase(i,3L),phase(i,5L)),character(1)),file.path(root,"f.txt"))
for(mode in c("sparse","zero")) {
    effects<-matrix(0,m,2)
    if(mode=="sparse"){effects[seq(10,m,10),1]<-.2;effects[seq(7,m,13),2]<--.3}
    write_lf(paste(markers,effects[,1],effects[,2]),file.path(root,"e.txt"))
    recipe<-list(schema="gsim.simulation/v1",inputs=list(pedigree="p.fam",variants="v.bim",founders="f.txt",effects="e.txt"),traits=c("t1","t2"),seed=4401,genotyped=100,phenotyped=97)
    gsim_simulate(recipe,file.path(root,paste0(mode,"-r")),base_directory=root)
    qp<-function(name)encodeString(normalizePath(file.path(root,name),winslash="/"),quote='"')
    wire<-c("GSIM_SIMULATION 1",paste("pedigree",qp("p.fam")),paste("variants",qp("v.bim")),paste("founders",qp("f.txt")),paste("effects",qp("e.txt")),'traits "t1 t2"','seed "4401"','genotyped "100"','phenotyped "97"')
    write_lf(wire,file.path(root,"wire.txt"))
    for(i in 2:3) {
        out<-file.path(root,paste0(mode,"-",if(i==2)"new" else "baseline"))
        stopifnot(system2(args[i],c("--wire",shQuote(file.path(root,"wire.txt")),shQuote(out)))==0)
        reference<-file.path(root,paste0(mode,"-r"));files<-list.files(reference)
        stopifnot(identical(files,list.files(out)))
        for(name in files)stopifnot(identical(readBin(file.path(reference,name),"raw",n=1e6),readBin(file.path(out,name),"raw",n=1e6)))
    }
}
cat("standalone/R/pre-change baseline: sparse and all-zero 130-animal recipes all-file byte parity passed\n")