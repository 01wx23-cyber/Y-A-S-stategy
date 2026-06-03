library(KEGGREST)
library(dplyr)
library(vegan)
library(lme4)
library(lmerTest)
library(multcomp)
library(ggplot2)
library(doBy)
library(ggsci)
library(tibble)
library(reshape2)
library(FSA)
library(rcompanion)


#####Y-strategy#####
####Adoptosis#####
query <- keggGet('ko04210 ')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])  

query[[1]]$MODULE  

adoptosis_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  adoptosis_ko <- c(adoptosis_ko, ko)
}

adoptosis_kegg <- kegg[which(rownames(kegg)%in%adoptosis_ko),]  #一共112个adoptosis相关基因，鉴定到8个

####Arginine biosynthesis#####
query <- keggGet('ko00220 ')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])  

query[[1]]$MODULE 

arg_bio_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  arg_bio_ko <- c(arg_bio_ko, ko)
}

arg_bio_kegg <- kegg[which(rownames(kegg)%in%arg_bio_ko),]  

####Biofilm formation - Escherichia coli#####
query <- keggGet('ko02026 ')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])  

query[[1]]$MODULE 


bf_ec_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bf_ec_ko <- c(bf_ec_ko, ko)
}

bf_ec_kegg <- kegg[which(rownames(kegg)%in%bf_ec_ko),] 

####Biofilm formation - Pseudomonas aeruginosa#####
query <- keggGet('ko02025')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])  

query[[1]]$MODULE


bf_pa_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bf_pa_ko <- c(bf_pa_ko, ko)
}

bf_pa_kegg <- kegg[which(rownames(kegg)%in%bf_pa_ko),]  

####Biofilm formation - Vibrio cholerae#####
query <- keggGet('ko05111')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1]) 

query[[1]]$MODULE  


bf_vc_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bf_vc_ko <- c(bf_vc_ko, ko)
}

bf_vc_kegg <- kegg[which(rownames(kegg)%in%bf_vc_ko),]  

####Biosynthesis of amino acids#####
query <- keggGet('ko01230')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

baa_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  baa_ko <- c(baa_ko, ko)
}

baa_kegg <- kegg[which(rownames(kegg)%in%baa_ko),]  

####Biosynthesis of unsaturated fatty acids#####
query <- keggGet('ko01040')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])  

query[[1]]$MODULE  #相关模块

##kegg表
bufa_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bufa_ko <- c(bufa_ko, ko)
}

bufa_kegg <- kegg[which(rownames(kegg)%in%bufa_ko),] 

####Carbon fixation pathways in prokaryotes#####
query <- keggGet('ko00720')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1]) 
query[[1]]$MODULE

cfpp_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  cfpp_ko <- c(cfpp_ko, ko)
}

cfpp_kegg <- kegg[which(rownames(kegg)%in%cfpp_ko),]

####Cell cycle#####
query <- keggGet('ko04110')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

##kegg表
cellcycle_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  cellcycle_ko <- c(cellcycle_ko, ko)
}

cellcycle_kegg <- kegg[which(rownames(kegg)%in%cellcycle_ko),]

####Cell cycle - Caulobacter#####
query <- keggGet('ko04112')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

cellcycle_c_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  cellcycle_c_ko <- c(cellcycle_c_ko, ko)
}

cellcycle_c_kegg <- kegg[which(rownames(kegg)%in%cellcycle_c_ko),]
####Cell cycle - yeast#####
query <- keggGet('ko04111')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

cellcycle_y_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  cellcycle_y_ko <- c(cellcycle_y_ko, ko)
}

cellcycle_y_kegg <- kegg[which(rownames(kegg)%in%cellcycle_y_ko),]
####Citrate cycle (TCA cycle)#####
query <- keggGet('ko00020')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

##kegg表
tca_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  tca_ko <- c(tca_ko, ko)
}

tca_kegg <- kegg[which(rownames(kegg)%in%tca_ko),]


####DNA replication#####
query <- keggGet('ko03030')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

dnar_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  dnar_ko <- c(dnar_ko, ko)
}

dnar_kegg <- kegg[which(rownames(kegg)%in%dnar_ko),]
####Fatty acid biosynthesis#####
query <- keggGet('ko00061')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

fab_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  fab_ko <- c(fab_ko, ko)
}

fab_kegg <- kegg[which(rownames(kegg)%in%fab_ko),]

####Glycolysis / Gluconeogenesis#####
query <- keggGet('ko00010')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

gg_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  gg_ko <- c(gg_ko, ko)
}

gg_kegg <- kegg[which(rownames(kegg)%in%gg_ko),]

####Lysine biosynthesis#####
query <- keggGet('ko00300')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE 

lb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  lb_ko <- c(lb_ko, ko)
}

lb_kegg <- kegg[which(rownames(kegg)%in%lb_ko),]
####One carbon pool by folate#####
query <- keggGet('ko00670')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

ocpf_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  ocpf_ko <- c(ocpf_ko, ko)
}

ocpf_kegg <- kegg[which(rownames(kegg)%in%ocpf_ko),]

####Pentose and glucuronate interconversions#####
query <- keggGet('ko00040')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pgi_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pgi_ko <- c(pgi_ko, ko)
}

pgi_kegg <- kegg[which(rownames(kegg)%in%pgi_ko),]

####Pentose phosphate pathway#####
query <- keggGet('ko00030')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

ppp_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  ppp_ko <- c(ppp_ko, ko)
}

ppp_kegg <- kegg[which(rownames(kegg)%in%ppp_ko),]

####Phenylalanine, tyrosine and tryptophan biosynthesis#####
query <- keggGet('ko00400')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pttb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pttb_ko <- c(pttb_ko, ko)
}

pttb_kegg <- kegg[which(rownames(kegg)%in%pttb_ko),]

####Purine metabolism#####
query <- keggGet('ko00230')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pm_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pm_ko <- c(pm_ko, ko)
}

pm_kegg <- kegg[which(rownames(kegg)%in%pm_ko),]

####Pyrimidine metabolism#####
query <- keggGet('ko00240')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pym_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pym_ko <- c(pym_ko, ko)
}

pym_kegg <- kegg[which(rownames(kegg)%in%pym_ko),]

####Pyruvate metabolism#####
query <- keggGet('ko00620')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pyrum_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pyrum_ko <- c(pyrum_ko, ko)
}

pyrum_kegg <- kegg[which(rownames(kegg)%in%pyrum_ko),]

####Ribosome#####
query <- keggGet('ko03010')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

rib_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  rib_ko <- c(rib_ko, ko)
}

rib_kegg <- kegg[which(rownames(kegg)%in%rib_ko),]

####Valine, leucine and isoleucine biosynthesis#####
query <- keggGet('ko00290')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

vlib_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  vlib_ko <- c(vlib_ko, ko)
}

vlib_kegg <- kegg[which(rownames(kegg)%in%vlib_ko),]

#####A-strategy#####
####ABC transporters####
query <- keggGet('ko02010')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

abct_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  abct_ko <- c(abct_ko, ko)
}

abct_kegg <- kegg[which(rownames(kegg)%in%abct_ko),]

####Bacterial chemotaxis####
query <- keggGet('ko02030')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

bach_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bach_ko <- c(bach_ko, ko)
}

bach_kegg <- kegg[which(rownames(kegg)%in%bach_ko),]

####Bacterial secretion system####
query <- keggGet('ko03070')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

bss_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bss_ko <- c(bss_ko, ko)
}

bss_kegg <- kegg[which(rownames(kegg)%in%bss_ko),]

####Biotin metabolism####
query <- keggGet('ko00780')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

bm_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bm_ko <- c(bm_ko, ko)
}

bm_kegg <- kegg[which(rownames(kegg)%in%bm_ko),]

####cAMP signaling pathway####
query <- keggGet('ko04024')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

camp_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  camp_ko <- c(camp_ko, ko)
}

camp_kegg <- kegg[which(rownames(kegg)%in%camp_ko),]

####Flagellar assembly####
query <- keggGet('ko02040')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

fa_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  fa_ko <- c(fa_ko, ko)
}

fa_kegg <- kegg[which(rownames(kegg)%in%fa_ko),]

####Phosphotransferase system (PTS)####
query <- keggGet('ko02060')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pts_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pts_ko <- c(pts_ko, ko)
}

pts_kegg <- kegg[which(rownames(kegg)%in%pts_ko),]

####Regulation of actin cytoskeleton####
query <- keggGet('ko04810')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

rac_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  rac_ko <- c(rac_ko, ko)
}

rac_kegg <- kegg[which(rownames(kegg)%in%rac_ko),]

####RNA degradation####
query <- keggGet('ko03018')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

rnad_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  rnad_ko <- c(rnad_ko, ko)
}

rnad_kegg <- kegg[which(rownames(kegg)%in%rnad_ko),]

#####S-strategy####
####Acarbose and validamycin biosynthesis####
query <- keggGet('ko00525')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

avb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  avb_ko <- c(avb_ko, ko)
}

avb_kegg <- kegg[which(rownames(kegg)%in%avb_ko),]

####Amino sugar and nucleotide sugar metabolism####
query <- keggGet('ko00520')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

asnsm_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  asnsm_ko <- c(asnsm_ko, ko)
}

asnsm_kegg <- kegg[which(rownames(kegg)%in%asnsm_ko),]

####Ascorbate and aldarate metabolism####
query <- keggGet('ko00053')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

aam_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  aam_ko <- c(aam_ko, ko)
}

aam_kegg <- kegg[which(rownames(kegg)%in%aam_ko),]

####Base excision repair####
query <- keggGet('ko03410')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

ber_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  ber_ko <- c(ber_ko, ko)
}

ber_kegg <- kegg[which(rownames(kegg)%in%ber_ko),]

####Betalain biosynthesis####
query <- keggGet('ko00965')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE  #相关模块

beb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  beb_ko <- c(beb_ko, ko)
}

beb_kegg <- kegg[which(rownames(kegg)%in%beb_ko),]

####Biosynthesis of vancomycin group antibiotics####
query <- keggGet('ko01055')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

bvga_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  bvga_ko <- c(bvga_ko, ko)
}

bvga_kegg <- kegg[which(rownames(kegg)%in%bvga_ko),]

####Carbapenem biosynthesis####
query <- keggGet('ko00332')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

cb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  cb_ko <- c(cb_ko, ko)
}

cb_kegg <- kegg[which(rownames(kegg)%in%cb_ko),]

####Cutin, suberine and wax biosynthesis####
query <- keggGet('ko00073')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

cswb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  cswb_ko <- c(cswb_ko, ko)
}

cswb_kegg <- kegg[which(rownames(kegg)%in%cswb_ko),]

####Diterpenoid biosynthesis####
query <- keggGet('ko00904')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

db_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  db_ko <- c(db_ko, ko)
}

db_kegg <- kegg[which(rownames(kegg)%in%db_ko),]

####Flavone and flavonol biosynthesis####
query <- keggGet('ko00944')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

ffb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  ffb_ko <- c(ffb_ko, ko)
}

ffb_kegg <- kegg[which(rownames(kegg)%in%ffb_ko),]

####Flavonoid biosynthesis####
query <- keggGet('ko00941')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

fb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  fb_ko <- c(fb_ko, ko)
}

fb_kegg <- kegg[which(rownames(kegg)%in%fb_ko),]

####Folate biosynthesis####
query <- keggGet('ko00790')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

fob_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  fob_ko <- c(fob_ko, ko)
}

fob_kegg <- kegg[which(rownames(kegg)%in%fob_ko),]

####Glucosinolate biosynthesis####
query <- keggGet('ko00966')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

##kegg表
gb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  gb_ko <- c(gb_ko, ko)
}

gb_kegg <- kegg[which(rownames(kegg)%in%gb_ko),]

####Homologous recombination####
query <- keggGet('ko03440')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE  #相关模块

hr_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  hr_ko <- c(hr_ko, ko)
}

hr_kegg <- kegg[which(rownames(kegg)%in%hr_ko),]

####Indole alkaloid biosynthesis####
query <- keggGet('ko00901')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

iab_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  iab_ko <- c(iab_ko, ko)
}

iab_kegg <- kegg[which(rownames(kegg)%in%iab_ko),]

####Isoflavonoid biosynthesis####
query <- keggGet('ko00943')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

ib_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  ib_ko <- c(ib_ko, ko)
}

ib_kegg <- kegg[which(rownames(kegg)%in%ib_ko),]

####Lipopolysaccharide biosynthesis####
query <- keggGet('ko00540')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

lbio_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  lbio_ko <- c(lbio_ko, ko)
}

lbio_kegg <- kegg[which(rownames(kegg)%in%lbio_ko),]

####Mismatch repair####
query <- keggGet('ko03430')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

mr_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  mr_ko <- c(mr_ko, ko)
}

mr_kegg <- kegg[which(rownames(kegg)%in%mr_ko),]

####Monoterpenoid biosynthesis####
query <- keggGet('ko00902')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

mb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  mb_ko <- c(mb_ko, ko)
}

mb_kegg <- kegg[which(rownames(kegg)%in%mb_ko),]

####Nonribosomal peptide structures####
query <- keggGet('ko01054')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

nps_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  nps_ko <- c(nps_ko, ko)
}

nps_kegg <- kegg[which(rownames(kegg)%in%nps_ko),]

####Nucleotide excision repair####
query <- keggGet('ko03420')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

ner_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  ner_ko <- c(ner_ko, ko)
}

ner_kegg <- kegg[which(rownames(kegg)%in%ner_ko),]

####Pantothenate and CoA biosynthesis####
query <- keggGet('ko00770')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])
query[[1]]$MODULE
pcb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pcb_ko <- c(pcb_ko, ko)
}

pcb_kegg <- kegg[which(rownames(kegg)%in%pcb_ko),]

####Peptidoglycan biosynthesis####
query <- keggGet('ko00550')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pb_ko <- c(pb_ko, ko)
}

pb_kegg <- kegg[which(rownames(kegg)%in%pb_ko),]

####Porphyrin and chlorophyll metabolism####
query <- keggGet('ko00860')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

pcm_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pcm_ko <- c(pcm_ko, ko)
}

pcm_kegg <- kegg[which(rownames(kegg)%in%pcm_ko),]

####Proteasome####
query <- keggGet('ko03050')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE  #相关模块

pro_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  pro_ko <- c(pro_ko, ko)
}

pro_kegg <- kegg[which(rownames(kegg)%in%pro_ko),]

####Tetracycline biosynthesis####
query <- keggGet('ko00253')
query[[1]]$ORTHOLOGY  
length(query[[1]]$ORTHOLOGY)
names(query[[1]]$ORTHOLOGY[1])

query[[1]]$MODULE

tb_ko <- c()
for (i in 1:length(unique(names(query[[1]]$ORTHOLOGY)))) {
  ko <- names(query[[1]]$ORTHOLOGY[i])
  tb_ko <- c(tb_ko, ko)
}

tb_kegg <- kegg[which(rownames(kegg)%in%tb_ko),]

#####abundance of stragegy####
#前期准备
y_strategy <- unique(rbind(adoptosis_kegg, arg_bio_kegg, bf_ec_kegg, bf_pa_kegg,
                           bf_vc_kegg, baa_kegg, bufa_kegg, cfpp_kegg, cellcycle_kegg,
                           cellcycle_c_kegg, cellcycle_y_kegg, tca_kegg, dnar_kegg,
                           fab_kegg, gg_kegg, lb_kegg, ocpf_kegg, pgi_kegg, ppp_kegg,
                           pttb_kegg, pm_kegg, pym_kegg, pyrum_kegg, rib_kegg, vlib_kegg))
rownames(y_strategy) <- paste0(rownames(y_strategy), "_y")
a_strategy <- unique(rbind(abct_kegg, bach_kegg, bss_kegg, bm_kegg, camp_kegg,
                           fa_kegg, pts_kegg, rac_kegg, rnad_kegg))
rownames(a_strategy) <- paste0(rownames(a_strategy), "_a")
s_strategy <- unique(rbind(avb_kegg, asnsm_kegg, aam_kegg, ber_kegg, beb_kegg,
                           bvga_kegg, cb_kegg, cswb_kegg, db_kegg, ffb_kegg,
                           fb_kegg, fob_kegg, gb_kegg, hr_kegg, iab_kegg, ib_kegg,
                           lbio_kegg, mr_kegg, mb_kegg, nps_kegg, ner_kegg, pcb_kegg,
                           pb_kegg, pcm_kegg, pro_kegg, tb_kegg))
rownames(s_strategy) <- paste0(rownames(s_strategy), "_s")
#合并表格并删除重复基因，将基因按优先级排列
library(dplyr)
library(purrr)
# 步骤1：将每个数据框转换为tibble，并提取行名前缀
process_df <- function(df, suffix) {
  df %>%
    as_tibble(rownames = "full_rowname") %>%  # 将行名转为列
    mutate(
      prefix = gsub(paste0("_", suffix, "$"), "", full_rowname),  # 提取前缀
      suffix_type = suffix  # 记录后缀类型
    )
}
# 处理三个表格
df_y_processed <- process_df(y_strategy, "y")
df_a_processed <- process_df(a_strategy, "a") 
df_s_processed <- process_df(s_strategy, "s")
# 步骤2：合并所有表格
combined <- bind_rows(df_y_processed, df_a_processed, df_s_processed)
# 步骤3：定义优先级并筛选
suffix_priority <- c("y", "a", "s")  # 优先级顺序
strategy <- combined %>%
  group_by(prefix) %>%  # 按行名前缀分组
  arrange(
    factor(combined$suffix_type, levels = suffix_priority)  # 按优先级排序
  ) %>%
  slice(1) %>%  # 取每组的第一条（即优先级最高的）
  ungroup() %>%
  #select(-suffix_type) %>%  # 移除辅助列
  column_to_rownames("full_rowname")  # 将完整行名恢复为行名
#标准化表格
library(dplyr)
library(tidyverse)
strategy_long <- strategy %>%
  pivot_longer(
    cols = -c(prefix, suffix_type),  # 除了KO和Strategy之外的所有列
    names_to = "rowname",       # 列名转为样本ID
    values_to = "Abundance"    # 值转为丰度列
  ) %>% 
  merge(group_asv2, by = c('rowname'))
#保留rowname求和
strategy_sample_sum_1 <- strategy_long %>%
  group_by(suffix_type, rowname) %>%
  summarise(Strategy_Abundance = sum(Abundance), .groups = 'drop')


####combined####
y_strategy_group <- rbind(adoptosis_kegg, arg_bio_kegg, bf_ec_kegg, bf_pa_kegg,
                          bf_vc_kegg, baa_kegg, bufa_kegg, cfpp_kegg, cellcycle_kegg,
                          cellcycle_c_kegg, cellcycle_y_kegg, tca_kegg, dnar_kegg,
                          fab_kegg, gg_kegg, lb_kegg, ocpf_kegg, pgi_kegg, ppp_kegg,
                          pttb_kegg, pm_kegg, pym_kegg, pyrum_kegg, rib_kegg, vlib_kegg)
pathway_sources <- c(
  rep("adoptosis", nrow(adoptosis_kegg)),
  rep("arg_bio", nrow(arg_bio_kegg)),
  rep("bf_ec", nrow(bf_ec_kegg)),
  rep("bf_pa", nrow(bf_pa_kegg)),
  rep("bf_vc", nrow(bf_vc_kegg)),
  rep("baa", nrow(baa_kegg)),
  rep("bufa", nrow(bufa_kegg)),
  rep("cfpp", nrow(cfpp_kegg)),
  rep("cellcycle", nrow(cellcycle_kegg)),
  rep("cellcycle_c", nrow(cellcycle_c_kegg)),
  rep("cellcycle_y", nrow(cellcycle_y_kegg)),
  rep("tca", nrow(tca_kegg)),
  rep("dnar", nrow(dnar_kegg)),
  rep("fab", nrow(fab_kegg)),
  rep("gg", nrow(gg_kegg)),
  rep("lb", nrow(lb_kegg)),
  rep("ocpf", nrow(ocpf_kegg)),
  rep("pgi", nrow(pgi_kegg)),
  rep("ppp", nrow(ppp_kegg)),
  rep("pttb", nrow(pttb_kegg)),
  rep("pm", nrow(pm_kegg)),
  rep("pym", nrow(pym_kegg)),
  rep("pyrum", nrow(pyrum_kegg)),
  rep("rib", nrow(rib_kegg)),
  rep("vlib", nrow(vlib_kegg))
)

y_strategy_group <- y_strategy_group %>%
  rownames_to_column(var = "RowID") %>%
  mutate(Pathway_Source = pathway_sources,
         New_RowID = paste(Pathway_Source, RowID, sep = "_"))
y_strategy_group <- y_strategy_group %>%
  mutate(strategy = "y")
#write.csv(y_strategy_group, 'y_strategy_group.csv')

a_strategy_group <- rbind(abct_kegg, bach_kegg, bss_kegg, bm_kegg, camp_kegg,
                          fa_kegg, pts_kegg, rac_kegg, rnad_kegg)
pathway_sources_a <- c(
  rep("abct", nrow(abct_kegg)),
  rep("bach", nrow(bach_kegg)),
  rep("bss", nrow(bss_kegg)),
  rep("bm", nrow(bm_kegg)),
  rep("camp", nrow(camp_kegg)),
  rep("fa", nrow(fa_kegg)),
  rep("pts", nrow(pts_kegg)),
  rep("rac", nrow(rac_kegg)),
  rep("rnad", nrow(rnad_kegg))
)

a_strategy_group <- a_strategy_group %>%
  rownames_to_column(var = "RowID") %>%
  mutate(Pathway_Source = pathway_sources_a,
         New_RowID = paste(Pathway_Source, RowID, sep = "_"))
a_strategy_group <- a_strategy_group %>%
  mutate(strategy = "a")

s_strategy_group <- rbind(avb_kegg, asnsm_kegg, aam_kegg, ber_kegg, beb_kegg,
                          bvga_kegg, cb_kegg, cswb_kegg, db_kegg, ffb_kegg,
                          fb_kegg, fob_kegg, gb_kegg, hr_kegg, iab_kegg, 
                          ib_kegg, lbio_kegg, mr_kegg, mb_kegg, nps_kegg, 
                          ner_kegg, pcb_kegg, pb_kegg, pcm_kegg, pro_kegg, 
                          tb_kegg)
pathway_sources_s <- c(
  rep("avb", nrow(avb_kegg)),
  rep("asnsm", nrow(asnsm_kegg)),
  rep("aam", nrow(aam_kegg)),
  rep("ber", nrow(ber_kegg)),
  rep("beb", nrow(beb_kegg)),
  rep("bvga", nrow(bvga_kegg)),
  rep("cb", nrow(cb_kegg)),
  rep("cswb", nrow(cswb_kegg)),
  rep("db", nrow(db_kegg)),
  rep("ffb", nrow(ffb_kegg)),
  rep("fb", nrow(fb_kegg)),
  rep("fob", nrow(fob_kegg)),
  rep("gb", nrow(gb_kegg)),
  rep("hr", nrow(hr_kegg)),
  rep("iab", nrow(iab_kegg)),
  rep("ib", nrow(ib_kegg)),
  rep("lbio", nrow(lbio_kegg)),
  rep("mr", nrow(mr_kegg)),
  rep("mb", nrow(mb_kegg)),
  rep("nps", nrow(nps_kegg)),
  rep("ner", nrow(ner_kegg)),
  rep("pcb", nrow(pcb_kegg)),
  rep("pb", nrow(pb_kegg)),
  rep("pcm", nrow(pcm_kegg)),
  rep("pro", nrow(pro_kegg)),
  rep("tb", nrow(tb_kegg))
)

s_strategy_group <- s_strategy_group %>%
  rownames_to_column(var = "RowID") %>%
  mutate(Pathway_Source = pathway_sources_s,
         New_RowID = paste(Pathway_Source, RowID, sep = "_"))
s_strategy_group <- s_strategy_group %>%
  mutate(strategy = "s")

strategy_group <- bind_rows(y_strategy_group, a_strategy_group, s_strategy_group)

#####abundance of stragegy####

y_strategy_1 <- rbind(adoptosis_kegg, arg_bio_kegg, bf_ec_kegg, bf_pa_kegg,
                      bf_vc_kegg, baa_kegg, bufa_kegg, cfpp_kegg, cellcycle_kegg,
                      cellcycle_c_kegg, cellcycle_y_kegg, tca_kegg, dnar_kegg,
                      fab_kegg, gg_kegg, lb_kegg, ocpf_kegg, pgi_kegg, ppp_kegg,
                      pttb_kegg, pm_kegg, pym_kegg, pyrum_kegg, rib_kegg, vlib_kegg)
rownames(y_strategy_1) <- paste0(rownames(y_strategy_1), "_y")
a_strategy_1 <- rbind(abct_kegg, bach_kegg, bss_kegg, bm_kegg, camp_kegg,
                      fa_kegg, pts_kegg, rac_kegg, rnad_kegg)
rownames(a_strategy_1) <- paste0(rownames(a_strategy_1), "_a")
s_strategy_1 <- rbind(avb_kegg, asnsm_kegg, aam_kegg, ber_kegg, beb_kegg,
                      bvga_kegg, cb_kegg, cswb_kegg, db_kegg, ffb_kegg,
                      fb_kegg, fob_kegg, gb_kegg, hr_kegg, iab_kegg, ib_kegg,
                      lbio_kegg, mr_kegg, mb_kegg, nps_kegg, ner_kegg, pcb_kegg,
                      pb_kegg, pcm_kegg, pro_kegg, tb_kegg)
rownames(s_strategy_1) <- paste0(rownames(s_strategy_1), "_s")

library(dplyr)
library(purrr)
process_df <- function(df, suffix) {
  df %>%
    as_tibble(rownames = "full_rowname") %>%
    mutate(
      prefix = gsub(paste0("_", suffix, "$"), "", full_rowname),
      suffix_type = suffix 
    )
}
df_y_processed_1 <- process_df(y_strategy_1, "y")
df_a_processed_1 <- process_df(a_strategy_1, "a") 
df_s_processed_1 <- process_df(s_strategy_1, "s")
combined_1 <- bind_rows(df_y_processed_1, df_a_processed_1, df_s_processed_1)

strategy_1 <- combined_1 %>%
  dplyr::select(-prefix) %>%
  column_to_rownames("full_rowname")
library(dplyr)
library(tidyverse)
strategy_long_1 <- strategy_1 %>%
  pivot_longer(
    cols = -c(suffix_type),  
    names_to = "rowname",   
    values_to = "Abundance" 
  ) %>% 
  merge(group_asv2, by = c('rowname'))

########
library(dplyr)

strategy_sample_1 <- strategy_long_1 %>%
  group_by(suffix_type, period, mode, chongfu) %>%
  summarise(Strategy_Abundance = sum(Abundance), .groups = 'drop')

strategy_normalized_mp_1 <- strategy_sample_1 %>%
  group_by(period, chongfu, mode) %>%
  mutate(
    Relative_Abundance = Strategy_Abundance / sum(Strategy_Abundance)
  ) %>%
  ungroup()

library(doBy)
se <- function(x) sd(x)/(length(x)^0.5)
ysa_stat_mp_1 <- summaryBy(Relative_Abundance~suffix_type + period + mode, 
                           data = strategy_normalized_mp_1,
                           FUN = c(max, mean, sd, se))


ysa_stat_mp_1$sig <- NA
total_combinations_1 <- length(unique(ysa_stat_mp_1$suffix_type)) * length(unique(ysa_stat_mp_1$mode))
current <- 0
for (i in unique(ysa_stat_mp_1$suffix_type)) {
  for (m in unique(ysa_stat_mp_1$mode)) {
    current <- current + 1
    cat(sprintf(current, total_combinations_1, i, m))
    
    aaa <- strategy_normalized_mp_1[which(strategy_normalized_mp_1$suffix_type == i & strategy_normalized_mp_1$mode == m), ]
    
    if (nrow(aaa) < 3) {
      cat(sprintf(nrow(aaa)))
      next
    }
    
    if (length(unique(aaa$period)) < 2) {
      cat(sprintf(length(unique(aaa$period))))
      next
    }
    
    period_counts <- table(aaa$period)
    if (any(period_counts < 2)) {
      cat(sprintf(paste(names(period_counts)[period_counts < 2], collapse = ", ")))
      next
    }
    
    tryCatch({
      fit <- aov(Relative_Abundance ~ period, data = aaa)
      tuk <- glht(fit, alternative = 'two.sided', linfct = mcp(period = 'Tukey')) 
      Tukey <- cld(tuk, level = 0.05, decreasing = TRUE)$mcletters$Letters
      for (p in names(Tukey)) {
        row_index <- which(
          ysa_stat_mp_1$suffix_type == i & 
            ysa_stat_mp_1$mode == m & 
            ysa_stat_mp_1$period == p
        )
        if (length(row_index) > 0) {
          ysa_stat_mp_1$sig[row_index] <- Tukey[p]
        }
      }
      
      cat(sprintf(length(Tukey)))
      
    }, error = function(e) {
      cat(sprintf(e$message))
    })
  }
}
ysa_stat_mp_1

strategy_mp_1 <- ggplot(ysa_stat_mp_1, aes(mode, Relative_Abundance.mean, fill = period)) +
  geom_col(position = position_dodge(), width = 0.8, color='black', size=.4) +
  geom_errorbar(aes(ymin = Relative_Abundance.mean - Relative_Abundance.se, 
                    ymax = Relative_Abundance.mean + Relative_Abundance.se), width = 0.25, 
                size = 0.3, position = position_dodge(0.9)) +
  geom_text(aes(y = Relative_Abundance.mean + Relative_Abundance.sd/500, label = sig), #显著性标记
            vjust = -.2, position = position_dodge(0.9), size=5) +
  labs(x = '', y = '') +
  facet_wrap(~suffix_type, scales = 'free_y') +
  theme_bw() + 
  theme(panel.border = element_rect(size = 1)) + 
  theme(strip.text = element_text(size = rel(1.1)), 
        strip.background = element_rect(size = 1.3)) + 
  theme(axis.ticks = element_line(size = rel(3))) + 
  theme(axis.text.x = element_text(size = rel(1.3), angle = 30, vjust = 1, hjust = .8),
        axis.text.y = element_text(size = rel(1.3))) +
  theme(axis.title.x = element_text(size = rel(1.3)),
        axis.title.y = element_text(size = rel(1.3))) + 
  scale_fill_manual(values = col) +
  theme(legend.position = 'none')

strategy_mp_1
ggsave('strategy_mp_1.pdf', strategy_mp_1, width = 6, height = 3)
