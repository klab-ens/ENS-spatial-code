library(edgeR)
sets=list(
 BMP_antagonists='Grem1 Grem2 Nog Chrd Chrdl1 Chrdl2 Fst Bmper',
 BMP_response='Id1 Id2 Id3 Id4 Smad6 Smad7',
 interferon='Stat1 Stat2 Irf1 Irf7 Irf9 Isg15 Isg20 Ifit1 Ifit2 Ifit3 Ifitm1 Ifitm2 Ifitm3 Oas1a Oas2 Oasl1 Mx1 Mx2 Irgm1 Rsad2 Usp18 Ifi27l2a Ifi44 Ifi47 Gbp2 Gbp3 B2m Tap1 Psmb8 Psmb9',
 oxidative_defense='Nqo1 Hmox1 Sod1 Sod2 Sod3 Cat Gpx1 Gpx2 Gpx3 Gpx4 Gsr Gclc Gclm Txn1 Txnrd1 Prdx1 Prdx2 Prdx3 Prdx4 Prdx5 Prdx6 Mt1 Mt2',
 neuropeptides='Gal Cartpt Vip Tac1 Tac2 Nmu Penk Sst Calca Calcb Npy Grp Adcyap1 Crh Cck',
 synaptic_vesicle='Snap25 Stx1a Stx1b Stxbp1 Vamp1 Vamp2 Syt1 Syt2 Syp Syn1 Syn2 Rab3a Rab3b Cplx1 Cplx2 Unc13a Unc13b',
 contractile='Myh11 Actg2 Acta2 Tagln Cnn1 Smtn Cald1 Myl9 Mylk Myocd Des Tpm1 Tpm2',
 antimicrobial='Lyz1 Defa2 Defa21 Defa23 Defa24 Defa29 Mmp7 Ang4 Reg3b Reg3g Itln1',
 matrix='Col1a1 Col1a2 Col3a1 Col4a1 Col4a2 Col5a1 Col6a1 Col6a2 Col6a3 Col12a1 Fn1 Lum Sparc Fbn1 Bgn Mmp2 Mmp9 Timp1 Timp2',
 p53_damage='Trp53 Cdkn1a Mdm2 Gadd45a Gadd45b Bbc3 Pmaip1 Bax Ddb2 Sesn1 Ei24 Ccng1 Phlda3 Trp53inp1',
 proliferation='Mki67 Pcna Top2a Cdk1 Ccnb1 Ccnb2 Ccna2 Mcm2 Mcm3 Mcm4 Mcm5 Mcm6 Mcm7 Birc5 Ube2c Cenpf',
 glial='Sox10 Plp1 Gfap S100b Erbb3 Fabp7 Mpz Gja1 Slc1a3',
 epithelial='Epcam Krt8 Krt18 Krt19 Krt20 Vill Vil1 Alpi Fabp1 Fabp2 Rbp2 Slc5a1 Apoa1 Apoa4'
)
sets=strsplit(unlist(sets),' ')
