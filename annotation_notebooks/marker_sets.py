# marker_sets.py

MARKER_SETS = {
    "PBMC":{
        "Basophil": ["Cd200r3", "Fcer1a", "Ms4a2"],
        "Dendritic_cell": ["Bst2", "Klk1", "Tcf4"],
        "Lymphoid": ["Bcl11a", "Cd19", "Ikzf1", "Ikzf3", "Ms4a1", "Pax5"],
        "Macrophage": ["C1qa"],
        "Monocyte": ["Cd14", "Cd44", "Fcgr3", "Ly6c1", "Ly6c2", "Lyz2"],
        "Neutrophil": ["S100a8", "S100a9"],
        "NK_cell": ["Prf1", "Gzma", "Il18rap", "Nkg7"],
        "RBC": ["Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt"],
        "T_cell": ["Cd4", "Cd8a", "Foxp3"]
    },

    "Liver": {
        "Hepatocyte": ["Alb","Arg1","Cyp2f2"],
        "LSEC": ['Lyve1','Flt4', 'Stab2'],
        "Midlobular_vascular_endothelial": ['Oit3'],
        "Fibroblast": ["Dcn","Pdgfra"],
        "Kupffer": ['C1qa','Cd163','Adgre1','Axl','Clec4f'],
        "Cholangiocyte": ["Epcam","Spp1","Sox9"],
        "T_cell": ['Il7r','Themis'],
        "Hepatic_stellate_cell": ['Lrat','Des','Acta2','Rbp1'],
        "Periportal_vascular_endothelial": ['Dll4','Efnb2','Ltbp4'],
        "B_cell": ['Pax5','Bcl11a'],
        "Cycling": ["Top2a","Mki67"],
        "Vascular_endothelial": ['Vwf'],
        "Pericentral_vascular_endothelial": ['Rspo3','Wnt2','Wnt9b'],
        "Stromal": ["Igfbp5"],
        "Macrophage": ["F13a1","Csf1r","Cd86"],
        "Dendritic": ['Irf8','Clec9a','Siglech'],
    },

     "Kidney": {

        "Proximal tubule": ["Lrp2","Cubn","Slc13a1"],
        "Thick ascending limb": ["Umod","Esrrb","Casr"],
        "Endothelial": ["Flt1","Pecam1","Kdr"],
        "Fibroblast": ["C7","Fbln5","Frem1","Pdgfra"],
        "Principal cell": ["Aqp2", "Aqp3"],
        "Collecting duct": ["Fxyd4"],
        "Distal convoluted tubule": ["Slc12a3", "Fgf13", "Lhx1", "Trpm6"],
        "Podocyte": ["Wt1","Nphs1", "Nphs2"],
        "Connecting tubule": ["Hsd11b2", "Calb1","Kitl"],
        "Intercalated cell": ["Atp6v0d2"],
        "Intercalated cell type B": ["Slc4a9", "Slc26a4"],
        "Immune": ["Ptprc","Cd74","Adgre1"],
        "Intercalated cell type A": ["Slc4a1", "Kit", "Aqp6","Clnk"],

        "Smooth muscle": ["Myh11", "Acta2"],

        "Thin limb": ["Aqp1","Bst1"],
        "Ascending thin limb LOH": ["Epha7"],
        "Descending thin limb LOH": ["Cdh13","Fst"],
        "Ncam1": ["Ncam1"],
        "Myofibroblast": ["Col16a1","Gli2","Smoc2"],
        "Megf11": ["Megf11"],
        "Adipocyte": ["Adipoq", "Pnpla2"], 
    },

    "Heart": {
        "Fibroblast": ["Dcn","Pdgfra","Bnc2","Col3a1"],
        "Cardiomyocyte": ["Ryr2","Tnnt2","Mybpc3","Myh7","Gata4","Mef2d"],
        "Endothelial": ["Flt1","Pecam1","Kdr"],
        "Pericyte": ["Pdgfrb","P2ry14"],
        "Macrophage": ["F13a1","Adgre1"],
        "Cardiomyocyte_atrial": ['Myl7','Myl4','Nppa'],
        "Epicardial": ["Wt1","Aldh1a2"],
        "Smooth_muscle1": ["Myh11","Mylk","Acta2"],
        "Smooth_muscle2": ["Eln","Tagln"],
        "Endocardial": ["Sox17"],
        "Lymphatic_endothelial": ["Prox1","Flt4","Lyve1"],
        "Adipocyte": ["Adipoq","Pparg"],
        "B_cell": ["Ikzf1","Bcl11a"],
        #"Schwann1": ["Mpz", "Pmp22", "Prx"], # myelinating
        "Schwann2": ["Scn7a","Ncam1","Slc35f1"], # non-myelinating
        "T_cell": ["Themis","Il7r"],
        "Cycling": ["Top2a","Mki67"],
        "Epithelial": ["Cdh1","Klf5"],
        "Liver": ["Alb"],
        "Brain": ["Snap25","Slc17a7"],
    },

     "Male_Gonads": {
        "Spermatogonia":["Tex15","Dmrt1","Morc1","Dazl","Sycp3"],
        "Spermatocyte":["Tex14","Sycp1","Sycp2","Spata16","Ybx2","Piwil1"],
        "Round_spermatid":["Acrv1","Spaca3","Spaca4"],
        "Elongating_spermatid":["Prm1","Prm2","Tnp1","Spata3","Tssk6"],
        "Spermatozoa": ['Tnp1','Tnp2','Prm2'],
        
        
        "Principal_cells": ["Spink8","Pax8"],
        "Efferent_duct": ["Vil1","Esr1"],
        "Initial_segment": ["Lcn9","Lcn8"],
        "Caput": ["Lcn2"],
        "Corpus": ["Defb23","Rnase9","Lcn5"],
        "Cauda":["Wfdc10","Ptgds","Serpine2"],
        "Leydig": ["Cyp17a1","Hsd17b11","Hsd3b6","Vcam1"],     
        "Sertoli": ["Kitl","Wt1","Sox9"],
        "Basal": ['Krt5','Cldn1','Ptgs1','Cd9'],
        "Clear": ["Atp6v1e1","Foxi1"],
        "Narrow": ["Car2"],
        
        
        "Stromal": ["Cd34","Col1a2","Gsn"],
        "Fibroblast": ["Dcn","Col4a4","Lama2"],
        "Endothelial": ["Flt1","Pecam1","Tek","Kdr"],
        "Macrophage": ["Adgre1","F13a1"],
        "Smooth_muscle": ["Myh11","Acta2","Myl9"],
        "Adipocyte": ["Adipoq","Pnpla2","Pparg"],
        "Unknown": ["Muc16","Gpm6a","Flrt2",
                    "Efemp1","Col3a1","Plxna4","Cdh11",
                    "Pkhd1l1","Igfbp5","C3","Il16"],
        "Other": ["Xist","Myh11","Myl9"]
               
    },


    "Female_Gonads": {
        "Granulosa": ['Inha','Serpine2','Slc18a2','Fshr', 'Nr5a2','Chst8','Fam78a'],
        "Theca": ['Cyp17a1','Aldh1a1','Cyp11a1','Srd5a1','Mgarp'],
        "Secretory_epithelial": ['Ovgp1'],
        "Stromal": ['Pdgfra','Cdh11'],
        "Ciliated_epithelial": ['Foxj1'],
        "Endothelial": ["Flt1","Pecam1","Tek","Kdr"],
        "Surface_epithelium": ['Upk1b','Upk3b','Ildr2'],
        "Luteal": ['Ptgfr','Star'],
        "Smooth_muscle": ["Myh11","Acta2","Myl9","Mfap5"],
        "Immune": ["Adgre1","F13a1"],
        "Lymphatic_endothelial": ['Flt4','Lyve1','Prox1'],
        "Pericyte": ["Pdgfrb","Cspg4","Des","Rgs5"],
        "Fibroblast": ["Dcn","Col15a1","Tnxb"], 
        "Adipocyte": ["Adipoq","Pnpla2"],
    },


     "Gastroc": {
        "Type2B_Myonuclei": ["Mybpc2","Actn3"],
        "Type2X_Myonuclei": ["Myh1"],
        "Type2A_Myonuclei": ["Myh2"],
        "FAP": ["Pdgfra","Cd34"],
        "Endothelial": ["Flt1","Pecam1","Kdr"],
        "MTJ": ["Col22a1"],
        "Smooth_muscle": ["Myh11","Acta2"],
        "Type1_Myonuclei": ["Myh7","Atp2a2"],
        "NMJ": ["Etv5","Chrne","Colq","Musk"],
        "Tenocyte": ["Dcn","Col1a1"],
        "Macrophage": ["F13a1","Adgre1"],
        "Satellite": ["Pax7","Msc"],
        "Schwann1": ["Mpz", "Pmp22", "Prx"], # myelinating
        "Fibroblast":["Bnc2","Col3a1"],
        "Adipocyte": ["Adipoq","Pparg"],
        "Schwann2": ["Scn7a","Slc35f1"], # non-myelinating
        "Lymphatic_endothelial": ["Prox1","Flt4","Lyve1"],
        "Brain": ["Snap25", "Slc17a7"],
        "Kidney": ["Lrp2", "Cubn"],
    },


    "CortexHippocampus": {
        "Endothelial": ["Flt1"],
        "Pericyte": ["Vtn"],
        "VLMC": ["Dcn",'Slc6a13','Ptgds'], 
        "ABC (type of VLMC)": ['Mgp','Slc47a1','Dapl1','Bnc2'],
        "OEC": ['Prss56'],
        "Epithelial":["Kl","Ttr","Clic6"],
        "Ependymal":["Tmem212","Dnah6"],
        "Microglia": ["Cx3cr1","Hexb","Inpp5d"],
        "Astrocyte": ["Gfap","Clu","Slc1a3"],
        "Neuron": ["Mir124a-1hg", "Snap25"],
        "Neuroblast":["Igfbpl1","Dlx2",'Cdca7','Top2a'],
        "Glutamatergic neuron": ["Slc17a7"],
        "Cajal-Retzius": ["Reln"],
        "GABAergic neuron": ["Gad1","Gad2",],
        "Medium spiny neuron" : ["Drd1","Drd2","Ppp1r1b","Adora2a"],
        "Lamp5 GABAergic": ["Lamp5"],
        "Vip GABAergic": ["Vip"],
        "Sst GABAergic": ["Sst"],
        "Pvalb GABAergic": ["Pvalb"],
        "Car3": ["Car3","Oprk1"],
        "OPC": ["Pdgfra","Cspg4"],
        "COP": ["C1ql1"],
        "MFOL": ["Mag","Mog","Mbp"],
        "MOL": ["Plp1"],
        "DG_early": ["Prox1"],
        "DG": ["Calb1"],
        "Heart": ["Ryr1","Gata4"],
        "Gastrocnemius": ["Myh4","Ttn"]
    },


    "Adrenal": {
        "Cortex_ZF": ["Cyp11b1","Nr5a1","Cyp11a1","Star"],
        "Endothelial": ["Tek","Flt1","Pecam1"],
        "Cortex_ZG": ["Cyp11b2","Dab2"],
        "Medulla": ["Chga","Th","Pnmt"],
        "Stromal": ["Pdgfra","Cyp1b1","Mgp"],
        "X_zone": ["Pik3c2g","Akr1c18","Runx2","Ar"],
        "Fibroblast":["Postn","Dcn","Col1a1","Col1a2"],
        "Adipocyte": ["Acsl1","Pparg","Adipoq","Pnpla2"],
        "Macrophage": ["F13a1","Csf1r","Cd86"],
        "Sox10": ["Sox10"],
        "Cycling": ["Top2a","Mki67"],
        "Circulating hepatoblast":["Alb","Ttr","Cyp2b9","Ces1c","Apoa2","Hal"],    
    },
    "DiencephalonPituitary": {
        "Endothelial": ["Flt1","Pecam1"],
        "Pericyte": ["Vtn"],
        "Fibroblast": ["Bnc2","Fbxl7"],
        "VLMC1": ["Dcn"],
        "VLMC2": ['Egfr','Tbx15','Rspo3','Slc26a7'],
        "Epithelial":["Kl","Ttr","Clic6"], # http://mousebrain.org/celltypes/CHOR.html
        "Ependymal":["Tmem212","Dnah6"],
        "Hypendymal":['Spp2','Sspo'], # http://mousebrain.org/celltypes/HYPEN.html
        "Microglia": ["Cx3cr1"],
        "Astrocyte": ["Slc1a2","Slc1a3"],
        "Excitatory neuron, thalamus": ["Synpo2","Prkcd","Ramp3","Ptpn3","Shox2"], 
        "Cholinergic neurons, habenula": ['Chat','Lrrc55','Tac2','Nwd2'],
        "Dopaminergic neuron, midbrain": ["Slc6a3","En1"], # http://mousebrain.org/celltypes/MBDOP2.html
        "GABAergic": ["Gad1","Gad2"],
        "ABC (type of VLMC)": ['Mgp','Slc47a1','Dapl1','Bnc2'],
        "OPC": ["Pdgfra"],
        "COP": ["C1ql1"],
        "MFOL": ["Mag","Mog"],
        "MOL": ["Plp1"],
        "Corticotrope": ["Crhr1","Tbx19"],
        "Gonadotrope": ["Cga","Fshb","Nr5a1"],
        "Lactotrope": ["Prl","Greb1","Agtr1a"],
        "Melanotrope": ["Oacyl","Pomc","Esm1"],
        "Tanycyte": ['Col23a1','Rax','Lhx2','Prdx6','Ptn'],
        "Pituitary_stem": ["Rbpms","Cyp2f2","Sox2","Aldh1a2"],
        "Somatotrope": ["Gh","Pappa2"],
        "Thyrotrope": ["Tshb","Dio2"],
        "Cycling": ["Top2a","Mki67"],
        "GABAergic Interneuron":["Gad1", "Gad2"],
        "Glutamatergic neuron": ["Slc17a6"],
        "Dopmanigergic neuron": ["Slc18a2", "Th"],
        "Cholinergic neruon":["Chat"],
        "Neuron": ["Mir124a-1hg","Snap25"]
    }

   
}
