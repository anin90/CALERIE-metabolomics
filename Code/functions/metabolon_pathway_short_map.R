
# --------------------------------
# Super pathway short labels
# --------------------------------

metabolon_super_pathway_short_map <- c(
  "Amino Acid"                        = "Amino Acid",
  "Lipid"                             = "Lipid",
  "Carbohydrate"                      = "Carbohydrate",
  "Energy"                            = "Energy",
  "Nucleotide"                        = "Nucleotide",
  "Cofactors and Vitamins"            = "Cofactors & Vitamins",
  "Peptide"                           = "Peptide",
  "Xenobiotics"                       = "Xenobiotics",
  "Partially Characterized Molecules" = "Uncharacterized"
)

# --------------------------------
# Sub pathway short labels
# --------------------------------

metabolon_sub_pathway_short_map <- c(
  
  # ---- Amino Acid ----
  "Leucine, Isoleucine and Valine Metabolism"          = "BCAA",
  "Methionine, Cysteine, SAM and Taurine Metabolism"   = "Met/Cys/SAM/Taurine",
  "Glycine, Serine and Threonine Metabolism"            = "Gly/Ser/Thr",
  "Urea cycle; Arginine and Proline Metabolism"         = "Urea/Arg/Pro",
  "Tryptophan Metabolism"                              = "Tryptophan",
  "Phenylalanine Metabolism"                           = "Phenylalanine",
  "Tyrosine Metabolism"                                = "Tyrosine",
  "Histidine Metabolism"                               = "Histidine",
  "Lysine Metabolism"                                  = "Lysine",
  "Glutamate Metabolism"                               = "Glutamate",
  "Glutathione Metabolism"                             = "Glutathione",
  "Alanine and Aspartate Metabolism"                   = "Ala/Asp",
  "Polyamine Metabolism"                               = "Polyamine",
  "Gamma-glutamyl Amino Acid"                          = "Gamma-glutamyl AA",
  "Guanidino and Acetamido Metabolism"                 = "Guanidino/Acetamido",
  "Creatine Metabolism"                                = "Creatine",
  "Dipeptide"                                         = "Dipeptide",
  "Acetylated Peptides"                                = "Acetylated Peptides",
  
  # ---- Lipid: Acylcarnitines ----
  "Fatty Acid Metabolism (Acyl Carnitine, Short Chain)"          = "Acylcarnitine (SC)",
  "Fatty Acid Metabolism (Acyl Carnitine, Medium Chain)"         = "Acylcarnitine (MC)",
  "Fatty Acid Metabolism (Acyl Carnitine, Long Chain Saturated)" = "Acylcarnitine (LC Sat.)",
  "Fatty Acid Metabolism (Acyl Carnitine, Monounsaturated)"      = "Acylcarnitine (Monounsat.)",
  "Fatty Acid Metabolism (Acyl Carnitine, Polyunsaturated)"      = "Acylcarnitine (Polyunsat.)",
  "Fatty Acid Metabolism (Acyl Carnitine, Dicarboxylate)"        = "Acylcarnitine (Dicarboxylate)",
  "Fatty Acid Metabolism (Acyl Carnitine, Hydroxy)"              = "Acylcarnitine (Hydroxy)",
  "Carnitine Metabolism"                                         = "Carnitine",
  
  # ---- Lipid: Other FA conjugates ----
  "Fatty Acid Metabolism (Acyl Choline)"               = "Acyl Choline",
  "Fatty Acid Metabolism (Acyl Glycine)"               = "Acyl Glycine",
  "Fatty Acid Metabolism (Acyl Glutamine)"             = "Acyl Glutamine",
  "Fatty Acid Metabolism (also BCAA Metabolism)"       = "FA/BCAA",
  "Fatty Acid Synthesis"                               = "FA Synthesis",
  
  # ---- Lipid: Free fatty acids ----
  "Short Chain Fatty Acid"                             = "SC-FA",
  "Medium Chain Fatty Acid"                            = "MC-FA",
  "Long Chain Saturated Fatty Acid"                    = "LC-SFA",
  "Long Chain Monounsaturated Fatty Acid"              = "LC-MUFA",
  "Long Chain Polyunsaturated Fatty Acid (n3 and n6)"  = "LC-PUFA (n3/n6)",
  "Fatty Acid, Branched"                               = "Branched-chain FA",
  "Fatty Acid, Dicarboxylate"                          = "Dicarboxylate FA",
  "Fatty Acid, Monohydroxy"                            = "Monohydroxy FA",
  "Fatty Acid, Dihydroxy"                              = "Dihydroxy FA",
  "Fatty Acid, Amino"                                  = "Amino FA",
  "Eicosanoid"                                         = "Eicosanoid",
  
  # ---- Lipid: Bile acids ----
  "Primary Bile Acid Metabolism"                       = "Primary Bile Acids",
  "Secondary Bile Acid Metabolism"                     = "Secondary Bile Acids",
  
  # ---- Lipid: Steroids ----
  "Androgenic Steroids"                                = "Androgens",
  "Corticosteroids"                                    = "Corticosteroids",
  "Pregnenolone Steroids"                              = "Pregnenolone Steroids",
  "Progestin Steroids"                                 = "Progestins",
  "Sterol"                                             = "Sterols",
  "Mevalonate Metabolism"                              = "Mevalonate",
  
  # ---- Lipid: Complex lipids ----
  "Phospholipid Metabolism"                            = "Phospholipids",
  "Lysophospholipid"                                   = "Lysophospholipids",
  "Phosphatidylserine (PS)"                            = "Phosphatidylserine",
  "Sphingolipid Synthesis"                             = "Sphingolipids",
  "Sphingosines"                                       = "Sphingosines",
  "Ceramide PEs"                                       = "Ceramide PEs",
  "Glycerolipid Metabolism"                            = "Glycerolipids",
  "Endocannabinoid"                                    = "Endocannabinoids",
  "Hemoglobin and Porphyrin Metabolism"                = "Heme/Porphyrin",
  
  # ---- Carbohydrate ----
  "Glycolysis, Gluconeogenesis, and Pyruvate Metabolism" = "Glycolysis/Gluconeogenesis",
  "TCA Cycle"                                          = "TCA Cycle",
  "Ketone Bodies"                                      = "Ketone Bodies",
  "Pentose Metabolism"                                 = "Pentose",
  "Aminosugar Metabolism"                              = "Aminosugar",
  "Fructose, Mannose and Galactose Metabolism"         = "Fructose/Mannose/Galactose",
  "Glycogen Metabolism"                                = "Glycogen",
  "Inositol Metabolism"                                = "Inositol",
  
  # ---- Nucleotide ----
  "Purine Metabolism, Adenine containing"              = "Purine (Adenine)",
  "Purine Metabolism, Guanine containing"              = "Purine (Guanine)",
  "Purine Metabolism, (Hypo)Xanthine/Inosine containing" = "Purine (Xanthine/Inosine)",
  "Xanthine Metabolism"                                = "Xanthine",
  "Pyrimidine Metabolism, Uracil containing"           = "Pyrimidine (Uracil)",
  "Pyrimidine Metabolism, Cytidine containing"         = "Pyrimidine (Cytidine)",
  "Pyrimidine Metabolism, Thymine containing"          = "Pyrimidine (Thymine)",
  "Pyrimidine Metabolism, Orotate containing"          = "Pyrimidine (Orotate)",
  
  # ---- Cofactors and Vitamins ----
  "Nicotinate and Nicotinamide Metabolism"             = "Nicotinate/NAD+",
  "Ascorbate and Aldarate Metabolism"                  = "Ascorbate (Vit C)",
  "Tocopherol Metabolism"                              = "Tocopherol (Vit E)",
  "Vitamin A Metabolism"                               = "Vitamin A",
  "Vitamin B6 Metabolism"                              = "Vitamin B6",
  "Riboflavin Metabolism"                              = "Riboflavin (Vit B2)",
  "Pantothenate and CoA Metabolism"                    = "Pantothenate/CoA",
  
  # ---- Peptide ----
  "Gamma-glutamyl Amino Acid"                          = "Gamma-glutamyl AA",
  
  # ---- Xenobiotics ----
  "Food Component/Plant"                               = "Food/Plant Components",
  "Benzoate Metabolism"                                = "Benzoate",
  "Chemical"                                           = "Chemicals (unclassified)",
  "Drug - Topical Agents"                              = "Drug (Topical)",
  "Drug - Cardiovascular"                              = "Drug (Cardiovascular)",
  "Bacterial/Fungal"                                   = "Bacterial/Fungal",
  
  # ---- Other ----
  "Oxidative Phosphorylation"                          = "OxPhos",
  "Partially Characterized Molecules"                  = "Partially Characterized"
)