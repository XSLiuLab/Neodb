- Source_code is R Shiny code for Web server
- Model is the R and Python code to build Immuno-GNN model.
- Citation: Tao Wu and others, Neodb: a comprehensive neoantigen database and discovery platform for cancer immunotherapy, Database, Volume 2023, 2023, baad041, https://doi.org/10.1093/database/baad041
---
# Welcome to use Neodb!

## Introduction

Genetic instability is one of the hallmarks of cancer cell. Gene mutations caused by genetic instability during carcinogenesis may result in  the amino acid sequence changes which could produce peptides not found in normal cells. These peptides can activate the immune system and lead to the destory of cancer cells by immune cells. Because the "non-self" characteristic of neoantigen, it can be the ideal target for immunotherapy, such as peptide , mRNA or DNA vaccines encoding these peptides, or TCRT/CART therapy. Thus identify immunogenic neoantigens is the urgent need.

With the rapid development of neoantigen-based immunotherapies, the number of validated neoantigen has increased drastically over the past few years. But a comprehensive neoantigen database is still lacking. For example, IEDB collects a large amount of tumor antigen data, but most of them are tumor associated antigens (TAA) , which also express in normal tissue, and there are only 218 neoantigen peptides.

Thus, we searched the literature, manually corrected, and obtained the largest number of validated neoantigen data to date. In order to facilitate accessing by other researchers in the field, we built the Neodb database based on these manual collected data. In addition to these data, Neodb also contains:

* Tools module: web servers of tools for neoantigen prediction. These tools can be divided into three categories, antigen **binding** to HLA (IEDB tools, which contains ten different tools, NetMHCpan, MHCflurry, MHCnugget), antigen **processing** (TAP transport efficiency and proteasomal cleavage efficiency, NetChop and NetCTLpan) and **immunogenicity** prediction tools (IEDB tool, Seq2Neo-CNN, which is developed by our lab, DeepImmuno and PRIME2.0). Notably, this module support the input of MAF, VCF, TXT and multiple peptide file (**you can download the example file from the above button**).
* Driver-Neo module, which we use NetMHCpan to predict common driver mutations. User can search the candidate neoantigens for different driver mutations.
* Immuno-GNN module. We trained a graph neural networks based on the IEDB data, and validated on our Neodb neoantigen data. The result show that our Immuno-GNN performs better than existing models on the proportion of correctly identified neoantigens in the predicted top scoring peptides. User can use our model to predict immunogenicity score of their own pep-HLA pairs.

## Tutorial

In the Home page, you can click the corrsponding button into different modules of Neodb:

![](https://picgo-wutao.oss-cn-shanghai.aliyuncs.com/img/image-20220716225624501.png)

### Tools

In the **Tools** module, you can select HLA class (I or II), input file type (TXT, VCF, MAF, peptide file or peptide), the prediction method, the HLA allele, and the length you want to predict.

If you choose input peptide file, this file should have one peptide in a line, and must has a file extension with `.pep`; When you choose the peptide, you can input the peptide sequence in the bottom box, if there are multiple sequence, they should be separated by comma. 

When you set all parameters, you can click `Go` button to predict and `Download` to download results after prediction is completed.

### Driver search

Users can select a gene and then choose one animo acid change to see mutated peptide can aised, or can input amino acid change directly (selected amino acid changes are preferred unless user input is selected). There could be alternate transcripts associated with this Amino acid change, so we provide the possible transcripts that user can choose.

### Neodb 

Users can search the validated neoantigens by HLA, PMID or genes. Beside this, you can also search the sequence that similar to your input sequence:

![](https://picgo-wutao.oss-cn-shanghai.aliyuncs.com/img/image-20220716230606422.png)
### Immuno-GNN

Users can use the Immuno-GNN model to predict the immunogenicity score of peptides. Users can choose input peptide files (the same format as in Tools module) or type the sequence in the box directly (if there are multiple sequences, they should be separated by comma.)

## Update
The The Neodb is currently offline and undergoing migration. The data needed to build the database is available at https://zenodo.org/records/16892216
