"""Explicit cluster review after inspecting RNA, source labels, and donor audits.
This file records human-readable judgments, not a per-cell classifier.
"""
from pathlib import Path
import os
import pandas as pd,json
O=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()/'pooled_JUND_author_Exc_20261117/exc_annotation_20261118'
sizes=pd.read_csv(O/'results/cluster_sizes_res0.3.tsv',sep='\t').set_index('cluster_id').N
types=['L2/3 IT','L4 IT','L5 IT','L6 IT','L6 IT Car3','L5 ET','L5/6 NP','L6 CT','L6b','Deep IT unresolved','Neuron/glial unresolved']
colors=['#E64B35','#4DBBD5','#00A087','#3C5488','#8491B4','#E6AB02','#91D1C2','#7E6148','#B09C85','#BDBDBD','#636363']
mapping={0:0,1:0,8:0,3:1,5:1,13:1,2:2,11:2,4:3,10:4,16:5,9:6,6:7,7:8,15:8,12:9,14:10}
supports={0:'CUX2;LINC00507;LAMP5;HPCAL1',1:'CUX2;LINC00507;COL5A2',8:'CUX2;LINC00507',3:'RORB;ESR1;COBLL1',5:'RORB;COL22A1;PLCH1',13:'RORB;COBLL1;LYPD6B',2:'RORB;TLL1;TRABD2A',11:'RORB;TLL1;SULF2;THEMIS',4:'THEMIS;C1QL3;GRIK3',10:'THEMIS;FGF10;POSTN;OLFML2B',16:'FEZF2;SCN4B;RNF152',9:'FEZF2;IL26;HTR2C;NXPH2',6:'FOXP2;FEZF2;ABO;SULF1',7:'CCN2;PCSK5;EFTUD1P1',15:'CCN2;PCSK5;AMOTL1',12:'RORB;THEMIS;GRIK3',14:'SNAP25;SLC17A7;MOG;PLP1;ST18;ZNF536'}
notes={
0:'HVS/HBCC superficial IT labels agree; Hodge superficial LINC00507/LAMP5 types and multi-gene upper-layer program support this assignment.',
1:'Upper-layer core retained despite some RORB expression; HVS/HBCC author labels support L2/3 IT. RORB alone does not redefine identity.',
8:'Predominantly HVS (98.6%); CUX2/LINC00507 core supports superficial IT. NFATC2/CRY1/ATF3-related state signals do not define a new subtype.',
3:'HVS L4 IT and HBCC EN_L3_5_IT_2; Hodge RORB ESR1. L4 is a taxonomy-related layer label, not a measured layer for every cell.',
5:'HVS L4 IT / HBCC EN_L3_5_IT_1; Hodge RORB COL22A1/FILIP1L. Multiple markers distinguish this graph branch from C3.',
13:'Mainly HVS; mostly L4 IT but includes L5 IT source labels. RORB/COBLL1 profile and the C3-like source branch support an L4 IT-like assignment with moderate confidence.',
2:'HVS L5 IT / HBCC EN_L3_5_IT_3; Hodge deeper RORB FOLH1B/SEMA3E types. Does not establish laminar position by itself.',
11:'HVS L5 IT but HBCC EN_L3_5_IT_2: source taxonomies differ in granularity. Hodge RORB TTC12/C1R and TLL1 support deeper IT; exact cross-taxonomy one-to-one identity is not claimed.',
4:'HVS L6 IT / HBCC EN_L6_IT_1; Hodge THEMIS C1QL3, coherent THEMIS-rich profile.',
10:'HVS L6 IT Car3 / HBCC EN_L6_IT_2; Hodge THEMIS CRABP1/FGF10/DCSTAMP. Car3 is the established taxonomy name; no human CAR3-single-gene rule was applied.',
16:'Rare cluster kept without a size threshold. HVS L5 ET / HBCC EN_L5_ET / Hodge FEZF2 SCN4B agree; FEZF2/SCN4B plus RNF152 profile supports ET-like identity. Axons were not measured.',
9:'HVS L5/6 NP / HBCC EN_L5_6_NP / Hodge FEZF2 IL26 agree. IL26/HTR2C/NXPH2 and FEZF2 support the transcriptomic class, not direct short-range connectivity.',
6:'HVS/HBCC CT labels and Hodge FEZF2 ABO agree. FOXP2 is also high in several IT clusters, so ABO/SULF1/FEZF2 and source context are considered jointly.',
7:'HVS/HBCC L6b labels; CCN2 recovered with CTGF alias and enriched in all three cohorts. PCSK5/EFTUD1P1 reinforce assignment.',
15:'Predominantly HVS (97.5%); its L6b label and Hodge EFTUD1P1 correspond. CCN2/PCSK5 support L6b; the small HBCC component is mainly CT-labelled, retained as an unresolved source-label discrepancy.',
12:'HVS includes L5 IT 65.2% and L6 IT 31.7%; HBCC has a similar mix. RORB and THEMIS coexist with state-associated genes. Retain deeper IT, exact subtype unresolved; no marker-threshold splitting.',
14:'Strong neuronal signal coexists with enriched MOG/PLP1/ST18/ZNF536. 28.6% co-detect neuronal/SLC17A7 and MOG/PLP1. Mixed RNA, ambient contamination and doublets remain competing explanations; no cells removed and no doublet identity asserted.'}
rows=[]
for display,(c,t) in enumerate(mapping.items()):
 conflict='No unresolved major-lineage conflict at cluster level; scattered non-neuronal RNA does not prove purity or contamination.'
 if c in [8,13,15]:conflict='Cohort-enriched cluster; finer separation may reflect expression state or platform effects.'
 if c==11:conflict='L4/L5-related source taxonomies do not align one-to-one.'
 if c==12:conflict='Mixed L5/L6 IT source and marker programs; subtype unresolved.'
 if c==14:conflict='Unresolved neuronal and oligodendroglial RNA signals; do not call confirmed doublets.'
 rows.append({'cluster_id':c,'n_cells':int(sizes[c]),'celltype_major':'Neuron' if c!=14 else 'Unknown/Uncertain','transmitter_class':'Glutamatergic' if c!=14 else 'Unresolved neuronal/glial mixture','celltype_subtype':types[t],'confidence_major':'High' if c!=14 else 'Low/Uncertain','confidence_transmitter':'High' if c!=14 else 'Low/Uncertain','confidence_subtype':'Moderate' if c not in [12,14] else 'Low/Uncertain','marker_support':supports[c],'annotation_conflict':conflict,'review_notes':notes[c],'display_order':display,'reviewer':'Codex computational evidence review','review_date':'2026-11-18','independent_validation':'not performed; source author labels were used for interpretation','rule_scope':'zmr-neuron-markers lineage/transmitter review; project-specific adult cortex subtype extension'})
pd.DataFrame(rows).to_csv(O/'results/cluster_annotation_review.tsv',sep='\t',index=False)
pd.DataFrame({'celltype_subtype':types,'colour':colors}).to_csv(O/'provenance/subtype_palette.tsv',sep='\t',index=False)
panels={'Neuron':['SNAP25','RBFOX3','SLC17A7'],'L2/3 IT':['CUX2','LINC00507'],'L4 IT':['RORB','COL22A1','ESR1'],'L5 IT':['TLL1','TRABD2A'],'L6 IT':['THEMIS','C1QL3'],'Car3':['FGF10','POSTN'],'L5 ET':['FEZF2','SCN4B','RNF152'],'NP':['IL26','HTR2C','NXPH2'],'CT':['FOXP2','ABO','SULF1'],'L6b':['CCN2','PCSK5'],'GABA':['GAD1','SLC32A1'],'Glial':['PLP1','MOG','SOX10']}
data_derived={'TLL1','TRABD2A','POSTN','RNF152','HTR2C','NXPH2','SULF1','PCSK5'}
mr=[]
for group,gs in panels.items():
 for g in gs:mr.append({'marker_group':group,'gene':g,'gene_rank':len(mr)+1,'role':'query-derived descriptive support; not independent validation' if g in data_derived else 'skill or cited human cortical contextual marker','source':'all_gene_cluster_evidence.tsv.gz / top20_descriptive_cluster_markers.tsv' if g in data_derived else 'requested_marker_inventory.tsv','ordering_basis':'fixed biological order, shared across cluster and subclass views'})
pd.DataFrame(mr).to_csv(O/'provenance/dotplot_marker_order.tsv',sep='\t',index=False)
(O/'provenance/annotation_decision_record.json').write_text(json.dumps({'main_clusters':17,'resolved_cortical_subclasses':9,'unresolved_labels':2,'resolved_cells':328556,'unresolved_deep_IT_cells':4986,'neuron_glial_signal_unresolved_cells':3464,'assigned_by':'explicit cluster-level evidence review','labels_inherited_not_per_cell':'all members inherit their formal cluster label; no cell-level detection classifier','disease_and_JUND_used_for_assignment':False,'subtype_confidence':'Moderate for supported taxonomy-like subclasses; exact correspondence has no independent mapping validation','no_posthoc_size_or_prevalence_cutoff':True},indent=2),encoding='utf-8')
print(pd.DataFrame(rows)[['cluster_id','n_cells','celltype_subtype']].to_string(index=False))
