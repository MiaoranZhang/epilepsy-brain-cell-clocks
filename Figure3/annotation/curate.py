"""Joint cluster review of expression and source labels, recorded before disease tests."""
from pathlib import Path
import os
import pandas as pd
O=Path(os.environ["CLOCK_DATA_ROOT"]).expanduser().resolve()/'joint_exc_20261118'
calls=[
(0,'L2/3 IT','CUX2, LINC00507','两个浅层标记在供者间重复富集，HVS、HBCC 与 Hodge 的浅层标签一致。'),
(1,'L5 IT','TLL1, TRABD2A, RORB','TLL1 与 TRABD2A 在几乎全部可比较供者中富集，HVS L5 IT 和 Hodge 深层 RORB 分支支持。'),
(2,'L4 IT','RORB, ESR1, FOXP2','RORB 与 ESR1 在供者间一致富集，HVS L4 IT 及 Hodge RORB ESR1 支持。'),
(3,'L2/3 IT','CUX2, LINC00507','浅层 IT 标记及各数据集的浅层作者标签一致。XIST 与簇间差异同时存在。'),
(4,'unresolved','CUX2, RORB, COL22A1','HVS 的 L2/3 IT 和 L4 IT 分别占 53% 与 46%，HBCC 也呈相近混合。保留浅层/中层 IT 未定。'),
(5,'L6 IT','THEMIS, C1QL3','两个深层 IT 标记在供者间富集，HVS L6 IT 与 Hodge THEMIS C1QL3 支持。'),
(6,'unresolved','SLC17A7, CUX2, PLP1, SLC1A3, ERBB4','浅层来源标签与胶质相关、ERBB4 等转录信号并存；GSE190452 的 RBFOX3 和 SYP 检出较低。保留来源及身份不确定性。'),
(7,'L6 CT','FEZF2, FOXP2, ABO, SULF1','多个 CT 标记一致富集，HVS/HBCC 的 CT 标签及 Hodge FEZF2 ABO 支持。'),
(8,'L6b','CCN2, PCSK5','两种 L6b 标记在供者间重复富集，HVS/HBCC 的 L6b 及 Hodge 的 EFTUD1P1 类型支持。'),
(9,'L2/3 IT','CUX2, LINC00507','以 HVS 为主，保留浅层组合与作者标签；MPP2、CRY1 不单独作为身份标记。'),
(10,'L5/6 NP','IL26, HTR2C, NXPH2, FEZF2','IL26、HTR2C、NXPH2 与深层 FEZF2 组合一致，三套来源注释支持 NP 样身份。'),
(11,'L6 IT Car3','THEMIS, FGF10, POSTN','供者层面 THEMIS、FGF10、POSTN 共同支持，HVS Car3 与 Hodge 深层 THEMIS 分支吻合。'),
(12,'unresolved','RORB, COL22A1, ESR1, TLL1, THEMIS','HVS 以 L5 IT 为主，Hodge 以较深层 RORB 分支为主；中层及深层标记均富集，整体标记谱亦接近 L4 IT。保留 L4/L5 边界未定。'),
(13,'L2/3 IT','CUX2, LINC00507','以 HVS 来源为主。浅层组合、HVS/HBCC 浅层标签和 Hodge FREM3 分支支持。'),
(14,'L4 IT','RORB, ESR1, COL22A1','主要来自 HVS，该队列以 L4 IT 为主；RORB 与 ESR1 跨供者富集。部分深层来源标签使细分层级存在不确定性。'),
(15,'unresolved','THEMIS, TLL1, TRABD2A, RORB','HVS 的 L5 IT 与 L6 IT、Hodge 的 THEMIS 与 RORB 分支并存，标记也同时支持两个深层 IT 亚类。'),
(16,'unresolved','SLC17A7, MOG, PLP1, SOX10, ST18','神经元与少突胶质信号并存，约 24% 核共检出神经元标记、SLC17A7、MOG、PLP1。混合 RNA 的具体来源未验证。'),
(17,'L2/3 IT','CUX2, LINC00507, SNAP25','主要来自 HVS，浅层标记与来源注释支持。HOMER1 或 MPP2 等状态相关表达单独记录。'),
(18,'L6b','CCN2, PCSK5, FEZF2','以 HVS 为主，两种 L6b 标记在可比较供者中一致富集。HBCC 这一簇的 17 个核多数原注释为 CT。'),
(19,'L5 ET','SCN4B, RNF152, FEZF2','三个深层 ET 标记、HVS/HBCC ET 和 Hodge FEZF2 SCN4B 相符。')
]
def write():
    t=pd.DataFrame(calls,columns=['cluster','identity','marker_support','reason'])
    mixed=t.cluster.isin([6,16]);resolved=t.identity.ne('unresolved')
    t['major']='Neuron';t.loc[mixed,'major']='Neuron / competing lineage unresolved'
    t['transmitter']='Glutamatergic';t.loc[mixed,'transmitter']='unresolved'
    t['confidence_major']='supported';t.loc[mixed,'confidence_major']='uncertain'
    t['confidence_transmitter']='supported';t.loc[mixed,'confidence_transmitter']='uncertain'
    t['confidence_subtype']='moderate';t.loc[~resolved,'confidence_subtype']='unresolved'
    t['program_status']='not independently classified'
    t['reference_status']='source author crosswalk and internal project RNA profile; no external query mapping'
    t.to_csv(O/'cluster_review.tsv',sep='\t',index=False,lineterminator='\n')
if __name__=='__main__':write()
