"""Apply the appropriate background and reporting rules for each wheat assay."""
from collections import Counter

import pandas as pd

from utils.hitom import BRIDGES
from utils.qpcr_design import candidates, background_limit
from utils.qpcr_report import make_tables
from utils.transcript_screen import check_transcripts
from utils.wheat_genome import evaluate_genomes


def _genomic_hits(templates, pair, report):
    expected = set()
    for t, loc in zip(templates, pair.products):
        if loc:
            a,b = sorted((t.coordinate(loc[0]), t.coordinate(loc[1]-1)))
            expected.add((t.cultivar,t.chrom,a,b,"FR" if t.strand == "+" else "RF"))
    extra = []
    for p, _, _ in report:
        key = (p.cultivar,p.chrom,p.start,p.end,p.left+p.right)
        if p.exact and key in expected:
            expected.remove(key)
        else:
            extra.append((p.cultivar,p.chrom,p.start,p.end,p.left+p.right,p.left_mm,p.right_mm))
    if expected:
        raise ValueError("未能从完整基因组复现全部预期产物。")
    return extra


def run_assay(templates, modes, assay, anchor, site=None, progress=None):
    pool = candidates(templates, modes, assay, anchor, site, diverse=True)
    if not pool:
        return {}, [], {}, [], []
    maximum = background_limit(templates,assay)
    if assay in ("RT-qPCR","CDS"):
        extras = []
        for i in range(0,len(pool),16):
            hits, counts = check_transcripts(templates, pool[i:i+16], maximum, expression=assay=="RT-qPCR")
            extras.extend(hits)
        references = [(k, "注释转录本", n) for k,n in counts.items()]
        genome = [[] for p in pool]
    else:
        genome, references = evaluate_genomes(templates,pool,progress,maximum)
        extras = [_genomic_hits(templates,p,h) for p,h in zip(pool,genome)]
    if not references or len(extras)!=len(pool) or len(genome)!=len(pool):
        raise ValueError("背景核对结果不完整。")
    pairs, removed, reports, details = {}, [], {}, []
    ids = Counter()
    for p,hits,g in zip(pool,extras,genome):
        if hits:
            code = f"X-{len(removed)+1:03d}"
            exact = sum(not h[-1] and not h[-2] for h in hits)
            grade = "C" if exact else "B"
            removed.append((p.mode,p.forward,p.reverse,
                            f"{code} · {grade} 级排除 · 完全匹配 {exact}，近似匹配 {len(hits)-exact}"))
            for src,tx,start,end,direction,lmm,rmm in hits:
                details.append((code,src,tx,start,end,end-start+1,direction,
                                ", ".join(map(str,lmm)) or "—", ", ".join(map(str,rmm)) or "—"))
            continue
        if ids[p.mode] < 5:
            ids[p.mode] += 1
            name = f"{p.mode}-{ids[p.mode]:02d}"
            pairs[name] = p
            reports[name] = g
    return pairs,removed,reports,references,details


def report_tables(templates, mapping, result, assay, anchor):
    pairs,removed,reports,references,details = result
    tables = make_tables(templates,mapping,pairs,sum(row[2] for row in references),removed,assay=assay)
    main = tables["Primer_results"]
    if pairs:
        main.insert(1,"背景检查",["A · 筛查范围内仅目标产物"] * len(pairs))
        main.insert(2,"目标长度 (bp)",[" / ".join(map(str,sorted({b-a for a,b in filter(None,p.products)}))) for p in pairs.values()])
    tables["Other_products"] = pd.DataFrame(details,columns=[
        "引物对","来源","转录本 / 染色体","起点","终点","长度 (bp)","方向","左错配距 3′","右错配距 3′"])
    tables["References"] = pd.DataFrame(references,columns=["来源","类型 / 文件名","记录数"]+
                                       ([] if assay in ("RT-qPCR","CDS") else ["碱基数"]))
    if not pairs:
        tables["Primer_results"] = pd.DataFrame(columns=["引物对","背景检查"])
        return {k:v for k,v in tables.items() if len(v.columns)}
    if assay in ("CDS", "region"):
        ext = []
        for name,p in pairs.items():
            for t,(i,j) in zip(templates,p.products):
                a,b = t.target
                x,y = (a+1,b) if assay=="CDS" else sorted((t.coordinate(a),t.coordinate(b-1)))
                ext.append((name,t.tx,x,y,i+1,j,a-i,j-b))
        tables["Boundaries"] = pd.DataFrame(ext,columns=[
            "引物对","模板","目标起点","目标终点","模板内产物起点","模板内产物终点","5′ 多扩增 (bp)","3′ 多扩增 (bp)"])
    if assay in ("RT-qPCR","CDS"):
        if assay=="RT-qPCR":
            validation = []
            for name,p in pairs.items():
                products = {t.seq[slice(*loc)] for t,loc in zip(templates,p.products) if loc}
                note = ("预期产物仅一种序列，单峰仍需实测。" if len(products)==1 else
                        f"预期产物有 {len(products)} 种序列，熔解曲线可能不同。")
                validation.append((name,note,"未验证",""))
            tables["Validation"] = pd.DataFrame(validation,columns=["引物对","产物序列一致性","实测熔解峰","备注"])
        return tables
    del main["跨接头产物数"]
    tables["Templates"] = tables.pop("Transcripts").drop(columns=["拼接边界 (bp)"]).rename(columns={"转录本":"记录"})
    products = tables["Products"].drop(columns=["产物跨接头"]).rename(columns={
        "起点 (1-based)":"模板内起点","终点":"模板内终点","匹配":"匹配结果"})
    positions, markers, submission, intervals = [], [], [], []
    for name,p in pairs.items():
        for i,(t,loc) in enumerate(zip(templates,p.products)):
            if not loc:
                positions.append((t.chrom,None,None,t.strand))
                continue
            start,end = loc
            lo,hi = sorted((t.coordinate(start),t.coordinate(end-1)))
            positions.append((t.chrom,lo,hi,t.strand))
            if assay == "Hi-TOM":
                a,b = p.site_offsets[i]
                x,y = sorted((t.coordinate(a), t.coordinate(b)))
                intervals.append((name,t.label,t.chrom,x,y,min(a-start,end-1-a),min(b-start,end-1-b)))
        if assay == "Hi-TOM":
            markers.extend([(name,*m) for m in p.markers])
            for cultivar in dict.fromkeys(t.cultivar for t in templates):
                i = next(i for i,t in enumerate(templates) if t.cultivar==cultivar and t.sub==anchor)
                t = templates[i]
                a,b = p.products[i]
                submission.append((name,cultivar,t.gene,BRIDGES[0]+p.forward,BRIDGES[1]+p.reverse,
                                   t.seq[a:b],b-a,b-a+sum(map(len,BRIDGES))))
    products[["染色体","基因组起点","基因组终点","链"]] = pd.DataFrame(positions)
    tables["Products"] = products
    if assay == "Hi-TOM":
        tables["HiTOM"] = pd.DataFrame(submission,columns=[
            "引物对","品种","参考基因","带桥 F (5′→3′)","带桥 R (5′→3′)","单条参考产物（不含桥）","插入长度 (bp)","含桥长度 (bp)"])
        tables["HiTOM"].insert(1,"背景检查",main["背景检查"].tolist())
        tables["ABD_markers"] = pd.DataFrame(markers,columns=[
            "引物对","品种","A 坐标","B 坐标","D 坐标","A","B","D","可区分"])
        tables["Detection"] = pd.DataFrame(intervals,columns=[
            "引物对","模板","染色体","待测起点","待测终点","首端距近侧引物 5′","末端距近侧引物 5′"])
        tables["HiTOM_notes"] = pd.DataFrame([
            ("检测范围","只检查 Fielder。区间所有位置距近侧结合引物 5′ 端 10–100 bp。坐标从 1 开始，含两端。"),
            ("模板","基因组参考序列。平台登记时每对引物使用一条不含桥的参考产物。"),
            ("引物","HiTOM 表含 5′ 桥序列，Primer_results 表只列结合部分。Tm 和 GC 按结合部分计算。"),
            ("判别依据","取产物两端各 113 bp 内、引物和检测区间外的同源差异。每对候选必须能两两区分 A、B、D。"),
            ("方向","差异碱基按基因转录方向列出，染色体坐标始终用正向坐标。"),
            ("严格排除","Other_products 仅列已排除候选的非预期产物。"),
            ("指南","基因编辑突变测序操作指南，2025-06-13 版，第 1 页及常见问题 1、5、6、13。")
        ],columns=["项目","说明"])
    return tables
