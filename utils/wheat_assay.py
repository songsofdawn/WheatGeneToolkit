"""Apply the appropriate background and reporting rules for each wheat assay."""
from collections import Counter

import pandas as pd

from utils.hitom import BRIDGES
from utils.qpcr_design import candidates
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
    if assay == "RT-qPCR":
        extras = []
        for i in range(0,len(pool),16):
            hits, counts = check_transcripts(templates, pool[i:i+16])
            extras.extend(hits)
        references = [(k, "注释转录本", n) for k,n in counts.items()]
        genome = [[] for p in pool]
    else:
        genome, references = evaluate_genomes(templates,pool,progress)
        extras = [_genomic_hits(templates,p,h) for p,h in zip(pool,genome)]
    accepted, removed = [], []
    for p,hits,g in zip(pool,extras,genome):
        exact = [x for x in hits if not x[-1] and not x[-2]]
        if exact:
            x = exact[0]
            removed.append((p.mode,p.forward,p.reverse,
                            f"另有 {len(exact)} 个完全匹配产物，首个 {x[0]} {x[1]} {x[2]}–{x[3]}"))
            continue
        accepted.append((p,hits,g))
    # Separate unambiguous predictions from pairs that need independent review.
    accepted.sort(key=lambda x: (modes.index(x[0].mode), len(x[1])))
    pairs, reports, details = {}, {}, []
    ids = Counter()
    for p,hits,g in accepted:
        if ids[p.mode] >= 5:
            continue
        ids[p.mode] += 1
        name = f"{p.mode}-{ids[p.mode]:02d}"
        pairs[name] = p
        reports[name] = g
        for src,tx,start,end,direction,lmm,rmm in hits:
            details.append((name,src,tx,start,end,end-start+1,direction,
                            ", ".join(map(str,lmm)) or "—", ", ".join(map(str,rmm)) or "—"))
    return pairs,removed,reports,references,details


def report_tables(templates, mapping, result, assay, anchor):
    pairs,removed,reports,references,details = result
    tables = make_tables(templates,mapping,pairs,sum(row[2] for row in references),removed,assay=assay)
    totals = Counter(row[0] for row in details)
    main = tables["Primer_results"]
    main.insert(1,"背景检查",[f"需复核 · {totals[key]} 个近似产物" if totals[key] else "未检出其他产物" for key in pairs])
    main.insert(2,"目标长度 (bp)",[" / ".join(map(str,sorted({b-a for a,b in filter(None,p.products)}))) for p in pairs.values()])
    tables["Other_products"] = pd.DataFrame(details,columns=[
        "引物对","来源","转录本 / 染色体","起点","终点","长度 (bp)","方向","左错配距 3′","右错配距 3′"])
    tables["References"] = pd.DataFrame(references,columns=["来源","类型 / 文件名","记录数"]+
                                       ([] if assay=="RT-qPCR" else ["碱基数"]))
    if assay == "RT-qPCR":
        return tables
    del main["跨接头产物数"]
    tables["Templates"] = tables.pop("Transcripts").drop(columns=["拼接边界 (bp)"]).rename(columns={"转录本":"记录"})
    products = tables["Products"].drop(columns=["产物跨接头"]).rename(columns={
        "起点 (1-based)":"基因内起点","终点":"基因内终点","匹配":"匹配结果"})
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
            ("检测范围","只检查 Fielder。区间两端距近侧结合引物 5′ 端 10–100 bp。坐标从 1 开始，含两端。"),
            ("模板","基因组参考序列。平台登记时每对引物使用一条不含桥的参考产物。"),
            ("引物","HiTOM 表含 5′ 桥序列，Primer_results 表只列结合部分。Tm 和 GC 按结合部分计算。"),
            ("判别依据","取产物两端各 113 bp 内、引物和检测区间外的同源差异。每对候选必须能两两区分 A、B、D。"),
            ("方向","差异碱基按基因转录方向列出，染色体坐标始终用正向坐标。"),
            ("需复核","见 Other_products。任何近似产物都可能干扰测序和分组，不能当作已验证特异。"),
            ("指南","基因编辑突变测序操作指南，2025-06-13 版，第 1 页及常见问题 1、5、6、13。")
        ],columns=["项目","说明"])
    return tables
