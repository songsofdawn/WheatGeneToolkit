"""Shared display and workbook data for the wheat RT-qPCR page."""
from io import BytesIO

import pandas as pd
import primer3
from Bio import Align
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from utils.qpcr_design import primer_settings, boundary_settings, background_limit
from utils.wheat_genome import MAX_GENOMIC_PRODUCT, verdict


def make_tables(templates, mapping, pairs, count, removed, genome=None, references=(), assay="RT-qPCR"):
    rows, coverage, details = [], [], []
    for name, p in pairs.items():
        row = {"引物对": name, "F (5′→3′)": p.forward, "R (5′→3′)": p.reverse,
               "F Tm (°C)": round(p.tm[0], 2), "R Tm (°C)": round(p.tm[1], 2),
               "F GC (%)": round(p.gc[0], 1), "R GC (%)": round(p.gc[1], 1),
               "跨接头产物数": p.junction_count, "Primer3 penalty": round(p.penalty, 3)}
        cells = {"引物对": name}
        for t, loc, diff in zip(templates, p.products, p.differences):
            start, end = loc if loc else (None, None)
            size = end - start if loc else None
            cells[t.label] = f"{size} bp" if loc else (f"错配 {diff[0]}+{diff[1]}" if diff else "未检出")
            details.append({"引物对": name, "模板": t.tx, "匹配": cells[t.label],
                            "起点 (1-based)": start + 1 if loc else None, "终点": end,
                            "产物长度 (bp)": size, "产物序列 (5′→3′)": t.seq[start:end] if loc else "",
                            "产物跨接头": ("是" if any(start < j < end for j in t.junctions) else "否") if loc else ""})
        rows.append(row)
        coverage.append(cells)
    meta = {"检测用途": assay, "Primer3-py": primer3.__version__, "背景记录数": count,
            "背景排除候选数": len(removed),
            "背景检索": f"正反两链，每条引物至多 2 个替换，产物 ≤ {background_limit(templates,assay)} bp",
            "范围": "所选品种注释转录本，不以 gDNA 筛选" if assay in ("RT-qPCR","CDS") else "所选品种完整基因组",
            "限制": "未检查插入缺失、模糊碱基结合位点、组装或注释缺失序列。结果需实验验证。",
            "准入": "仅保留复现全部指定产物且无额外完全或近似匹配的候选。未检出不等于已实验证实。",
            **{k: str(v) for k,v in (boundary_settings(templates) if assay in ("region","CDS")
                                     else primer_settings(assay)).items()}}
    tables = {
        "Primer_results": pd.DataFrame(rows),
        "Specificity": pd.DataFrame(coverage),
        "Products": pd.DataFrame(details),
        "Homologs": pd.DataFrame(mapping, columns=["Chinese Spring", "Fielder"]),
        "Transcripts": pd.DataFrame([{"模板": t.label, "基因": t.gene, "转录本": t.tx, "来源": t.source,
                                      "长度 (bp)": len(t.seq), "拼接边界 (bp)": ", ".join(map(str, t.junctions))}
                                     for t in templates]),
        "Parameters": pd.DataFrame(meta.items(), columns=["设置", "值"]),
        "Excluded": pd.DataFrame(removed, columns=["模式", "F", "R", "排除原因"]),
    }
    if assay in ("CDS","RT-qPCR"):
        for key,col in (("Primer_results","跨接头产物数"),("Products","产物跨接头"),("Transcripts","拼接边界 (bp)")):
            tables[key] = tables[key].drop(columns=[col],errors="ignore")
    if genome is not None:
        if not references or set(genome) != set(pairs) or {r[0] for r in references} != {t.cultivar for t in templates}:
            raise ValueError("基因组结果不完整。")
        tables.update(genome_tables(genome, references))
        tables["Primer_results"].insert(1, "基因组结论", [verdict(genome[k])[1] for k in pairs])
    return tables


def genome_tables(genome, references):
    summary, loci = [], []
    for name, report in genome.items():
        off = [p for p, label, _ in report if label == "非目标"]
        targets = [p.end - p.start + 1 for p, label, _ in report if label == "目标区"]
        summary.append({"引物对": name, "基因组结论": verdict(report)[1],
                        "非目标完全匹配": sum(p.exact for p in off),
                        "非目标近似匹配": sum(not p.exact for p in off),
                        "目标区产物数": len(targets),
                        "目标区长度 (bp)": " / ".join(map(str, sorted(set(targets)))) or "—",
                        "目标区短产物 (≤160 bp)": sum(length <= 160 for length in targets)})
        for p, label, gene in report:
            loci.append([name, p.cultivar, label, "完全匹配" if p.exact else "近似匹配",
                         p.chrom, p.start, p.end, p.end - p.start + 1, p.left + " → ← " + p.right,
                         ", ".join(map(str, p.left_mm)) or "—", ", ".join(map(str, p.right_mm)) or "—", gene])
    return {
        "Genome_summary": pd.DataFrame(summary),
        "Genome_products": pd.DataFrame(loci, columns=[
            "引物对", "品种", "区域", "匹配", "染色体 / contig", "起点", "终点", "长度 (bp)",
            "左右引物", "左错配距 3′", "右错配距 3′", "所在 ABD 基因"]),
        "Genomes": pd.DataFrame(references, columns=["品种", "参考基因组", "序列数", "碱基数"]),
        "Genome_rules": pd.DataFrame([
            ["方向", "搜索正反两链，左右结合位点相向、不重叠，包括 F/R、R/F、F/F、R/R"],
            ["产物范围", f"至多 {MAX_GENOMIC_PRODUCT} bp，坐标从 1 开始，两端均计入"],
            ["错配", "每条引物最多 2 个碱基替换，距 3′ 端第 1 位是末端碱基"],
            ["区域判定", "目标基因坐标内且方向符合对应转录方向的 F/R 组合归入目标区，其余按非目标处理"],
            ["排除", "非目标完全匹配从候选卡片移除，留在明细中供追溯"],
            ["复核", "非目标近似匹配，或目标区产物不超过 160 bp。更长的目标区产物也有基因组 DNA 干扰风险"],
            ["限制", "不含插入缺失、模糊碱基结合位点、组装未收录序列及更长产物。结果需实验验证。"]
        ], columns=["检查项", "规则"]),
    }


def workbook(tables):
    stream = BytesIO()
    with pd.ExcelWriter(stream, engine="openpyxl") as writer:
        for name, df in tables.items():
            if not len(df.columns):
                continue
            df.to_excel(writer, sheet_name=name, index=False)
            sheet = writer.sheets[name]
            sheet.freeze_panes = "B2"
            sheet.auto_filter.ref = sheet.dimensions
            for col, cell in enumerate(sheet[1], 1):
                cell.font = Font(color="FFFFFF", bold=True)
                cell.fill = PatternFill("solid", fgColor="106354")
                width = max([len(str(cell.value)) * 2] + [len(str(x)) for x in df.iloc[:, col - 1]])
                sheet.column_dimensions[get_column_letter(col)].width = min(64, max(16, width + 4))
            if name in ("Genome_summary", "Primer_results") and "基因组结论" in df:
                for row in sheet.iter_rows(min_row=2):
                    label = str(row[1].value)
                    if label.startswith(("排除", "需复核")):
                        row[1].fill = PatternFill("solid", fgColor="FFCECE" if label.startswith("排除") else "FFE7BD")
                sheet.column_dimensions["B"].width = 34
            if "背景检查" in df:
                col = df.columns.get_loc("背景检查")+1
                sheet.column_dimensions[get_column_letter(col)].width = 34
                for row in sheet.iter_rows(min_row=2):
                    if str(row[col-1].value).startswith("需复核"):
                        row[col-1].fill = PatternFill("solid",fgColor="FFE7BD")
            if name in ("Parameters", "Genome_rules", "HiTOM_notes"):
                sheet.column_dimensions["B"].width = 76
                for row in sheet.iter_rows(min_row=2):
                    row[1].alignment = Alignment(wrap_text=True, vertical="center")
                    sheet.row_dimensions[row[1].row].height = 40
    return stream.getvalue()


def alignment(templates):
    """Star alignment for display. Keep insertion columns relative to the first template."""
    ref = templates[0].seq
    aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-2,
                                    open_gap_score=-6, extend_gap_score=-0.5)
    widths = [0] * (len(ref) + 1)
    aligned = []
    for t in templates:
        if t.seq == ref:
            aligned.append((ref, {}))
            continue
        if len(t.seq) * len(ref) > 20_000_000:
            raise ValueError("序列过长，已跳过全长比对预览。")
        hit = aligner.align(ref, t.seq)[0]
        bases, inserts = [], {}
        for a, b in zip(hit[0], hit[1]):
            pos = len(bases)
            if a == "-":
                inserts[pos] = inserts.get(pos, "") + b
                widths[pos] = max(widths[pos], len(inserts[pos]))
            else:
                bases.append(b)
        aligned.append(("".join(bases), inserts))
    return tuple("".join(ins.get(i, "").ljust(widths[i], "-") + base
                         for i, base in enumerate(seq + " "))[:-1] for seq, ins in aligned)
