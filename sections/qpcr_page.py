"""Streamlit interface to the three wheat primer assays."""
import sqlite3
from html import escape

import pandas as pd
import streamlit as st

from utils import db_query as db
from utils.qpcr_data import EXAMPLE, load_targets, transcript_sources, resolve_gene
from utils.hitom import SCREENSHOT_REGION, locate
from utils.qpcr_report import alignment, workbook
from utils.wheat_assay import run_assay, report_tables
from utils.wheat_genome import LIBRARY, assembly

CHOICES = {"两品种共用": ("CS","FLD"), "Chinese Spring": ("CS",), "Fielder": ("FLD",)}
ASSAYS = {"RT-qPCR 表达量": "RT-qPCR", "Hi-TOM 编辑位点送测": "Hi-TOM", "转基因 gDNA 阳性检测": "gDNA"}


@st.cache_data(show_spinner=False, max_entries=24)
def _calculate(templates, modes, assay, anchor, site, version, _progress):
    return run_assay(templates,modes,assay,anchor,site,_progress)


@st.cache_data(show_spinner=False, max_entries=12)
def _aligned(templates):
    return alignment(templates)


def _show_alignment(templates, pair):
    try:
        rows = _aligned(templates)
    except ValueError as exc:
        st.info(str(exc))
        return
    index = next(i for i,x in enumerate(pair.products) if x)
    ref = rows[index]
    positions = [i for i, b in enumerate(ref) if b != "-"]
    start, end = pair.products[index]
    left, right = positions[start], positions[end - 1] + 1
    middle = (positions[start + len(pair.forward) - 1] + 1, positions[end - len(pair.reverse)])
    blocks = []
    for lo in range(left, right, 64):
        lines = []
        for t, row in zip(templates, rows):
            pos = lo - row[:lo].count("-") + 1
            line = f"{escape(t.label):10} {pos:>5}  "
            for i in range(lo, min(lo + 64, right)):
                b = row[i]
                if b != ref[i]:
                    line += f'<span style="background:#ffddab;color:#782b05">{b}</span>'
                elif i < middle[0] or i >= middle[1]:
                    line += f'<span style="background:#c3efe1;color:#004d40">{b}</span>'
                else:
                    line += b
            lines.append(line)
        blocks.append("\n".join(lines))
    st.caption("以首条目标模板为参照，显示产物所在区域的正链。绿色为引物结合区，橙色为差异，短横线为比对空位。")
    st.html('<pre style="font:14px/1.7 monospace;overflow:auto;padding:12px;border-radius:8px">' +
            "\n\n".join(blocks) + "</pre>")


def _results(templates, mapping, result, assay, anchor):
    pairs,removed,_,_,details = result
    if not pairs:
        st.warning("没有候选同时满足全部要求。" + ("Hi-TOM 必须覆盖整个待测区间，并在区间外区分 A、B、D。" if assay=="Hi-TOM" else ""))
        if removed:
            st.dataframe(pd.DataFrame(removed,columns=["模式","F","R","排除原因"]),hide_index=True)
        return
    tables = report_tables(templates,mapping,result,assay,anchor)
    flagged = {x[0] for x in details}
    assays = tuple(dict.fromkeys(t.cultivar for t in templates))
    gene = next(t.gene for t in templates if t.sub==anchor)
    title,button = st.columns([3,1])
    title.subheader(f"未检出其他产物 {len(pairs)-len(flagged)} 对 · 需复核 {len(flagged)} 对")
    button.download_button("下载 Excel 报告",workbook(tables),
                           f"{gene}_{'-'.join(assays)}_{assay}.xlsx",
                           "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                           width="stretch",on_click="ignore")
    count = sum(row[2] for row in result[3])
    st.caption(f"检查了 {count:,} 条参考记录，排除了 {len(removed)} 对有额外完全匹配产物的引物。"
               "橙色提示的候选仍有近似产物，不能判定为特异。")
    counts = {mode:[k for k,p in pairs.items() if p.mode==mode] for mode in dict.fromkeys(p.mode for p in pairs.values())}
    for col,(mode,names) in zip(st.columns(len(counts)),counts.items()):
        with col:
            with st.container(border=True):
                label = "ABD 合测并区分三组" if assay=="Hi-TOM" else ("ABD 合测" if mode=="ABD" else f"仅 {mode} 亚基因组")
                name = st.radio(label,names,horizontal=True,key=f"pair_{assay}_{mode}")
                p = pairs[name]
                sizes = sorted({b-a for a,b in filter(None,p.products)})
                st.markdown(f"**{name}**　·　{' / '.join(map(str,sizes))} bp　·　5′ → 3′")
                if assay == "Hi-TOM":
                    selected = tables["HiTOM"]
                    row = selected[selected["引物对"]==name].iloc[0]
                    st.caption("下列为含桥的完整引物，小写为搭桥序列。Tm 和 GC 仅对结合部分计算。")
                    st.code(f"F  {row['带桥 F (5′→3′)']}\nR  {row['带桥 R (5′→3′)']}",language=None)
                else:
                    st.code(f"F  {p.forward}\nR  {p.reverse}",language=None)
                st.caption(f"Tm　{p.tm[0]:.1f} / {p.tm[1]:.1f} °C　 ·　GC　{p.gc[0]:.1f} / {p.gc[1]:.1f}%")
                if name in flagged:
                    st.warning(f"有 {sum(d[0]==name for d in details)} 个非预期近似产物，详见背景检查。")
                else:
                    st.success("筛查范围内仅检出目标产物。")
    if assay=="Hi-TOM":
        st.subheader("ABD 判别证据")
        st.caption("每个品种分别检查 A–B、A–D、B–D。只计入引物和待测区间以外、落在可读区内的差异。"
                   "坐标为染色体正向坐标，碱基按各基因转录方向显示。")
        for key in ("ABD_markers","Detection","HiTOM"):
            frame = tables[key]
            st.dataframe(frame[frame["引物对"]==name],hide_index=True,width="stretch")
        st.info("每对引物、每个品种提供一条参考产物。Excel 为核对报告，请按平台原表格式登记。")
    matrix,background,detail,all_pairs = st.tabs(["目标覆盖","背景检查","产物与比对","全部候选"])
    with matrix:
        st.dataframe(tables["Specificity"],hide_index=True,width="stretch")
        st.caption("bp 为预期产物长度，错配按 F + R 计数。")
    with background:
        st.dataframe(tables["References"],hide_index=True,width="stretch")
        if details:
            st.dataframe(tables["Other_products"],hide_index=True,width="stretch")
            st.caption("位置从 1 开始，含两端。错配位置从各引物 3′ 端计数。")
        if removed:
            st.markdown("**已排除的非目标完全匹配**")
            st.dataframe(tables["Excluded"],hide_index=True,width="stretch")
    with detail:
        selected = st.selectbox("查看产物",list(pairs))
        df = tables["Products"]
        st.dataframe(df[df["引物对"]==selected],hide_index=True,width="stretch")
        _show_alignment(templates,pairs[selected])
    with all_pairs:
        st.dataframe(tables["Primer_results"],hide_index=True,width="stretch")
    st.caption("结果仅为计算预测，未覆盖插入缺失、模糊碱基结合位点及未收录序列。近似匹配需复核。")


def _reset():
    if st.session_state.assay_choice == "Hi-TOM 编辑位点送测":
        st.session_state.qpcr_gene = "TraesFLD2A01G486100"
        st.session_state.hitom_site = SCREENSHOT_REGION
    else:
        st.session_state.qpcr_gene = EXAMPLE


def render():
    st.header("小麦引物设计")
    direct = st.query_params.get("assay")=="hitom"
    assay = ASSAYS[st.radio("检测用途",list(ASSAYS),index=int(direct),horizontal=True,
                            key="assay_choice",on_change=_reset)]
    entry,example = st.columns([4,1],vertical_alignment="bottom")
    default = "TraesFLD2A01G486100" if assay=="Hi-TOM" else EXAMPLE
    gene = entry.text_input("中国春或 Fielder 基因号 · A / B / D",default,key="qpcr_gene").strip()
    example.button("加载示例",on_click=_reset,width="stretch")
    if not gene:
        return
    try:
        anchor = db.parse_chr_from_gene_id(resolve_gene(gene))
        if anchor=="unknown":
            st.warning("请输入有效的中国春或 Fielder 基因号。")
            return
        anchor = anchor[1]
        left,right = st.columns(2)
        scope = left.radio("实验材料",["Fielder"] if assay=="Hi-TOM" else list(CHOICES),horizontal=True)
        cultivars = CHOICES[scope]
        if assay=="Hi-TOM":
            right.markdown("**合测与判别**")
            right.write("同一对引物扩增 ABD，逐品种确认三者可区分。")
            modes = ("ABD",)
        else:
            options = {"两种都做":("ABD",anchor),"ABD 合测":("ABD",),f"仅 {anchor} 亚基因组":(anchor,)}
            modes = options[right.radio("检测目标",list(options),horizontal=True)]
        templates,mapping,desc = load_targets(gene,genomic=assay!="RT-qPCR",spliced=True,cultivars=cultivars)
        if any({t.sub for t in templates if t.cultivar==c}!=set("ABD") for c in cultivars):
            raise ValueError("缺少完整 ABD 注释或转录本库，请核对同源组，或运行 scripts/build_wheat_cdna.py。")
        st.caption(f"{desc}　·　{len(templates)} 条目标组模板")
        with st.expander("核对同源基因与模板"):
            st.dataframe(pd.DataFrame(mapping,columns=["Chinese Spring","Fielder"]),hide_index=True,width="stretch")
            st.dataframe(pd.DataFrame([{"模板":t.label,"记录":t.tx,"长度 (bp)":len(t.seq),"来源":t.source}
                                       for t in templates]),hide_index=True,width="stretch")
        site = None
        if assay=="RT-qPCR":
            st.info("只用 cDNA 设计和筛查。覆盖所选基因的全部注释转录本，检查所选品种的全部注释转录本。"
                    "目标产物 80–160 bp，背景检查至 500 bp，每条引物最多考虑 2 处替换。")
            paths = [p for p,_ in transcript_sources(cultivars)] + [LIBRARY]
            version = tuple((p.name,p.stat().st_mtime_ns,p.stat().st_size) for p in paths)
        else:
            version = tuple(assembly(c) for c in cultivars)
            if assay=="Hi-TOM":
                ref = next(t for t in templates if t.sub==anchor)
                st.caption(f"以 {ref.gene} 为坐标参考，{ref.chrom} · {min(ref.first,ref.coordinate(len(ref.seq)-1))}–"
                           f"{max(ref.first,ref.coordinate(len(ref.seq)-1))}（1-based）。仅检查 Fielder。")
                st.write("根据 2025-06-13 指南，结合部分 18–22 nt，优先 150–200 bp，最长 300 bp。"
                         "检测区间两端各自距至少一侧结合引物 5′ 端 10–100 bp。")
                if st.button("载入截图中的待测区间"):
                    st.session_state.hitom_site = SCREENSHOT_REGION
                text = st.text_input("染色体坐标、起点-终点，或用 [ ] 标出待测区间的参考序列",
                                     value=SCREENSHOT_REGION, key="hitom_site")
                if text==SCREENSHOT_REGION:
                    st.caption("按截图灰色区间估读 32 bp。请在设计前核对两端位置。")
                if not text.strip():
                    st.info("填写位点后会先核对序列归属。")
                    return
                site = locate(ref,text)
                st.caption(f"已定位 {site[1]-site[0]} bp　·　检测区间和引物位置不计入 ABD 判别。")
            else:
                st.info("使用 gDNA 模板，目标产物 150–500 bp。按目标位点筛选，不加入野生型对照。")
            st.caption("检查完整基因组及未定位序列，产物上限 1,000 bp，每条引物最多考虑 2 处替换。")
        args = (templates,modes,assay,anchor,site,version)
        run = st.button("开始设计",type="primary")
        if run or (st.query_params.get("demo")=="1" and "qpcr_run" not in st.session_state):
            st.session_state.qpcr_run = args
        if st.session_state.get("qpcr_run")!=args:
            return
        bar = st.empty()
        last = None
        def progress(cultivar,done,total):
            nonlocal last
            value = int(done*100/total)
            if last!=(cultivar,value):
                bar.progress(value,text=f"{cultivar} 全基因组筛查 · {value}%")
                last = (cultivar,value)
        try:
            with st.spinner("正在核对目标覆盖并进行背景筛查…",show_time=True):
                result = _calculate(*args,progress)
        finally:
            bar.empty()
        for mode in modes:
            if not any(p.mode==mode for p in result[0].values()) and result[0]:
                st.warning(f"{mode} 没有满足要求的候选。")
        _results(templates,mapping,result,assay,anchor)
    except (ValueError,OSError,sqlite3.Error) as error:
        st.error(str(error))
