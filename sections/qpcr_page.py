"""Streamlit interface to the four wheat primer assays."""
import sqlite3
from html import escape

import pandas as pd
import streamlit as st

from utils import db_query as db
from utils.qpcr_data import EXAMPLE, load_targets, transcript_sources, resolve_gene
from utils.qpcr_design import background_limit
from utils.wheat_targets import single_mapping, transcripts, coding_target, gene_region, region, expression_targets
from utils.hitom import READABLE, SCREENSHOT_REGION, locate
from utils.qpcr_report import alignment, workbook
from utils.wheat_assay import run_assay, report_tables
from utils.wheat_genome import LIBRARY, assembly, reference_files
from utils.primer_resources import prepare
from utils.cloud_genome import job, manifest

CHOICES = {"中国春": ("CS",), "Fielder": ("FLD",), "两品种共用": ("CS","FLD")}
ASSAYS = {"全长 CDS 扩增":"CDS", "RT-qPCR 表达量":"RT-qPCR", "Hi-TOM 编辑位点送测":"Hi-TOM",
          "gDNA 区域扩增":"region"}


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
    st.caption("以首条目标模板为参照，按模板方向显示产物。绿色为引物结合区，橙色为差异，短横线为比对空位。")
    st.html('<pre style="font:14px/1.7 monospace;overflow:auto;padding:12px;border-radius:8px">' +
            "\n\n".join(blocks) + "</pre>")


def _read_map(templates, pair):
    st.caption("按产物方向显示 · 浅蓝为两端估计可读范围，绿色为引物，橙色为待测区间，白色为中间不可读区。")
    for t,(a,b),(lo,hi) in zip(templates,pair.products,pair.site_offsets):
        size = b-a
        def bar(start,stop,color):
            return (f'<span style="position:absolute;left:{100*start/size:.3f}%;'
                    f'width:{100*(stop-start)/size:.3f}%;height:100%;background:{color}"></span>')
        reach = min(READABLE,size)
        st.html(f'<div style="display:flex;align-items:center;gap:12px;font-size:14px">'
                f'<strong>{escape(t.sub)}</strong><div style="flex:1;position:relative;'
                'height:14px;background:white;border:1px solid #94a3b8;border-radius:4px;overflow:hidden">'
                + bar(0,reach,"#b6dcfa") + bar(size-reach,size,"#b6dcfa")
                + bar(0,len(pair.forward),"#12806b") + bar(size-len(pair.reverse),size,"#12806b")
                + bar(lo-a,hi-a+1,"#eb872c") + f'</div><span>{size} bp</span></div>')


def _results(templates, mapping, result, assay, anchor):
    pairs,removed,_,_,details = result
    if not pairs and not removed:
        st.warning("没有候选同时满足全部要求。" + ("Hi-TOM 必须覆盖整个待测区间，并在区间外区分 A、B、D。" if assay=="Hi-TOM" else ""))
        return
    tables = report_tables(templates,mapping,result,assay,anchor)
    assays = tuple(dict.fromkeys(t.cultivar for t in templates))
    gene = next(t.gene for t in templates if t.sub==anchor)
    title,button = st.columns([3,1])
    title.subheader(f"推荐 {len(pairs)} 对 · 背景排除 {len(removed)} 对")
    button.download_button("下载 Excel 报告",workbook(tables),
                           f"{gene.replace(':','_')}_{'-'.join(assays)}_{assay}.xlsx",
                           "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                           width="stretch",on_click="ignore")
    count = sum(row[2] for row in result[3])
    st.caption(f"检查了 {count:,} 条参考记录。非目标完全匹配和近似匹配均排除。每种模式按优先顺序最多展示 5 对。")
    if not pairs:
        st.warning("本轮候选均有额外产物风险，无推荐引物。")
        with st.expander("已排除候选与命中位置（不可作为推荐）"):
            st.dataframe(tables["Excluded"], hide_index=True)
            st.dataframe(tables["Other_products"], hide_index=True)
        return
    counts = {mode:[k for k,p in pairs.items() if p.mode==mode] for mode in dict.fromkeys(p.mode for p in pairs.values())}
    for index,(mode,names) in enumerate(counts.items()):
        if index%2==0:
            cols = st.columns(min(2,len(counts)-index))
        col = cols[index%2]
        with col:
            with st.container(border=True):
                label = "ABD 合测并区分三组" if assay=="Hi-TOM" else ("ABD 合测" if mode=="ABD" else f"仅 {mode} 亚基因组")
                if assay in ("CDS","region"):
                    label = "完整 CDS" if assay=="CDS" else "指定基因组区间"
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
                if "Boundaries" in tables:
                    for row in tables["Boundaries"].itertuples(index=False,name=None):
                        if row[0]==name:
                            st.write(f"{row[1]}　5′ 多 {row[-2]} bp，3′ 多 {row[-1]} bp")
                if assay=="RT-qPCR":
                    frame = tables["Validation"]
                    st.caption(frame.loc[frame["引物对"]==name,"产物序列一致性"].iloc[0])
                st.success("A 级 · 筛查范围内仅检出目标产物")
    if assay=="RT-qPCR":
        st.caption("熔解峰需实测。可在 Excel 的 Validation 表记录单峰、多峰或未验证。")
    if assay=="Hi-TOM":
        st.subheader("ABD 判别证据")
        st.caption("每个品种分别检查 A–B、A–D、B–D。只计入引物和待测区间以外、落在可读区内的差异。"
                   "坐标为染色体正向坐标，碱基按各基因转录方向显示。")
        st.success("待测区间全段覆盖 · A–B、A–D、B–D 均可区分")
        _read_map(templates,pairs[name])
        for key in ("ABD_markers","Detection","HiTOM"):
            frame = tables[key]
            st.dataframe(frame[frame["引物对"]==name],hide_index=True,width="stretch")
        st.info("每对引物、每个品种提供一条参考产物。Excel 为核对报告，请按平台原表格式登记。")
    matrix,background,detail,all_pairs = st.tabs(["目标覆盖","背景检查","产物与比对","通过筛查的引物"])
    with matrix:
        st.dataframe(tables["Specificity"],hide_index=True,width="stretch")
        if "Boundaries" in tables:
            st.dataframe(tables["Boundaries"], hide_index=True,width="stretch")
    with background:
        st.dataframe(tables["References"],hide_index=True,width="stretch")
        if details:
            st.dataframe(tables["Other_products"],hide_index=True,width="stretch")
            st.caption("位置从 1 开始，含两端。错配位置从各引物 3′ 端计数。")
        if removed:
            st.markdown("**已排除的额外产物（含近似匹配）**")
            st.dataframe(tables["Excluded"],hide_index=True,width="stretch")
    with detail:
        selected = st.selectbox("查看产物",list(pairs))
        df = tables["Products"]
        st.dataframe(df[df["引物对"]==selected],hide_index=True,width="stretch")
        _show_alignment(templates,pairs[selected])
    with all_pairs:
        st.dataframe(tables["Primer_results"],hide_index=True,width="stretch")
    st.caption("结果仅为计算预测，未覆盖插入缺失、模糊碱基结合位点及未收录序列。不能保证实验无杂带。")



def _reset(example=False):
    hi = ASSAYS[st.session_state.assay_choice]=="Hi-TOM"
    st.session_state.qpcr_gene = ("TraesFLD2A01G486100" if hi else
                                  "TraesCS6B02G169700" if ASSAYS[st.session_state.assay_choice]=="CDS" else EXAMPLE)
    st.session_state.hitom_site = SCREENSHOT_REGION if example and hi else ""
    st.session_state.pop("qpcr_run",None)


def _select_tx(c,g,records,gene):
    choices = list(records)
    preferred = gene if gene in records else choices[0]
    return st.selectbox(f"{c} · 转录本",choices,index=choices.index(preferred),
                        format_func=lambda x: f"{x} · {len(records[x][0].seq):,} bp",
                        key=f"tx_{c}_{g}")


def _single_targets(assay,kind,gene,cultivars):
    flank = int(st.number_input("每端最多额外扩增 (bp) · 0 表示边界必须精确",0,1000,100))
    if kind=="coords":
        c = cultivars[0]
        col = st.columns([2,2,2,1])
        chrom = col[0].text_input("染色体 / contig", "6A" if c=="CS" else "chr6A").strip()
        start = int(col[1].number_input("起点",1,step=1))
        end = int(col[2].number_input("终点",1,value=2000,step=1))
        strand = col[3].selectbox("链",["+","-"])
        return (region(c,chrom,start,end,strand,flank),),()
    mapping = single_mapping(gene,cultivars)
    if assay=="CDS":
        keep = st.checkbox("包含终止密码子",value=True)
        same = st.checkbox("允许同一基因中 CDS 与扩增产物均相同的其他转录本",value=True)
        st.caption("优先精确覆盖，之后尝试单侧或双侧 UTR。未注释的 UTR 不参与设计。去除终止密码子时固定 3′ 边界。")
    if kind=="promoter":
        basis = st.radio("启动子坐标基准",["ATG","TSS"],horizontal=True)
        length = int(st.number_input("上游长度 (bp)",1,30000,2000))
        st.caption("TSS 使用注释转录本的首个外显子起点。若注释缺少 5′ UTR，可能与真实起点不同。")
    result = []
    for c in cultivars:
        g = mapping[0][int(c=="FLD")]
        opts = {}
        if assay=="CDS" or kind=="promoter":
            records = transcripts(c,g,coding=assay=="CDS")
            tx = _select_tx(c,g,records,gene)
            if assay=="CDS":
                result.append(coding_target(records,tx,flank,keep,same))
                continue
            opts.update(tx=tx,basis=basis,length=length)
        if kind=="part":
            text = st.text_input(f"{c} · {g} 基因内染色体坐标或带 [ ] 的序列",key=f"part_{g}").strip()
            if not text:
                return (),mapping
            opts.update(text=text)
        result.append(gene_region(c,g,kind,flank,**opts))
    return tuple(result),mapping


def _target_summary(templates,mapping):
    rows = []
    for t in templates:
        row = {"品种":t.cultivar,"记录":t.tx,"模板长度 (bp)":len(t.seq),"来源":t.source}
        if t.target:
            a,b = t.target
            lo,hi = sorted((t.coordinate(a),t.coordinate(b-1))) if t.chrom else (a+1,b)
            row["目标区间"] = f"{t.chrom or 'cDNA'} {lo:,}–{hi:,} {t.strand}"
            row["目标长度 (bp)"] = b-a
        rows.append(row)
    with st.expander("核对目标与模板",expanded=bool(templates[0].target)):
        st.dataframe(pd.DataFrame(rows),hide_index=True,width="stretch")
        if len(mapping)>1:
            st.dataframe(pd.DataFrame(mapping,columns=["Chinese Spring","Fielder"]),hide_index=True,width="stretch")


def _missing(cultivars):
    missing = []
    for c in cultivars:
        try:
            reference_files(c)
        except FileNotFoundError:
            missing.append(c)
    return missing


@st.fragment(run_every=5)
def _reference_panel(cultivars):
    missing = _missing(cultivars)
    if not missing:
        st.rerun()
    st.info("本实例尚未缓存完整基因组。每个品种首次需下载约 4 GB，完成校验后可共用。"
            "可以切换到其他页面，实例重启后可能需要重新准备。准备完成前不会推荐引物。")
    for c in missing:
        label = "中国春" if c=="CS" else "Fielder"
        future, state = job(c)
        if future is not None and not future.done():
            phase,done,total = state
            st.progress(done/total,text=f"{label} · {phase} · {done/total:.1%}")
            continue
        if future is not None and future.exception():
            st.error(f"{label} 数据准备失败。{future.exception()}")
        spec = manifest()["genomes"][c]
        if st.button(f"准备 {label} 完整参考 · {spec['compressed']/1e9:.2f} GB",key=f"load_{c}"):
            job(c,start=True)
            st.rerun()


def render():
    st.header("小麦引物设计")
    direct = st.query_params.get("assay")=="hitom"
    choice = st.radio("检测用途",list(ASSAYS),index=2 if direct else 1,horizontal=True,
                      key="assay_choice",on_change=_reset)
    assay = ASSAYS[choice]
    kind = "expression" if assay=="RT-qPCR" else None
    if assay=="region":
        kinds = {"启动子":"promoter","完整基因":"gene","基因内区间 / 标记序列":"part",
                 "染色体坐标":"coords","原有短片段阳性检测":"short"}
        kind = kinds[st.radio("扩增区域",list(kinds),horizontal=True)]
        if kind=="short":
            assay = "gDNA"
    hi = assay=="Hi-TOM"
    scope = ["Fielder"] if hi else list(CHOICES)[:2 if kind=="coords" else 3]
    cultivars = CHOICES[st.radio("实验材料",scope,horizontal=True,key=f"scope_{assay}_{kind}")]
    gene = ""
    if kind!="coords":
        entry,example = st.columns([5,1],vertical_alignment="bottom")
        st.session_state.setdefault("qpcr_gene","TraesFLD2A01G486100" if hi else EXAMPLE)
        gene = entry.text_input("中国春或 Fielder 基因号",key="qpcr_gene").strip()
        example.button("加载示例",on_click=_reset,args=(True,))
        if not gene:
            return
    try:
        with st.spinner("正在核验引物设计资源…"):
            prepare("promoter" if kind=="promoter" else assay,cultivars)
        if assay not in ("RT-qPCR","CDS") and _missing(cultivars):
            _reference_panel(cultivars)
            return
        site = None
        selection = ""
        if assay=="RT-qPCR":
            selection = st.radio("定量目标",["ABD 合测","仅输入基因","A、B、D 分别定量","合测和分别定量"],horizontal=True)
            st.caption("只查注释 cDNA 背景。每个基因使用一个代表转录本，目标 80–160 bp。单峰需实验验证。")
            templates,mapping = expression_targets(gene,cultivars,single=selection=="仅输入基因")
            anchor = db.parse_chr_from_gene_id(gene)[1]
            if anchor not in ("A","B","D"):
                anchor = db.parse_chr_from_gene_id(resolve_gene(gene))[1]
            modes = {"仅输入基因":(anchor,), "ABD 合测":("ABD",),"A、B、D 分别定量":("A","B","D"),
                     "合测和分别定量":("ABD","A","B","D")}[selection]
        elif assay in ("CDS","region"):
            templates,mapping = _single_targets(assay,kind,gene,cultivars)
            if not templates:
                return
            anchor = templates[0].sub
            modes = (anchor,)
        else:
            chrom = db.parse_chr_from_gene_id(resolve_gene(gene))
            if chrom=="unknown":
                raise ValueError("找不到对应的 A、B 或 D 亚基因组基因。")
            anchor = chrom[1]
            templates,mapping,_ = load_targets(gene,genomic=True,cultivars=cultivars)
            if any({t.sub for t in templates if t.cultivar==c}!=set("ABD") for c in cultivars):
                raise ValueError("缺少完整 ABD 注释或参考库，无法确认全部目标。")
            if hi:
                modes = ("ABD",)
                ref = next(t for t in templates if t.sub==anchor)
                st.caption(f"仅 Fielder · {ref.gene} · {ref.chrom} · {min(ref.first,ref.coordinate(len(ref.seq)-1)):,}–"
                           f"{max(ref.first,ref.coordinate(len(ref.seq)-1)):,}。一对引物合测 ABD，三组须两两可区分。")
                st.caption("结合部分 18–22 nt，优先 150–200 bp，最长 300 bp。待测区间每个位置距近侧结合引物 5′ 端 10–100 bp。")
                text = st.text_input("染色体坐标、起点-终点，或用 [ ] 标出待测区间",key="hitom_site")
                if not text.strip():
                    return
                if text==SCREENSHOT_REGION:
                    st.caption("示例为截图估读的 32 bp 区间，仅供演示。该区域存在额外匹配风险。")
                site = locate(ref,text)
                st.caption(f"已定位 {site[1]-site[0]} bp · 判别证据必须在引物及检测区间之外。")
            else:
                modes = (anchor,) if st.radio("检测目标",["仅输入基因","ABD 合测"],horizontal=True)=="仅输入基因" else ("ABD",)
                st.caption("短片段 150–500 bp。无野生型对照，不能据此判断外源整合。")
        _target_summary(templates,mapping)
        if assay in ("RT-qPCR","CDS"):
            paths = [p for p,_ in transcript_sources(cultivars)] + [LIBRARY]
            version = tuple((str(p),p.stat().st_mtime_ns,p.stat().st_size) for p in paths)
            background = "注释转录本"
        else:
            version = tuple(assembly(c) for c in cultivars)
            background = "全基因组（含未定位序列）"
        st.caption(f"严格筛查 · {background} · 检查至 {background_limit(templates,assay):,} bp · 每条引物最多 2 处替换。"
                   "额外完全或近似匹配均排除。坐标从 1 起，含两端。")
        args = (templates,modes,assay,anchor,site,version)
        if st.button("开始设计",type="primary"):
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
        st.error(f"U 级 · 未完成检查，不推荐引物。{error}")
