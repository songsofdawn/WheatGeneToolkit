"""Shared reference preparation UI and a status signal for GitHub Actions."""
import streamlit as st

from utils.cloud_genome import job
from utils.wheat_genome import reference_files

LABELS = {"CS": "中国春", "FLD": "Fielder"}


def missing(cultivars):
    result = []
    for cultivar in cultivars:
        try:
            reference_files(cultivar)
        except FileNotFoundError:
            result.append(cultivar)
    return result


def _show_status(cultivar):
    label = LABELS[cultivar]
    if not missing([cultivar]):
        st.success(f"{label} · 已就绪")
        return "READY"
    future, progress = job(cultivar, start=True)
    if future and future.done() and future.exception():
        st.error(f"{label} · 恢复失败，10 分钟后可自动重试。{future.exception()}")
        return "FAILED"
    phase, done, total = progress or ("等待核验", 0, 1)
    st.progress(done / total, text=f"{label} · {phase} · {done / total:.1%}")
    return "BUSY"


@st.fragment(run_every=5)
def reference_panel(cultivars):
    if not missing(cultivars):
        st.rerun()
    st.info("后台正在检查完整参考，缺失或损坏时自动恢复。每个品种首次下载约 4 GB。"
            "期间可切换页面，准备完成前不会推荐引物。")
    for cultivar in cultivars:
        _show_status(cultivar)


@st.fragment(run_every=10)
def render():
    st.header("参考基因组检查与恢复")
    st.caption("同一实例共享缓存。缺失或损坏时按品种依次恢复，可关闭页面。")
    states = {key: _show_status(key) for key in LABELS}
    st.text(f"WGT_REFS_V1 CS={states['CS']} FLD={states['FLD']}")
    st.link_button("返回引物设计", "?tool=qpcr")
