"""
SciLifeLab visual identity colors and UI helpers.

Brand palette (https://www.scilifelab.se/visual-identity):
  Lime  #A7C947  — main
  Teal  #045C64
  Aqua  #4C979F
  Grape #491F53  — accent (use sparingly)
"""
from __future__ import annotations

import matplotlib as mpl

LIME = "#A7C947"
TEAL = "#045C64"
AQUA = "#4C979F"
GRAPE = "#491F53"
WHITE = "#FFFFFF"
GRAY_LIGHT = "#F4F6F4"
GRAY_MID = "#6B7280"
GRAY_DARK = "#2D3436"

PALETTE = [TEAL, LIME, AQUA, GRAPE, "#7BA428", "#2E7D84"]

STREAMLIT_CSS = """
<style>
  @import url('https://fonts.googleapis.com/css2?family=Lato:wght@400;700&family=Lora:wght@400;600&display=swap');

  html, body, [class*="css"] {
    font-family: 'Lato', sans-serif;
  }

  .sl-banner {
    background: linear-gradient(135deg, __TEAL__ 0%, __AQUA__ 100%);
    padding: 1.25rem 1.5rem;
    border-radius: 8px;
    margin-bottom: 1rem;
    border-left: 6px solid __LIME__;
  }
  .sl-banner h1 {
    font-family: 'Lato', sans-serif;
    color: __WHITE__ !important;
    font-size: 1.75rem !important;
    font-weight: 700 !important;
    margin: 0 !important;
    padding: 0 !important;
  }
  .sl-banner p {
    font-family: 'Lora', serif;
    color: rgba(255,255,255,0.92) !important;
    margin: 0.35rem 0 0 0 !important;
    font-size: 0.95rem !important;
  }
  .sl-footer {
    color: __GRAY__;
    font-size: 0.8rem;
    margin-top: 2rem;
    padding-top: 0.75rem;
    border-top: 2px solid __LIME__;
  }

  [data-testid="stSidebar"] {
    background-color: __GRAY_BG__;
    border-right: 3px solid __LIME__;
  }
  [data-testid="stSidebar"] h1, [data-testid="stSidebar"] h2, [data-testid="stSidebar"] h3 {
    color: __TEAL__ !important;
  }

  div.stButton > button[kind="primary"] {
    background-color: __TEAL__;
    border: none;
    color: white;
    font-weight: 700;
  }
  div.stButton > button[kind="primary"]:hover {
    background-color: __AQUA__;
    border: none;
    color: white;
  }

  [data-testid="stMetricValue"] {
    color: __TEAL__;
  }
  [data-testid="stMetricLabel"] {
    color: __GRAY__;
  }

  h2, h3 {
    color: __TEAL__ !important;
  }
</style>
"""


def _build_streamlit_css() -> str:
    return (
        STREAMLIT_CSS.replace("__TEAL__", TEAL)
        .replace("__AQUA__", AQUA)
        .replace("__LIME__", LIME)
        .replace("__WHITE__", WHITE)
        .replace("__GRAY__", GRAY_MID)
        .replace("__GRAY_BG__", GRAY_LIGHT)
    )


def inject_streamlit_theme() -> None:
    import streamlit as st

    st.markdown(_build_streamlit_css(), unsafe_allow_html=True)


def render_header(title: str, subtitle: str) -> None:
    import streamlit as st

    st.markdown(
        '<div class="sl-banner"><h1>{}</h1><p>{}</p></div>'.format(title, subtitle),
        unsafe_allow_html=True,
    )


def render_footer() -> None:
    import streamlit as st

    st.markdown(
        '<div class="sl-footer">Bioce · Bayesian ensemble inference · '
        '<a href="https://www.scilifelab.se/" style="color:{teal};">SciLifeLab</a></div>'.format(
            teal=TEAL
        ),
        unsafe_allow_html=True,
    )


def apply_matplotlib_theme() -> None:
    mpl.rcParams.update({
        "axes.prop_cycle": mpl.cycler(color=PALETTE),
        "axes.edgecolor": GRAY_MID,
        "axes.labelcolor": GRAY_DARK,
        "axes.titlecolor": TEAL,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "figure.facecolor": WHITE,
        "axes.facecolor": WHITE,
        "grid.color": "#E5EBE5",
        "grid.alpha": 0.7,
        "font.family": "sans-serif",
        "font.sans-serif": ["Lato", "DejaVu Sans", "Arial"],
        "legend.framealpha": 0.9,
    })
