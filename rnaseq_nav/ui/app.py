"""
RNASeq Scout
Streamlit User Interface
Version 1.2

Purpose
-------
Provides a clean web interface for inspecting SRA accessions
through the RNASeq Scout API.

Supported accessions
--------------------
SRR...
SRX...
ERR...
ERX...
DRR...
DRX...

Exports
-------
JSON
PDF
"""

# ==========================================================
# Standard Library
# ==========================================================

import sys
import json
import os
import re
import uuid
import logging

from pathlib import Path
from dataclasses import asdict, is_dataclass
from io import BytesIO
from html import escape, unescape


# ==========================================================
# Make project root importable
# ==========================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


# ==========================================================
# Third-party
# ==========================================================

import streamlit as st
import pandas as pd


# ==========================================================
# UI ACCESSIBILITY AND TYPOGRAPHY
# ==========================================================

st.markdown(
    """
    <style>

    /* ------------------------------------------------------
       Global typography
       ------------------------------------------------------ */

    html,
    body,
    [class*="css"] {
        font-size: 16px;
    }

    .stApp {
        font-size: 16px;
    }

    /* ------------------------------------------------------
       Main content
       ------------------------------------------------------ */

    .main .block-container {
        padding-top: 0.5rem !important;
        padding-bottom: 0.5rem !important;
        max-width: 1500px !important;
        width: calc(100% - 2rem) !important;
        margin-left: auto !important;
        margin-right: auto !important;
        min-height: calc(100vh - 1rem);
        box-sizing: border-box;
        display: flex;
        flex-direction: column;
    }

    /* ------------------------------------------------------
       Section headings
       ------------------------------------------------------ */

    h1 {
        font-size: 2.2rem !important;
        line-height: 1.25 !important;
        font-weight: 700 !important;
    }

    h2 {
        font-size: 1.55rem !important;
        line-height: 1.3 !important;
        font-weight: 700 !important;
        margin-top: 1.5rem !important;
    }

    h3 {
        font-size: 1.2rem !important;
        line-height: 1.35 !important;
        font-weight: 650 !important;
    }

    /* ------------------------------------------------------
       Normal Streamlit text
       ------------------------------------------------------ */

    p,
    li,
    label,
    .stMarkdown,
    .stText,
    .stCaption {
        font-size: 16px;
        line-height: 1.55;
    }

    /* Streamlit theme-aware text colour */
    p,
    li,
    label,
    .stMarkdown,
    .stText,
    .stCaption,
    .stMetric label,
    .stMetric [data-testid="stMetricValue"] {
        color: var(--text-color) !important;
    }

    /* ------------------------------------------------------
       Metadata cards
       ------------------------------------------------------ */

    .metadata-card {
        background: var(--secondary-background-color) !important;
        border: 1px solid rgba(128, 128, 128, 0.28) !important;
        border-radius: 10px !important;
        padding: 14px 16px !important;
        margin: 7px 0 !important;
        min-height: 70px !important;
        box-sizing: border-box !important;
    }

    .metadata-card .small-label {
        color: var(--text-color) !important;
        opacity: 0.72 !important;
        font-size: 13px !important;
        line-height: 1.3 !important;
        font-weight: 600 !important;
        margin-bottom: 6px !important;
    }

    .metadata-card .small-value {
        color: var(--text-color) !important;
        font-size: 16px !important;
        line-height: 1.45 !important;
        font-weight: 500 !important;
        overflow-wrap: anywhere !important;
        word-break: break-word !important;
    }

    /* ------------------------------------------------------
       Metrics
       ------------------------------------------------------ */

    [data-testid="stMetric"] {
        background: var(--secondary-background-color) !important;
        border: 1px solid rgba(128, 128, 128, 0.25) !important;
        border-radius: 10px !important;
        padding: 12px 14px !important;
    }

    [data-testid="stMetricLabel"] {
        font-size: 14px !important;
        font-weight: 600 !important;
        color: var(--text-color) !important;
        opacity: 0.78 !important;
    }

    [data-testid="stMetricValue"] {
        font-size: 22px !important;
        line-height: 1.25 !important;
        font-weight: 700 !important;
        color: var(--text-color) !important;
    }

    /* ------------------------------------------------------
       Text input
       ------------------------------------------------------ */

    div[data-baseweb="input"] input {
        font-size: 17px !important;
        color: var(--text-color) !important;
    }

    div[data-baseweb="input"] {
        background: var(--secondary-background-color) !important;
    }

    /* ------------------------------------------------------
       Buttons
       ------------------------------------------------------ */

    .stButton > button,
    .stDownloadButton > button {
        font-size: 15px !important;
        font-weight: 600 !important;
        min-height: 42px !important;
        padding: 8px 18px !important;
    }

    /* ------------------------------------------------------
       Expander
       ------------------------------------------------------ */

    [data-testid="stExpander"] {
        border-color: rgba(128, 128, 128, 0.28) !important;
    }

    [data-testid="stExpander"] summary {
        font-size: 16px !important;
        font-weight: 600 !important;
        color: var(--text-color) !important;
    }

    /* ------------------------------------------------------
       Captions / secondary information
       ------------------------------------------------------ */

    [data-testid="stCaptionContainer"] {
        font-size: 14px !important;
        line-height: 1.45 !important;
    }

    /* ------------------------------------------------------
       Code / structured output
       ------------------------------------------------------ */

    pre,
    code {
        font-size: 14px !important;
        line-height: 1.5 !important;
    }

    /* ------------------------------------------------------
       Links
       ------------------------------------------------------ */

    a {
        font-size: inherit;
    }

    /* ------------------------------------------------------
       Improve readability on smaller screens
       ------------------------------------------------------ */

    @media (max-width: 768px) {

        h1 {
            font-size: 1.8rem !important;
        }

        h2 {
            font-size: 1.35rem !important;
        }

        h3 {
            font-size: 1.1rem !important;
        }

        p,
        li,
        .stMarkdown,
        .stText {
            font-size: 15px;
        }

        .metadata-card .small-value {
            font-size: 15px !important;
        }

        [data-testid="stMetricValue"] {
            font-size: 19px !important;
        }
    }

    </style>
    """,
    unsafe_allow_html=True,
)




# ==========================================================
# RNASeq Scout
# ==========================================================

from rnaseq_nav import RNASeqNavigator
from rnaseq_nav.batch import BatchConfig, BatchExecutor
from rnaseq_nav.clients.ena import ENAClient
from rnaseq_nav.exporters.sample_sheet import build_sample_sheet

from rnaseq_nav.usage.tracker import UsageTracker
from rnaseq_nav.ui.evidence_presentation import (
    analysis_plan_display,
    experimental_design_display,
    inspection_summary_planning_value,
    reanalysis_readiness_display,
)


@st.cache_data(ttl=3600, show_spinner=False)
def _cached_ena_file_report(run_accessions: tuple[str, ...]):
    """Cache public ENA file-report responses for one hour per run set."""
    return ENAClient().fetch_run_files(list(run_accessions))


# ==========================================================
# Experimental Design UI Helpers
# ==========================================================

def _design_evidence_status(value):
    """
    Convert a Layer 2 design value into a conservative
    presentation status.

    The UI must distinguish between:
        1. explicitly established evidence,
        2. explicitly unresolved / not-established information,
        3. empty information.

    A non-empty explanatory sentence is NOT automatically
    evidence. For example:

        "Replicate structure could not be established..."

    must remain "Not established".
    """

    value = clean_ui_value(value)

    if not value or value == "—":
        return "Not established"

    normalized = value.strip().lower()

    not_established_patterns = (
        "could not be established",
        "cannot be established",
        "can not be established",
        "not established",
        "unable to establish",
        "insufficient information",
        "not available",
        "not specified",
        "unknown",
        "no information",
    )

    if any(
        pattern in normalized
        for pattern in not_established_patterns
    ):
        return "Not established"

    return "Established from available metadata"


def _render_design_card(
    label,
    value,
    *,
    long=False,
):
    """
    Render one experimental-design finding together with
    its evidence status.

    This is presentation-only. It does not perform any
    scientific inference.
    """

    display_value = clean_ui_value(value)

    if not display_value:
        display_value = "Not established"

    status = _design_evidence_status(
        value
    )

    value_html = escape(
        display_value,
        quote=True,
    )

    status_html = escape(
        status,
        quote=True,
    )

    height = "118px" if long else "108px"

    st.html(
        f"""
<div style="
    border: 1px solid #d9e2ec;
    border-radius: 10px;
    padding: 14px 16px;
    margin-bottom: 10px;
    background: #ffffff;
    min-height: {height};
    box-sizing: border-box;
">
    <div style="
        font-size: 0.78rem;
        color: #58708f;
        margin-bottom: 7px;
    ">
        {escape(label, quote=True)}
    </div>

    <div style="
        font-size: 1.02rem;
        font-weight: 650;
        color: #102a56;
        line-height: 1.35;
        margin-bottom: 9px;
    ">
        {value_html}
    </div>

    <div style="
        font-size: 0.73rem;
        color: #58708f;
    ">
        Evidence status: <strong>{status_html}</strong>
    </div>
</div>
        """
    )


# ==========================================================
# HTML Rendering Helper
# ==========================================================

def render_html(html):
    """
    Render custom HTML without Markdown treating indentation
    as a code block.
    """
    lines = html.strip().splitlines()
    cleaned = "\n".join(line.strip() for line in lines)
    st.markdown(cleaned, unsafe_allow_html=True)



# ==========================================================
# Page Configuration
# ==========================================================

st.set_page_config(
    page_title="RNASeq Scout",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="collapsed",
)


# ==========================================================
# Global UI Styling
# ==========================================================

st.markdown(
    """
    <style>

    /* ======================================================
       GLOBAL APPLICATION
       ====================================================== */

    .stApp {
        background: #ffffff;
        color: #102a56;
    }

    .block-container {
        padding-top: 0.8rem !important;
        padding-bottom: 1rem !important;
        max-width: 1500px !important;
        width: calc(100% - 2rem) !important;
        margin-left: auto !important;
        margin-right: auto !important;
    }

    /* Improve readability in both Streamlit themes */
    html, body, [class*="css"] {
        font-family: "Segoe UI", Arial, sans-serif;
    }

    /* ======================================================
       TOP BRAND HEADER
       ====================================================== */

    .rna-header {
        width: 100%;
        min-height: 105px;
        display: flex;
        align-items: center;
        justify-content: space-between;
        padding: 8px 24px;
        box-sizing: border-box;
        background: linear-gradient(
            90deg,
            #edf6ff 0%,
            #ffffff 50%,
            #f7fbff 100%
        );
        border-bottom: 1px solid #d8e6f5;
        margin-bottom: 20px;
    }

    .rna-brand {
        display: flex;
        align-items: center;
        gap: 14px;
        min-width: 430px;
    }

    .rna-logo {
        width: 62px;
        height: 76px;
        display: flex;
        align-items: center;
        justify-content: center;
    }

    .rna-brand-text {
        line-height: 1.05;
    }

    .rna-title {
        font-size: 2.25rem;
        font-weight: 700;
        letter-spacing: -0.8px;
        color: #1260bd;
        white-space: nowrap;
    }

    .rna-title-green {
        color: #348545;
    }

    .rna-tagline {
        margin-top: 7px;
        font-size: 0.95rem;
        color: #315a8f;
        letter-spacing: 0.15px;
    }

    .rna-tagline span {
        margin: 0 7px;
        color: #6f91b7;
    }

    .rna-gateway {
        flex: 1;
        text-align: center;
        font-size: 1.15rem;
        color: #204d82;
        white-space: nowrap;
    }

    .rna-impact {
        display: flex;
        align-items: center;
        gap: 13px;
        min-width: 175px;
        justify-content: flex-end;
    }

    .rna-impact-divider {
        width: 1px;
        height: 75px;
        background: #b7c8da;
    }

    .rna-leaf {
        font-size: 3.4rem;
        line-height: 1;
        color: #399447;
        transform: rotate(-15deg);
    }

    .rna-impact-text {
        font-size: 0.92rem;
        line-height: 1.45;
        color: #102a56;
        font-weight: 500;
    }

    /* ======================================================
       SIDEBAR
       ====================================================== */

    section[data-testid="stSidebar"] {
        background: linear-gradient(
            180deg,
            #f5f9fe 0%,
            #edf5fc 100%
        );
        border-right: 1px solid #dbe7f3;
    }

    section[data-testid="stSidebar"] > div {
        padding-top: 0.7rem;
    }

    .sidebar-nav {
        margin-top: 4px;
    }

    .sidebar-item {
        display: flex;
        align-items: center;
        gap: 15px;
        padding: 12px 15px;
        margin: 4px 0;
        border-radius: 7px;
        font-size: 1rem;
        color: #102a56;
    }

    .sidebar-item-active {
        background: linear-gradient(
            90deg,
            #1674df,
            #1767ce
        );
        color: white;
        font-weight: 600;
    }

    .sidebar-icon {
        width: 28px;
        text-align: center;
        font-size: 1.25rem;
    }

    .sidebar-quote {
        margin-top: 290px;
        padding: 22px 18px;
        background: #edf6ff;
        border: 1px solid #dceaf7;
        border-radius: 9px;
        color: #173e72;
        text-align: center;
        font-family: Georgia, serif;
        font-style: italic;
        font-size: 1rem;
        line-height: 1.55;
    }

    /* ======================================================
       MAIN TITLE
       ====================================================== */

    .main-title {
        font-size: 2.15rem;
        font-weight: 700;
        line-height: 1.2;
        margin-bottom: 0.25rem;
        color: #102a56;
    }

    .main-title-blue {
        color: #1768c8;
    }

    .main-title-green {
        color: #348545;
    }

    .subtitle {
        font-size: 1.05rem;
        color: #173761;
        margin-bottom: 1.15rem;
    }

    /* ======================================================
       SECTION HEADINGS
       ====================================================== */

    .section-title {
        font-size: 1.4rem;
        font-weight: 700;
        line-height: 1.3;
        margin-top: 1.1rem;
        margin-bottom: 0.45rem;
        color: #102a56;
    }

    .section-description {
        font-size: 0.95rem;
        color: #31527b;
        margin-bottom: 1rem;
    }

    /* ======================================================
       CARDS
       ====================================================== */

    .metadata-card {
        background: #ffffff;
        border: 1px solid #d8e5f2;
        border-radius: 9px;
        padding: 15px 17px;
        margin-bottom: 12px;
        min-height: 105px;
        box-sizing: border-box;
        box-shadow: 0 1px 4px rgba(24, 66, 108, 0.04);
    }

    .metadata-label {
        font-size: 0.82rem;
        font-weight: 500;
        color: #31527b;
        margin-bottom: 7px;
        line-height: 1.3;
    }

    .metadata-value {
        font-size: 1rem;
        font-weight: 600;
        color: #102a56;
        line-height: 1.45;
        overflow-wrap: anywhere;
        word-break: break-word;
    }

    .metadata-card-long {
        min-height: 125px;
    }

    .metadata-value-long {
        font-size: 0.94rem;
        line-height: 1.55;
    }

    .accession-value {
        font-family: monospace;
        font-size: 1rem;
        letter-spacing: 0.2px;
    }

    .report-text {
        font-size: 1rem;
        line-height: 1.65;
        color: #172f52;
        margin-bottom: 1rem;
    }

    /* ======================================================
       INSPECTION SUMMARY
       ====================================================== */

    .inspection-summary {
        display: grid;
        grid-template-columns: repeat(3, minmax(0, 1fr));
        gap: 12px;
        margin: 0.25rem 0 1.1rem 0;
    }

    .inspection-summary-card {
        background: #f7fbff;
        border: 1px solid #d5e4f2;
        border-radius: 9px;
        padding: 13px 15px;
        min-height: 78px;
        box-sizing: border-box;
    }

    .inspection-summary-label {
        font-size: 0.78rem;
        font-weight: 600;
        color: #58708f;
        margin-bottom: 7px;
        line-height: 1.3;
    }

    .inspection-summary-value {
        font-size: 1rem;
        font-weight: 700;
        color: #102a56;
        line-height: 1.35;
        overflow-wrap: anywhere;
    }

    @media (max-width: 900px) {
        .inspection-summary {
            grid-template-columns: repeat(2, minmax(0, 1fr));
        }
    }

    @media (max-width: 600px) {
        .inspection-summary {
            grid-template-columns: 1fr;
        }
    }

    /* ======================================================
       INPUTS
       ====================================================== */

    div[data-baseweb="input"] {
        border-radius: 7px;
    }

    div[data-baseweb="input"] > div {
        background: #ffffff;
        border-color: #b9cee3;
    }

    input {
        color: #102a56 !important;
        font-size: 1.05rem !important;
    }

    /* ======================================================
       BUTTONS
       ====================================================== */

    .stButton > button,
    div.stDownloadButton > button {
        border-radius: 7px;
        min-height: 42px;
        font-size: 0.92rem;
        font-weight: 600;
    }

    .stButton > button {
        background: #176fd5;
        color: white;
        border: 1px solid #176fd5;
    }

    .stButton > button:hover {
        background: #125db6;
        border-color: #125db6;
        color: white;
    }

    div.stDownloadButton > button {
        background: #176fd5;
        color: white;
        border: 1px solid #176fd5;
    }

    /* ======================================================
       METRICS
       ====================================================== */

    [data-testid="stMetricLabel"] {
        font-size: 0.82rem;
        color: #31527b;
    }

    [data-testid="stMetricValue"] {
        font-size: 1.5rem;
        color: #102a56;
    }

    /* ======================================================
       EXPANDERS / TABLES
       ====================================================== */

    div[data-testid="stExpander"] {
        border-color: #d8e5f2;
        border-radius: 8px;
    }

    .stDataFrame {
        border: 1px solid #d8e5f2;
        border-radius: 8px;
    }

    /* ======================================================
       FOOTER
       ====================================================== */

    footer {
        visibility: hidden;
    }

    /* ======================================================
       Landing page spacing
       ====================================================== */

    .rna-header {
        flex-shrink: 0;
    }

    .rna-footer {
        flex-shrink: 0;
    }

    .main .block-container > div {
        flex-shrink: 0;
    }

    .main .element-container {
        margin-bottom: 0.35rem !important;
    }


    .rna-footer {
        margin-top: auto !important;
        flex-shrink: 0;
        width: 100%;
        min-height: 54px;
        margin-top: 25px;
        padding: 9px 24px;
        box-sizing: border-box;
        background: linear-gradient(
            90deg,
            #edf6ff,
            #f8fbff
        );
        border-top: 1px solid #d8e6f5;
        display: flex;
        align-items: center;
        justify-content: space-between;
        color: #173e72;
        font-size: 0.78rem;
    }

    .rna-footer-left {
        display: flex;
        align-items: center;
        gap: 12px;
    }

    .rna-footer-brand {
        color: #1768c8;
        font-weight: 700;
    }

    .rna-footer-divider {
        color: #9bb1c8;
    }

    .rna-footer-center {
        display: flex;
        align-items: center;
        gap: 9px;
    }

    .rna-footer-name {
        color: #102a56;
        font-weight: 700;
    }

    .rna-footer-right {
        color: #2f5d8e;
        font-family: Georgia, serif;
        font-style: italic;
        text-align: right;
    }

    /* ======================================================
       USAGE TRACKER
       ====================================================== */

    .rna-usage-tracker {
        position: fixed;
        left: 18px;
        bottom: 18px;
        z-index: 999999;
        padding: 9px 13px;
        border: 1px solid #d8e5f2;
        border-radius: 9px;
        background: rgba(255, 255, 255, 0.96);
        box-shadow: 0 2px 10px rgba(24, 66, 108, 0.12);
        color: #31527b;
        font-size: 0.78rem;
        line-height: 1.4;
        pointer-events: none;
        backdrop-filter: blur(5px);
    }

    .rna-usage-dot {
        display: inline-block;
        width: 7px;
        height: 7px;
        margin-right: 6px;
        border-radius: 50%;
        background: #348545;
        vertical-align: middle;
    }

    .rna-usage-count {
        color: #102a56;
        font-weight: 700;
    }

    .rna-usage-sub {
        margin-left: 13px;
        color: #58708f;
        font-size: 0.72rem;
    }


    /* ======================================================
       RESPONSIVE
       ====================================================== */

    @media (max-width: 1000px) {
        .rna-gateway {
            display: none;
        }

        .rna-brand {
            min-width: auto;
        }

        .rna-impact {
            min-width: auto;
        }

        .rna-title {
            font-size: 1.7rem;
        }

        .rna-footer {
            flex-direction: column;
            gap: 6px;
        }
    }

    </style>
    """,
    unsafe_allow_html=True,
)

# ==========================================================
# Landing-page visual system
# ==========================================================
#
# This layer is presentation-only. It does not alter the
# navigator, evidence logic, suitability logic, batch executor,
# reporting, or export behavior.
#

st.markdown(
    """
    <style>
    /* ------------------------------------------------------
       Clean application shell
       ------------------------------------------------------ */
    .stApp {
        background: #ffffff !important;
        color: #102a56 !important;
    }



    .block-container {
        max-width: 1320px !important;
        width: calc(100% - 3rem) !important;
        padding-top: 1.1rem !important;
        padding-bottom: 1.5rem !important;
        margin: 0 auto !important;
    }

    /* ------------------------------------------------------
       Hero
       ------------------------------------------------------ */
    .scout-hero {
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 32px;
        padding: 26px 30px 24px;
        margin-bottom: 24px;
        background: linear-gradient(135deg, #f4f9ff 0%, #ffffff 58%, #f5fbf6 100%);
        border: 1px solid #dbe8f5;
        border-radius: 18px;
        box-shadow: 0 4px 18px rgba(31, 76, 120, 0.06);
    }

    .scout-hero-left {
        display: flex;
        align-items: center;
        gap: 18px;
        min-width: 0;
    }

    .scout-hero-logo {
        width: 64px;
        height: 64px;
        flex: 0 0 64px;
        display: flex;
        align-items: center;
        justify-content: center;
        border-radius: 16px;
        background: #ffffff;
        border: 1px solid #dce9f5;
        box-shadow: 0 2px 8px rgba(31, 76, 120, 0.06);
    }

    .scout-brand {
        margin: 0;
        font-size: 2.25rem;
        line-height: 1.05;
        font-weight: 760;
        letter-spacing: -0.8px;
        color: #1768c8;
    }

    .scout-brand span {
        color: #348545;
    }

    .scout-tagline {
        margin-top: 7px;
        font-size: 0.93rem;
        color: #58708f;
        line-height: 1.45;
    }

    .scout-hero-message {
        max-width: 510px;
        text-align: right;
    }

    .scout-hero-message-title {
        font-size: 1.05rem;
        font-weight: 700;
        color: #102a56;
        margin-bottom: 5px;
    }

    .scout-hero-message-text {
        font-size: 0.9rem;
        line-height: 1.5;
        color: #58708f;
    }

    /* ------------------------------------------------------
       Five capability indicators
       ------------------------------------------------------ */
    .scout-capabilities {
        display: grid;
        grid-template-columns: repeat(5, minmax(0, 1fr));
        gap: 10px;
        margin: 0 0 28px;
    }

    .scout-capability {
        min-height: 76px;
        padding: 13px 14px;
        background: #ffffff;
        border: 1px solid #dce7f1;
        border-radius: 12px;
        box-sizing: border-box;
    }

    .scout-capability-number {
        font-size: 0.7rem;
        font-weight: 750;
        color: #1768c8;
        letter-spacing: 0.08em;
        text-transform: uppercase;
        margin-bottom: 5px;
    }

    .scout-capability-title {
        font-size: 0.88rem;
        font-weight: 680;
        color: #102a56;
        line-height: 1.25;
    }

    /* ------------------------------------------------------
       Primary workspace
       ------------------------------------------------------ */
    .scout-section-heading {
        font-size: 1.35rem;
        line-height: 1.25;
        font-weight: 720;
        color: #102a56;
        margin: 0 0 5px;
    }

    .scout-section-subtitle {
        font-size: 0.91rem;
        line-height: 1.5;
        color: #58708f;
        margin: 0 0 14px;
    }

    .scout-card {
        height: 100%;
        min-height: 285px;
        padding: 22px;
        background: #ffffff;
        border: 1px solid #d7e4ef;
        border-radius: 16px;
        box-shadow: 0 3px 14px rgba(31, 76, 120, 0.055);
        box-sizing: border-box;
    }

    .scout-card.primary {
        border-color: #c8dcf1;
        box-shadow: 0 5px 20px rgba(23, 104, 200, 0.08);
    }

    .scout-card-title {
        font-size: 1.12rem;
        font-weight: 720;
        color: #102a56;
        margin-bottom: 6px;
    }

    .scout-card-description {
        min-height: 48px;
        font-size: 0.88rem;
        line-height: 1.5;
        color: #58708f;
        margin-bottom: 14px;
    }

    .scout-supported {
        margin: 2px 0 12px;
        padding: 9px 11px;
        background: #f7fbff;
        border: 1px solid #e0ebf5;
        border-radius: 9px;
        color: #31527b;
        font-size: 0.78rem;
        line-height: 1.45;
    }

    .scout-supported strong {
        color: #102a56;
    }

    /* Inputs inside the workspace */
    .scout-workspace div[data-baseweb="input"] > div,
    .scout-workspace div[data-baseweb="textarea"] > div {
        background: #ffffff !important;
        border-color: #b9cee3 !important;
        border-radius: 9px !important;
    }

    .scout-workspace input,
    .scout-workspace textarea {
        font-size: 1.02rem !important;
        color: #102a56 !important;
    }

    .scout-workspace .stButton > button {
        min-height: 46px !important;
        border-radius: 9px !important;
        font-weight: 700 !important;
        font-size: 0.96rem !important;
    }

    /* ------------------------------------------------------
       Five explanatory cards
       ------------------------------------------------------ */
    .scout-provides {
        margin-top: 30px;
        padding-top: 4px;
    }

    .scout-provides-grid {
        display: grid;
        grid-template-columns: repeat(5, minmax(0, 1fr));
        gap: 10px;
        margin-top: 12px;
    }

    .scout-provides-card {
        min-height: 125px;
        padding: 16px;
        background: #fbfdff;
        border: 1px solid #dce7f1;
        border-radius: 12px;
        box-sizing: border-box;
    }

    .scout-provides-title {
        font-size: 0.9rem;
        font-weight: 700;
        color: #102a56;
        margin-bottom: 7px;
    }

    .scout-provides-text {
        font-size: 0.79rem;
        line-height: 1.5;
        color: #58708f;
    }

    /* ------------------------------------------------------
       Footer
       ------------------------------------------------------ */
    .scout-footer {
        margin-top: 34px;
        padding: 15px 0 5px;
        border-top: 1px solid #e0e9f2;
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 18px;
        color: #58708f;
        font-size: 0.76rem;
    }

    .scout-footer strong {
        color: #1768c8;
    }

    /* ------------------------------------------------------
       Responsive
       ------------------------------------------------------ */
    @media (max-width: 1000px) {
        .scout-capabilities,
        .scout-provides-grid {
            grid-template-columns: repeat(2, minmax(0, 1fr));
        }

        .scout-hero {
            align-items: flex-start;
        }

        .scout-hero-message {
            text-align: left;
        }
    }

    @media (max-width: 700px) {
        .block-container {
            width: calc(100% - 1.25rem) !important;
            padding-top: 0.6rem !important;
        }

        .scout-hero {
            flex-direction: column;
            padding: 20px;
        }

        .scout-brand {
            font-size: 1.85rem;
        }

        .scout-capabilities,
        .scout-provides-grid {
            grid-template-columns: 1fr;
        }

        .scout-card {
            min-height: auto;
        }

        .scout-footer {
            flex-direction: column;
            align-items: flex-start;
        }
    }
    </style>
    """,
    unsafe_allow_html=True,
)


# ==========================================================
# Helper Functions
# ==========================================================


def get_value(
    obj,
    attribute,
    default="—",
):
    """
    Safely retrieve a value from either an object or dictionary.
    """

    if obj is None:
        return default

    if isinstance(obj, dict):
        value = obj.get(attribute, default)

    else:
        value = getattr(
            obj,
            attribute,
            default,
        )

    if value is None:
        return default

    if value == "":
        return default

    return value


# ----------------------------------------------------------


def format_number(value):
    """
    Format numeric values with thousands separators.
    """

    if value is None:
        return "—"

    try:
        return f"{int(value):,}"

    except (
        TypeError,
        ValueError,
    ):
        return str(value)


# ----------------------------------------------------------


def object_to_dict(obj):
    """
    Convert dataclasses, objects, dictionaries,
    lists and tuples into JSON-compatible structures.
    """

    if obj is None:
        return None

    if is_dataclass(obj):

        data = asdict(obj)

        return {
            str(key): object_to_dict(value)
            for key, value in data.items()
        }

    if isinstance(obj, dict):

        return {
            str(key): object_to_dict(value)
            for key, value in obj.items()
        }

    if isinstance(obj, (list, tuple)):

        return [
            object_to_dict(item)
            for item in obj
        ]

    if hasattr(obj, "__dict__"):

        return {
            str(key): object_to_dict(value)
            for key, value in vars(obj).items()
        }

    return obj


# ----------------------------------------------------------


def clean_ui_value(value):
    """
    Convert a metadata value into clean plain text.

    This is the important fix for the current UI problem.

    Some values can arrive from upstream layers containing
    HTML fragments such as:

        <div class="small-value">
            SRX35160763
        </div>

    Those fragments must never be inserted directly into
    the Streamlit HTML.

    This function:
        1. Converts structured objects to text.
        2. Removes HTML tags.
        3. Decodes HTML entities.
        4. Normalizes whitespace.
    """

    if value is None:
        return "—"

    # Structured objects
    if isinstance(value, (dict, list, tuple)):

        try:

            text = json.dumps(
                value,
                ensure_ascii=False,
                default=str,
            )

        except Exception:

            text = str(value)

    else:

        text = str(value)

    # Decode entities first
    text = unescape(text)

    # Remove HTML tags
    text = re.sub(
        r"<[^>]+>",
        "",
        text,
    )

    # Normalize excessive whitespace
    text = re.sub(
        r"[ \t]+",
        " ",
        text,
    )

    text = re.sub(
        r"\n\s*\n+",
        "\n",
        text,
    )

    text = text.strip()

    if not text:
        return "—"

    return text


# ----------------------------------------------------------


def display_value(value):
    """
    Public formatting helper for UI/PDF output.
    """

    return clean_ui_value(value)


# ----------------------------------------------------------


def render_field(
    label,
    value,
    long=False,
    accession=False,
):
    """
    Render one clean metadata card.

    IMPORTANT:
    Values are HTML-escaped before insertion into the
    surrounding HTML. This prevents raw HTML fragments
    from appearing as code in the UI.
    """

    clean_label = clean_ui_value(label)
    clean_value = clean_ui_value(value)

    label_html = escape(
        clean_label,
        quote=True,
    )

    value_html = escape(
        clean_value,
        quote=True,
    )

    card_class = "metadata-card"

    if long:
        card_class += " metadata-card-long"

    value_class = "metadata-value"

    if long:
        value_class += " metadata-value-long"

    if accession:
        value_class += " accession-value"

    st.markdown(
        f"""
        <div class="{card_class}">
            <div class="metadata-label">
                {label_html}
            </div>
            <div class="{value_class}">
                {value_html}
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )


# ----------------------------------------------------------


def render_section_title(
    title,
    description=None,
):
    """
    Render a consistent section heading.
    """

    title_html = escape(
        clean_ui_value(title),
        quote=True,
    )

    st.markdown(
        f"""
        <div class="section-title">
            {title_html}
        </div>
        """,
        unsafe_allow_html=True,
    )

    if description:

        description_html = escape(
            clean_ui_value(description),
            quote=True,
        )

        st.markdown(
            f"""
            <div class="section-description">
                {description_html}
            </div>
            """,
            unsafe_allow_html=True,
        )


# ==========================================================
# Inspection Summary
# ==========================================================

def render_intelligence_details(result, tabs):
    """Render detailed evidence in the page, independently of PDF generation."""
    # ======================================================
    # Metadata Intelligence
    # ======================================================

    metadata_insight = getattr(
        result,
        "metadata_insight",
        None,
    )

    with tabs[1]:
        if metadata_insight is not None:

            render_section_title(
                "Metadata interpretation",
                "Interpretation of the available dataset metadata.",
            )

            col1, col2 = st.columns(2)

            with col1:

                render_field(
                    "Biological system",
                    get_value(
                        metadata_insight,
                        "biological_system",
                    ),
                )

                render_field(
                    "Study type",
                    get_value(
                        metadata_insight,
                        "study_type",
                    ),
                )

            with col2:

                render_field(
                    "Experimental focus",
                    get_value(
                        metadata_insight,
                        "experimental_focus",
                    ),
                    long=True,
                )

                render_field(
                    "Sequencing summary",
                    get_value(
                        metadata_insight,
                        "sequencing_summary",
                    ),
                    long=True,
                )

            observations = get_value(
                metadata_insight,
                "observations",
                [],
            )

            if observations:

                st.subheader(
                    "Observations"
                )

                for observation in observations:

                    st.markdown(
                        f"- {escape(clean_ui_value(observation))}",
                        unsafe_allow_html=True,
                    )


    # ======================================================
    # Modality / Workflow Intelligence
    # ======================================================

    modality_insight = getattr(
        result,
        "modality_insight",
        None,
    )

    with tabs[2]:
        if modality_insight is not None:

            render_section_title(
                "Which assay was used?",
                "Classification of the sequencing modality and its compatibility with conventional RNA-seq analysis.",
            )

            col1, col2, col3 = st.columns(3)

            with col1:

                render_field(
                    "Modality",
                    get_value(
                        modality_insight,
                        "modality",
                    ),
                )

            with col2:

                render_field(
                    "Workflow family",
                    get_value(
                        modality_insight,
                        "workflow_family",
                    ),
                )

            with col3:

                compatible = get_value(
                    modality_insight,
                    "rna_seq_compatible",
                    None,
                )

                if desk.decision(result)["tone"] == "review":
                    compatibility_label = "Uncertain"
                elif compatible is True:
                    compatibility_label = "Yes"
                elif compatible is False:
                    compatibility_label = "No"
                else:
                    compatibility_label = "Uncertain"

                st.metric(
                    "Conventional bulk RNA-seq compatible",
                    compatibility_label,
                )

            col1, col2 = st.columns(2)

            with col1:

                render_field(
                    "Library strategy",
                    get_value(
                        modality_insight,
                        "library_strategy",
                    ),
                )

                render_field(
                    "Library source",
                    get_value(
                        modality_insight,
                        "library_source",
                    ),
                )

            with col2:

                render_field(
                    "Library selection",
                    get_value(
                        modality_insight,
                        "library_selection",
                    ),
                )

                render_field(
                    "Compatibility status",
                    get_value(
                        modality_insight,
                        "compatibility_status",
                    ),
                )

            classification_confidence = clean_ui_value(
                get_value(
                    modality_insight,
                    "classification_confidence",
                )
            )

            st.metric(
                "Classification confidence",
                classification_confidence,
            )

            rationale = get_value(
                modality_insight,
                "rationale",
                "",
            )

            if rationale:

                st.subheader(
                    "Classification rationale"
                )

                st.markdown(
                    f"""
                    <div class="report-text">
                        {escape(clean_ui_value(rationale))}
                    </div>
                    """,
                    unsafe_allow_html=True,
                )

            # --------------------------------------------------
            # Metadata consistency
            # --------------------------------------------------
            #
            # A structured library strategy remains authoritative
            # for modality classification. If the experiment title
            # contains contradictory assay terminology, surface that
            # inconsistency explicitly without modifying the source
            # title or suitability score.

            title_strategy_conflict = get_value(
                modality_insight,
                "title_strategy_conflict",
                False,
            )

            conflict_description = get_value(
                modality_insight,
                "title_conflict_description",
                "",
            )

            if title_strategy_conflict:
                st.subheader(
                    "Metadata consistency"
                )

                st.warning(
                    clean_ui_value(
                        conflict_description
                    )
                    + " "
                    + "Structured library strategy is used for "
                    + "modality classification."
                )

            observed_evidence = get_value(
                modality_insight,
                "observed_evidence",
                [],
            )

            if observed_evidence:

                st.subheader(
                    "Observed evidence"
                )

                for evidence in observed_evidence:

                    st.markdown(
                        f"- {escape(clean_ui_value(evidence))}",
                        unsafe_allow_html=True,
                    )

            warnings = get_value(
                modality_insight,
                "warnings",
                [],
            )

            if warnings:

                st.subheader(
                    "Modality warnings"
                )

                for warning in warnings:

                    st.markdown(
                        f"- {escape(clean_ui_value(warning))}",
                        unsafe_allow_html=True,
                    )


    # ======================================================
    # Experimental Design Intelligence
    # ======================================================

    design_insight = getattr(
        result,
        "design_insight",
        None,
    )

    with tabs[3]:
        if design_insight is not None:

            design_display = experimental_design_display(
                modality_insight,
            )

            design_not_applicable = (
                design_display["show_design_warnings"] is False
            )

            if design_not_applicable:
                st.info(
                    design_display["interpretation"]
                )

            design_confidence = (
                design_display["status"]
                if design_not_applicable
                else clean_ui_value(
                    get_value(
                        design_insight,
                        "design_confidence",
                        "",
                    )
                )
            )

            if design_confidence == "Well characterized":
                design_subtitle = (
                    "Key elements of the experimental structure are "
                    "established from the available metadata."
                )
            elif design_confidence == "Substantially characterized":
                design_subtitle = (
                    "Several key elements of the experimental structure "
                    "are established, but the design is not fully resolved."
                )
            elif design_confidence == "Partially characterized":
                design_subtitle = (
                    "Some elements of the experimental structure are "
                    "established, but the design is incomplete."
                )
            elif design_confidence == "Insufficient information":
                design_subtitle = (
                    "The available metadata are insufficient to establish "
                    "the experimental structure."
                )
            else:
                design_subtitle = (
                    "Conventional bulk RNA-seq design was not assessed for this assay."
                    if design_not_applicable else "Experimental structure interpreted from the available metadata."
                )

            render_section_title(
                "Experimental Design",
                design_subtitle,
            )

            condition = get_value(
                design_insight,
                "condition",
                "",
            )

            control = get_value(
                design_insight,
                "control",
                "",
            )

            treatment = get_value(
                design_insight,
                "treatment",
                "",
            )

            time_point = get_value(
                design_insight,
                "time_point",
                "",
            )

            replicate_information = get_value(
                design_insight,
                "replicate_information",
                "",
            )

            # --------------------------------------------------
            # Primary design findings
            # --------------------------------------------------

            col1, col2, col3 = st.columns(3)

            with col1:
                _render_design_card(
                    "Condition",
                    condition,
                    long=True,
                )

            with col2:
                _render_design_card(
                    "Control",
                    control,
                    long=True,
                )

            with col3:
                _render_design_card(
                    "Treatment",
                    treatment,
                    long=True,
                )

            col1, col2 = st.columns(2)

            with col1:
                _render_design_card(
                    "Time point",
                    time_point,
                )

            with col2:
                _render_design_card(
                    "Replicate information",
                    replicate_information,
                    long=True,
                )

            # --------------------------------------------------
            # Overall design confidence
            # --------------------------------------------------

            st.metric(
                "Design confidence",
                design_confidence,
            )

            # --------------------------------------------------
            # Confidence explanation
            # --------------------------------------------------

            confidence_explanation = get_value(
                design_insight,
                "confidence_explanation",
                "",
            )

            if confidence_explanation and not design_not_applicable:
                st.subheader("Why this confidence?")
                st.markdown(
                    escape(clean_ui_value(confidence_explanation)),
                    unsafe_allow_html=True,
                )

            # --------------------------------------------------
            # Sample-level evidence
            # --------------------------------------------------

            sample_treatment = get_value(
                design_insight,
                "sample_treatment",
                "",
            )
            sample_time_point = get_value(
                design_insight,
                "sample_time_point",
                "",
            )

            sample_evidence = []
            sample_condition = get_value(design_insight, "sample_condition", "")
            if sample_condition:
                sample_evidence.append(("Candidate sample condition", sample_condition))
            for key, label in (("sample_control", "Observed sample control"),
                               ("sample_replicate_status", "Observed sample replicate"),
                               ("sample_time_context", "Meaning of timing label"),
                               ("sample_age", "Reported sample age"),
                               ("sample_developmental_stage", "Reported developmental stage")):
                value = get_value(design_insight, key, "")
                if value:
                    sample_evidence.append((label, value))
            if sample_treatment:
                sample_evidence.append(
                    ("Observed sample treatment", sample_treatment)
                )
            if sample_time_point:
                sample_evidence.append(
                    ("Reported timing or interval", sample_time_point)
                )

            if sample_evidence:
                st.subheader("BioSample-level observations")
                st.caption(
                    "These annotations describe the inspected BioSample. "
                    "They do not, by themselves, establish study-level "
                    "treatment groups or the complete experimental design."
                )

                evidence_columns = st.columns(len(sample_evidence))
                for column, (label, value) in zip(
                    evidence_columns, sample_evidence
                ):
                    with column:
                        _render_design_card(label, value, long=True)

            # --------------------------------------------------
            # Interpretation
            # --------------------------------------------------

            design_description = get_value(
                design_insight,
                "design_description",
                "",
            )

            if design_not_applicable:
                design_description = design_display["interpretation"]
            if design_description:

                st.subheader(
                    "Design interpretation"
                )

                st.markdown(
                    f"""
                    <div class="report-text">
                        {escape(clean_ui_value(design_description))}
                    </div>
                    """,
                    unsafe_allow_html=True,
                )

            # --------------------------------------------------
            # Warnings
            # --------------------------------------------------

            warnings = get_value(
                design_insight,
                "warnings",
                [],
            )

            if warnings and not design_not_applicable:

                st.subheader(
                    "Design warnings"
                )

                for warning in warnings:

                    st.markdown(
                        f"- {escape(clean_ui_value(warning))}",
                        unsafe_allow_html=True,
                    )

            # --------------------------------------------------
            # Missing information
            # --------------------------------------------------

            missing_information = get_value(
                design_insight,
                "missing_information",
                [],
            )

            if (
                missing_information
                and not design_not_applicable
            ):

                st.subheader(
                    "Information not established"
                )

                for item in missing_information:

                    st.markdown(
                        f"- {escape(clean_ui_value(item))}",
                        unsafe_allow_html=True,
                    )

    # ======================================================
    # Dataset Suitability
    # ======================================================

    suitability_insight = getattr(
        result,
        "suitability_insight",
        None,
    )

    with tabs[4]:
        if suitability_insight is not None:

            render_section_title(
                "Dataset Suitability",
                "Assessment of whether the available evidence supports downstream RNA-seq analysis.",
            )

            overall = clean_ui_value(
                get_value(
                    suitability_insight,
                    "overall",
                )
            )

            score = get_value(
                suitability_insight,
                "score",
                None,
            )

            col1, col2 = st.columns(2)

            with col1:

                st.metric(
                    "Overall assessment",
                    overall,
                )

            with col2:

                st.metric(
                    "Evidence strength (0–3)",
                    clean_ui_value(score),
                )

            st.caption(
                "Evidence strength reflects how much metadata supports "
                "suitability of conventional bulk RNA-seq use. A zero does not mean "
                "there is no evidence: explicit non-RNA assays can strongly support exclusion. It is not a "
                "percentage and should not be compared directly with "
                "the metadata validation score."
            )

            rationale = get_value(
                suitability_insight,
                "rationale",
                "",
            )

            if rationale:

                st.subheader(
                    "Rationale"
                )

                st.markdown(
                    f"""
                    <div class="report-text">
                        {escape(clean_ui_value(rationale))}
                    </div>
                    """,
                    unsafe_allow_html=True,
                )

            observed_evidence = get_value(
                suitability_insight,
                "observed_evidence",
                [],
            )

            if observed_evidence:

                st.subheader(
                    "Observed evidence"
                )

                for evidence in observed_evidence:

                    st.markdown(
                        f"- {escape(clean_ui_value(evidence))}",
                        unsafe_allow_html=True,
                    )

            warnings = get_value(
                suitability_insight,
                "warnings",
                [],
            )

            if warnings:

                st.subheader(
                    "Warnings"
                )

                for warning in warnings:

                    st.markdown(
                        f"- {escape(clean_ui_value(warning))}",
                        unsafe_allow_html=True,
                    )

            missing_information = get_value(
                suitability_insight,
                "missing_information",
                [],
            )

            if missing_information:

                st.subheader(
                    "Missing information"
                )

                for item in missing_information:

                    st.markdown(
                        f"- {escape(clean_ui_value(item))}",
                        unsafe_allow_html=True,
                    )


    # ======================================================
    # Reanalysis Readiness
    # ======================================================

    reanalysis_readiness = getattr(
        result,
        "reanalysis_readiness",
        None,
    )

    with tabs[4]:
        if reanalysis_readiness is not None:

            render_section_title(
                "Reanalysis Readiness",
                "Evidence-based assessment of whether the available metadata support defensible downstream reanalysis.",
            )

            verdict = clean_ui_value(
                get_value(
                    reanalysis_readiness,
                    "verdict",
                )
            )

            rationale = clean_ui_value(
                get_value(
                    reanalysis_readiness,
                    "rationale",
                    "",
                )
            )

            # --------------------------------------------------
            # Decision card
            # --------------------------------------------------

            verdict_html = escape(
                verdict,
                quote=True,
            )

            rationale_html = escape(
                rationale,
                quote=True,
            )

            st.html(
                f"""
    <div style="
        border: 1px solid rgba(128,128,128,0.30);
        border-radius: 10px;
        padding: 18px 20px;
        margin: 8px 0 20px 0;
    ">
        <div style="
            font-size: 0.78rem;
            font-weight: 600;
            text-transform: uppercase;
            letter-spacing: 0.08em;
            opacity: 0.70;
            margin-bottom: 6px;
    ">
            Readiness verdict
        </div>

        <div style="
            font-size: 1.45rem;
            font-weight: 700;
            margin-bottom: 10px;
    ">
            {verdict_html}
        </div>

        <div style="
            font-size: 0.95rem;
            line-height: 1.55;
    ">
            {rationale_html}
        </div>
    </div>
    """
            )

            # --------------------------------------------------
            # Study-level evidence snapshot
            # --------------------------------------------------

            experiment_at_glance = getattr(
                result,
                "experiment_at_glance",
                None,
            )

            landscape = getattr(
                result,
                "study_experimental_landscape",
                None,
            )

            if experiment_at_glance is not None or landscape is not None:

                st.subheader(
                    "Evidence snapshot"
                )

                snapshot_values = []

                if experiment_at_glance is not None:

                    experiment_count = get_value(
                        experiment_at_glance,
                        "experiment_count",
                        None,
                    )

                    run_count = get_value(
                        experiment_at_glance,
                        "run_count",
                        None,
                    )

                    if experiment_count is not None:
                        snapshot_values.append(
                            ("Experiments", experiment_count)
                        )

                    if run_count is not None:
                        snapshot_values.append(
                            ("Runs", run_count)
                        )

                if landscape is not None:

                    assay_counts = get_value(
                        landscape,
                        "assay_family_counts",
                        {},
                    )

                    contexts = get_value(
                        landscape,
                        "observed_contexts",
                        [],
                    )

                    if assay_counts:
                        snapshot_values.append(
                            ("Assay families", len(assay_counts))
                        )

                    if contexts:
                        snapshot_values.append(
                            ("Experimental contexts", len(contexts))
                        )

                if snapshot_values:

                    columns = st.columns(
                        len(snapshot_values)
                    )

                    for column, (label, value) in zip(
                        columns,
                        snapshot_values,
                    ):
                        with column:
                            st.metric(
                                label,
                                clean_ui_value(value),
                            )

            # --------------------------------------------------
            # Categorized evidence
            # --------------------------------------------------

            observed_evidence = get_value(
                reanalysis_readiness,
                "observed_evidence",
                [],
            )

            inferred_evidence = get_value(
                reanalysis_readiness,
                "inferred_evidence",
                [],
            )

            not_established = get_value(
                reanalysis_readiness,
                "not_established",
                [],
            )

            missing_information = get_value(
                reanalysis_readiness,
                "missing_information",
                [],
            )

            warnings = get_value(
                reanalysis_readiness,
                "warnings",
                [],
            )

            # --------------------------------------------------
            # Established evidence
            # --------------------------------------------------

            if observed_evidence:

                st.subheader(
                    "Established evidence"
                )

                for item in observed_evidence:

                    clean_item = escape(
                        clean_ui_value(item),
                        quote=True,
                    )

                    st.html(
                        f"""
    <div style="
        margin: 5px 0;
        padding: 7px 10px;
        border-left: 3px solid rgba(128,128,128,0.45);
        line-height: 1.45;
    ">
        ✓ {clean_item}
    </div>
    """
                    )

            # --------------------------------------------------
            # Inferred evidence
            # --------------------------------------------------

            if inferred_evidence:

                with st.expander(
                    "Inferred evidence",
                    expanded=False,
                ):

                    for item in inferred_evidence:

                        st.markdown(
                            f"- {escape(clean_ui_value(item))}",
                            unsafe_allow_html=True,
                        )

            # --------------------------------------------------
            # Modality-aware design evidence
            # --------------------------------------------------

            readiness_display = reanalysis_readiness_display(
                reanalysis_readiness,
                modality_insight,
            )

            if readiness_display["show_design_gap_evidence"]:

                # --------------------------------------------------
                # Not established
                # --------------------------------------------------

                if not_established:

                    st.subheader(
                        "Not established"
                    )

                    for item in not_established:

                        clean_item = escape(
                            clean_ui_value(item),
                            quote=True,
                        )

                        st.html(
                            f"""
    <div style="
        margin: 5px 0;
        padding: 7px 10px;
        border-left: 3px solid rgba(128,128,128,0.45);
        line-height: 1.45;
    ">
        ! {clean_item}
    </div>
    """
                        )

                # --------------------------------------------------
                # Missing information
                # --------------------------------------------------

                if missing_information:

                    st.subheader(
                        "Missing information"
                    )

                    for item in missing_information:

                        clean_item = escape(
                            clean_ui_value(item),
                            quote=True,
                        )

                        st.html(
                            f"""
    <div style="
        margin: 5px 0;
        padding: 7px 10px;
        border-left: 3px solid rgba(128,128,128,0.45);
        line-height: 1.45;
    ">
        ? {clean_item}
    </div>
    """
                        )

            elif readiness_display["explanation"]:

                st.info(
                    readiness_display["explanation"]
                )

            # --------------------------------------------------
            # Warnings
            # --------------------------------------------------

            if warnings:

                with st.expander(
                    f"Warnings ({len(warnings)})",
                    expanded=True,
                ):

                    for warning in warnings:

                        st.markdown(
                            f"- {escape(clean_ui_value(warning))}",
                            unsafe_allow_html=True,
                        )


    # ======================================================
    # Analysis Planning
    # ======================================================

    analysis_plan = getattr(
        result,
        "analysis_plan",
        None,
    )

    with tabs[5]:
        if analysis_plan is not None:

            render_section_title(
                "Analysis Plan",
                "A provisional analysis workflow derived from the available dataset evidence and modality assessment.",
            )

            col1, col2 = st.columns(2)

            with col1:

                render_field(
                    "Workflow",
                    get_value(
                        analysis_plan,
                        "workflow",
                    ),
                    long=True,
                )

                render_field(
                    "Alignment",
                    get_value(
                        analysis_plan,
                        "alignment",
                    ),
                )

                render_field(
                    "Quantification",
                    get_value(
                        analysis_plan,
                        "quantification",
                    ),
                )

            with col2:

                render_field(
                    "Differential analysis",
                    get_value(
                        analysis_plan,
                        "differential_analysis",
                    ),
                    long=True,
                )

                render_field(
                    "Design formula",
                    get_value(
                        analysis_plan,
                        "design_formula",
                    ),
                    long=True,
                )

                render_field(
                    "Replicate status",
                    get_value(
                        analysis_plan,
                        "replicate_status",
                    ),
                    long=True,
                )

            plan_display = analysis_plan_display(
                analysis_plan,
                modality_insight,
            )

            st.metric(
                plan_display["label"],
                plan_display["value"],
            )

            if plan_display["explanation"]:
                st.caption(
                    plan_display["explanation"]
                )

            rationale = get_value(
                analysis_plan,
                "rationale",
                "",
            )

            if rationale:

                st.subheader(
                    "Planning rationale"
                )

                st.markdown(
                    f"""
                    <div class="report-text">
                        {escape(clean_ui_value(rationale))}
                    </div>
                    """,
                    unsafe_allow_html=True,
                )

            recommendations = get_value(
                analysis_plan,
                "recommendations",
                [],
            )

            if recommendations:

                st.subheader(
                    "Recommendations"
                )

                for recommendation in recommendations:

                    st.markdown(
                        f"- {escape(clean_ui_value(recommendation))}",
                        unsafe_allow_html=True,
                    )

            warnings = get_value(
                analysis_plan,
                "warnings",
                [],
            )

            if warnings:

                st.subheader(
                    "Analysis warnings"
                )

                for warning in warnings:

                    st.markdown(
                        f"- {escape(clean_ui_value(warning))}",
                        unsafe_allow_html=True,
                    )


    # ======================================================
    # Study Experimental Landscape
    # ======================================================
    #
    # Descriptive study-level summary of observed assay
    # families and experimental context labels.
    #
    # This section does not infer controls, treatments,
    # biological replicates, time points, or statistical
    # contrasts.

    study_experimental_landscape = get_value(
        result,
        "study_experimental_landscape",
        None,
    )

    with tabs[1]:
        if study_experimental_landscape is not None:

            render_section_title(
                "Study Experimental Landscape",
                "Observed assay families and experimental contexts across the study.",
            )

            assay_family_counts = get_value(
                study_experimental_landscape,
                "assay_family_counts",
                {},
            )

            context_counts = get_value(
                study_experimental_landscape,
                "context_counts",
                {},
            )

            assay_context_counts = get_value(
                study_experimental_landscape,
                "assay_context_counts",
                {},
            )

            warnings = get_value(
                study_experimental_landscape,
                "warnings",
                [],
            )

            # --------------------------------------------------
            # Assay Families
            # --------------------------------------------------

            st.subheader("Assay Families")

            if assay_family_counts:

                assay_columns = st.columns(
                    min(len(assay_family_counts), 4)
                )

                for index, (assay, count) in enumerate(
                    assay_family_counts.items()
                ):

                    with assay_columns[
                        index % len(assay_columns)
                    ]:

                        st.metric(
                            clean_ui_value(assay),
                            clean_ui_value(count),
                        )

            else:

                st.info(
                    "No assay-family information was observed."
                )

            # --------------------------------------------------
            # Experimental Contexts
            # --------------------------------------------------

            st.subheader("Experimental Contexts")

            if context_counts:

                context_columns = st.columns(
                    min(len(context_counts), 4)
                )

                for index, (context, count) in enumerate(
                    context_counts.items()
                ):

                    with context_columns[
                        index % len(context_columns)
                    ]:

                        st.metric(
                            clean_ui_value(context),
                            clean_ui_value(count),
                        )

            else:

                st.info(
                    "No experimental-context labels were observed."
                )

            # --------------------------------------------------
            # Assay × Context
            # --------------------------------------------------

            st.subheader("Assay × Context")

            if assay_context_counts:

                for assay, contexts in assay_context_counts.items():

                    st.markdown(
                        f"**{clean_ui_value(assay)}**"
                    )

                    if contexts:

                        context_columns = st.columns(
                            min(len(contexts), 4)
                        )

                        for index, (context, count) in enumerate(
                            contexts.items()
                        ):

                            with context_columns[
                                index % len(context_columns)
                            ]:

                                st.metric(
                                    clean_ui_value(context),
                                    clean_ui_value(count),
                                )

                    else:

                        st.write(
                            "No observed context labels."
                        )

            else:

                st.info(
                    "No assay × context information was observed."
                )

            # --------------------------------------------------
            # Warnings
            # --------------------------------------------------

            if warnings:

                with st.expander(
                    "Landscape warnings",
                    expanded=False,
                ):

                    for warning in warnings:

                        st.warning(
                            clean_ui_value(warning)
                        )




def build_pdf(
    result,
    accession,
    files="File listings not checked.",
):
    """
    Build a PDF inspection report.

    Returns
    -------
    bytes
        PDF document bytes.
    """

    try:

        from reportlab.lib import colors

        from reportlab.lib.enums import TA_CENTER

        from reportlab.lib.pagesizes import A4

        from reportlab.lib.styles import (
            getSampleStyleSheet,
            ParagraphStyle,
        )

        from reportlab.lib.units import mm

        from reportlab.platypus import (
            SimpleDocTemplate,
            Paragraph,
            Spacer,
            Table,
            TableStyle,
            LongTable,
        )

    except ImportError as exc:

        raise RuntimeError(
            "PDF export requires reportlab. "
            "Install it with: pip install reportlab"
        ) from exc


    # ======================================================
    # Extract objects
    # ======================================================

    report = getattr(
        result,
        "report",
        None,
    )

    metadata = getattr(
        result,
        "metadata",
        None,
    )

    validation = getattr(
        result,
        "validation",
        None,
    )

    experiment_at_glance = getattr(
        result,
        "experiment_at_glance",
        None,
    )

    normalization = getattr(
        result,
        "normalization",
        None,
    )


    # ======================================================
    # Dataset identity
    # ======================================================

    input_accession = str(
        get_value(result, "accession", "") or accession or ""
    ).strip().upper()
    accession_prefix = input_accession.rstrip("0123456789")
    record_types = {
        "GSE": "GEO Series",
        "GSM": "GEO Sample",
        "SRR": "SRA Run",
        "ERR": "SRA Run",
        "DRR": "SRA Run",
        "SRX": "SRA Experiment",
        "ERX": "SRA Experiment",
        "DRX": "SRA Experiment",
        "SRP": "SRA Study",
        "ERP": "SRA Study",
        "DRP": "SRA Study",
        "PRJNA": "BioProject",
        "PRJEB": "BioProject",
        "PRJDB": "BioProject",
    }
    input_record_type = record_types.get(accession_prefix, "Repository accession")

    metadata_run_accession = get_value(get_value(metadata, "run", None), "accession", "")
    run = clean_ui_value(
        metadata_run_accession if input_record_type == "SRA Run" else ""
    )

    study = clean_ui_value(
        get_value(
            report,
            "study",
        )
    )

    experiment = clean_ui_value(
        get_value(
            report,
            "experiment",
        )
    )

    organism = clean_ui_value(
        get_value(
            report,
            "organism",
        )
    )

    project = clean_ui_value(
        get_value(
            report,
            "project",
        )
    )


    # ======================================================
    # BioSample
    # ======================================================

    sample_object = get_value(metadata, "sample", None)
    biosample_evidence = get_value(result, "study_biosample_evidence", None)
    biosample_evidence_records = list(
        get_value(biosample_evidence, "samples", []) or []
    )
    biosample_evidence_by_accession = {
        str(get_value(item, "biosample_accession", "") or "").strip().upper(): item
        for item in biosample_evidence_records
        if str(get_value(item, "biosample_accession", "") or "").strip()
    }
    sample_records = list(
        get_value(experiment_at_glance, "study_experiments", []) or []
    )
    if not sample_records:
        sample_records = list(get_value(metadata, "study_experiments", []) or [])
    if not sample_records and sample_object is not None:
        sample_records = [{
            "sample_accession": get_value(sample_object, "accession", ""),
            "biosample_accession": get_value(sample_object, "biosample", ""),
            "experiment_accession": get_value(get_value(metadata, "experiment", None), "accession", ""),
            "run_accessions": [
                get_value(detail, "accession", "")
                for detail in (get_value(metadata, "run_details", []) or [])
            ] or [metadata_run_accession],
            "organism": get_value(sample_object, "organism", ""),
            "library_strategy": get_value(get_value(metadata, "experiment", None), "library_strategy", ""),
            "sample_attributes": get_value(sample_object, "attributes", []) or [],
            "run_details": get_value(metadata, "run_details", []) or [],
        }]
        sample_records = [
            record for record in sample_records
            if any(record.get(key) for key in ("sample_accession", "biosample_accession", "organism"))
        ]

    def _unique_record_values(values):
        return list(dict.fromkeys(
            str(value).strip()
            for value in values
            if value is not None and str(value).strip()
        ))

    sample_accessions = _unique_record_values(
        [get_value(item, "sample_accession", "") for item in sample_records]
        + [get_value(sample_object, "accession", "")]
    )
    biosample_accessions = _unique_record_values(
        [get_value(item, "biosample_accession", "") for item in sample_records]
        + [get_value(sample_object, "biosample", "")]
    )
    experiment_accessions = _unique_record_values(
        [get_value(item, "experiment_accession", "") for item in sample_records]
        + [get_value(get_value(metadata, "experiment", None), "accession", "")]
    )
    run_accessions = _unique_record_values(
        [
            run_accession
            for item in sample_records
            for run_accession in (get_value(item, "run_accessions", []) or [])
        ]
        + [get_value(get_value(metadata, "run", None), "accession", "")]
        + [get_value(detail, "accession", "") for detail in (get_value(metadata, "run_details", []) or [])]
    )
    organisms = _unique_record_values(
        [get_value(item, "organism", "") for item in sample_records]
        + [get_value(sample_object, "organism", "")]
    )
    coverage_warnings = list(get_value(result, "retrieval_warnings", []) or [])
    coverage_warnings.extend(
        get_value(experiment_at_glance, "retrieval_warnings", []) or []
    )
    coverage_warnings.extend(
        get_value(biosample_evidence, "warnings", []) or []
    )


    # ======================================================
    # Experiment information
    # ======================================================

    title = clean_ui_value(
        get_value(
            report,
            "title",
        )
    )

    study_description = clean_ui_value(
        get_value(
            experiment_at_glance,
            "study_description",
            "",
        )
        or get_value(get_value(metadata, "study", None), "description", "")
    )

    strategy = clean_ui_value(
        get_value(
            report,
            "strategy",
        )
    )

    layout = clean_ui_value(
        get_value(
            report,
            "layout",
        )
    )

    sequencing_description = clean_ui_value(
        get_value(
            report,
            "sequencing",
        )
    )


    # ======================================================
    # Sequencing
    # ======================================================

    platform = clean_ui_value(
        get_value(
            report,
            "platform",
        )
    )

    instrument = clean_ui_value(
        get_value(
            report,
            "instrument",
        )
    )


    # ======================================================
    # Statistics
    # ======================================================

    total_spots = get_value(
        report,
        "total_spots",
        None,
    )

    total_bases = get_value(
        report,
        "total_bases",
        None,
    )

    run_details_by_accession = {}
    for run_detail in get_value(metadata, "run_details", []) or []:
        run_id = str(get_value(run_detail, "accession", "") or "").strip().upper()
        if run_id:
            run_details_by_accession[run_id] = run_detail
    for sample_record in sample_records:
        for run_detail in get_value(sample_record, "run_details", []) or []:
            run_id = str(get_value(run_detail, "accession", "") or "").strip().upper()
            if run_id:
                run_details_by_accession[run_id] = run_detail
    direct_run_id = str(
        get_value(get_value(metadata, "run", None), "accession", "") or ""
    ).strip().upper()
    if direct_run_id:
        run_details_by_accession.setdefault(direct_run_id, {
            "accession": direct_run_id,
            "total_spots": total_spots,
            "total_bases": total_bases,
        })
    for run_id in run_accessions:
        run_details_by_accession.setdefault(run_id, {"accession": run_id})

    def _summarize_run_stat(field_name, fallback):
        values = []
        for detail in run_details_by_accession.values():
            value = get_value(detail, field_name, None)
            try:
                number = int(value) if value is not None else None
            except (TypeError, ValueError):
                number = None
            if number is not None and number >= 0:
                values.append(number)
        if values:
            count_text = (
                f"across {len(values)} runs"
                if len(values) == len(run_details_by_accession)
                else f"reported for {len(values)} of {len(run_details_by_accession)} runs"
            )
            return f"{sum(values):,} ({count_text})"
        if fallback is not None:
            return format_number(fallback)
        return "Not reported for retrieved runs"

    spots_summary = _summarize_run_stat("total_spots", total_spots)
    bases_summary = _summarize_run_stat("total_bases", total_bases)


    # ======================================================
    # Public status
    # ======================================================

    public = "—"

    # GEO Series records represent public study-level records.
    # They should not be forced through SRA run-level public status.
    if input_accession.startswith(("GSE", "GSM")):
        public = "Yes (GEO)"

    if public == "—" and metadata is not None:
        study_object = get_value(
            metadata,
            "study",
            None,
        )

        study_accession = get_value(
            study_object,
            "accession",
            "",
        )

        if str(study_accession).upper().startswith("GSE"):
            public = "Yes (GEO)"

    if metadata is not None and public == "—":

        run_object = get_value(
            metadata,
            "run",
            None,
        )

        public_value = get_value(
            run_object,
            "public",
            None,
        )

        if public_value is not None:

            if isinstance(
                public_value,
                bool,
            ):

                public = (
                    "Yes"
                    if public_value
                    else "No"
                )

            else:

                public = str(
                    public_value
                )

    public = clean_ui_value(public)


    # ======================================================
    # Quality
    # ======================================================

    validation_score = clean_ui_value(
        get_value(
            report,
            "validation_score",
            None,
        )
    )

    normalization_changes = clean_ui_value(
        get_value(
            report,
            "normalization_changes",
            None,
        )
    )


    # ======================================================
    # Report text
    # ======================================================

    summary = clean_ui_value(
        get_value(
            report,
            "summary",
            "",
        )
    )

    sequencing = clean_ui_value(
        get_value(
            report,
            "sequencing",
            "",
        )
    )

    strengths = get_value(
        report,
        "strengths",
        [],
    )

    limitations = get_value(
        report,
        "limitations",
        [],
    )

    if strengths is None:
        strengths = []

    if limitations is None:
        limitations = []


    # ======================================================
    # PDF document
    # ======================================================

    buffer = BytesIO()

    document = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        rightMargin=16 * mm,
        leftMargin=16 * mm,
        topMargin=16 * mm,
        bottomMargin=16 * mm,
        title=(
            f"{accession} - "
            "RNASeq Scout Report"
        ),
        author="RNASeq Scout",
    )


    # ======================================================
    # PDF styles
    # ======================================================

    styles = getSampleStyleSheet()

    title_style = ParagraphStyle(
        "RNASeqReportTitle",
        parent=styles["Title"],
        fontSize=20,
        leading=24,
        alignment=TA_CENTER,
        spaceAfter=8,
    )

    section_style = ParagraphStyle(
        "RNASeqReportSection",
        parent=styles["Heading2"],
        fontSize=14,
        leading=18,
        spaceBefore=10,
        spaceAfter=6,
    )

    body_style = ParagraphStyle(
        "RNASeqReportBody",
        parent=styles["BodyText"],
        fontSize=9,
        leading=12,
    )

    heading_style = ParagraphStyle(
        "RNASeqReportHeading",
        parent=styles["Heading3"],
        fontSize=11,
        leading=14,
        spaceBefore=5,
        spaceAfter=4,
    )


    # ======================================================
    # Story
    # ======================================================

    story = []


    # ======================================================
    # PDF title
    # ======================================================

    story.append(
        Paragraph(
            "RNASeq Scout",
            title_style,
        )
    )

    story.append(
        Paragraph(
            (
                "Dataset inspection report: "
                f"{escape(str(accession))}"
            ),
            body_style,
        )
    )

    story.append(Spacer(1, 8))


    # ======================================================
    # PDF table helper
    # ======================================================

    def add_table(rows):

        table_rows = []

        for label, value in rows:

            label_text = clean_ui_value(
                label
            )

            value_text = _format_report_value(value)

            table_rows.append(
                [
                    Paragraph(
                        f"<b>{escape(label_text)}</b>",
                        body_style,
                    ),
                    Paragraph(
                        escape(value_text).replace(
                            "\n",
                            "<br/>",
                        ),
                        body_style,
                    ),
                ]
            )

        table = Table(
            table_rows,
            colWidths=[
                52 * mm,
                122 * mm,
            ],
        )

        table.setStyle(
            TableStyle(
                [
                    (
                        "GRID",
                        (0, 0),
                        (-1, -1),
                        0.4,
                        colors.grey,
                    ),
                    (
                        "VALIGN",
                        (0, 0),
                        (-1, -1),
                        "TOP",
                    ),
                    (
                        "LEFTPADDING",
                        (0, 0),
                        (-1, -1),
                        6,
                    ),
                    (
                        "RIGHTPADDING",
                        (0, 0),
                        (-1, -1),
                        6,
                    ),
                    (
                        "TOPPADDING",
                        (0, 0),
                        (-1, -1),
                        5,
                    ),
                    (
                        "BOTTOMPADDING",
                        (0, 0),
                        (-1, -1),
                        5,
                    ),
                ]
            )
        )

        story.append(table)

        story.append(
            Spacer(
                1,
                8,
            )
        )

    def _format_report_value(value):
        """Render nested metadata as compact readable text, never JSON."""
        if value is None:
            return "Not reported"
        if isinstance(value, bool):
            return "Yes" if value else "No"
        if isinstance(value, dict):
            parts = [
                f"{str(key).replace('_', ' ')}: {_format_report_value(item)}"
                for key, item in value.items()
                if item not in (None, "", [], {})
            ]
            return "; ".join(parts) if parts else "Not reported"
        if isinstance(value, (list, tuple, set)):
            parts = [
                _format_report_value(item)
                for item in value
                if item not in (None, "", [], {})
            ]
            return "; ".join(part for part in parts if part) or "Not reported"
        text = clean_ui_value(value).strip()
        # Remove XML-forbidden control bytes that can appear in repository
        # text and make ReportLab's Paragraph parser fail.
        text = re.sub(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]", " ", text)
        return text if text and text != "—" else "Not reported"

    # The report starts with the answer a researcher came for, then
    # presents the record details and evidence behind that answer.
    story.append(Paragraph("At a glance", section_style))
    modality = get_value(result, "modality_insight", None)
    compatible = get_value(modality, "rna_seq_compatible", None)

    suitability = get_value(result, "suitability_insight", None)
    readiness = get_value(result, "reanalysis_readiness", None)
    record_counts = []
    if sample_records:
        total_records = get_value(experiment_at_glance, "total_experiment_count", None)
        truncated = bool(get_value(experiment_at_glance, "experiments_truncated", False))
        if input_record_type == "GEO Series":
            record_label = "GEO sample records"
        elif input_record_type == "SRA Study":
            record_label = "SRA experiment records"
        else:
            record_label = "sample records"
        record_count_text = (
            f"{len(sample_records)} of {total_records} {record_label} retrieved"
            if truncated and total_records is not None
            else f"{len(sample_records)} {record_label} retrieved"
        )
        record_counts.append(record_count_text)
    if biosample_accessions:
        record_counts.append(f"{len(biosample_accessions)} unique BioSamples")
    if biosample_evidence is not None:
        retrieved_biosamples = get_value(biosample_evidence, "retrieved_biosample_count", 0)
        total_biosamples = get_value(biosample_evidence, "unique_biosample_count", 0)
        record_counts.append(
            f"BioSample details retrieved for {retrieved_biosamples} of {total_biosamples}"
        )
    if experiment_accessions:
        record_counts.append(f"{len(experiment_accessions)} linked SRA experiments")
    if run_accessions:
        record_counts.append(f"{len(run_accessions)} linked runs")
    if not record_counts:
        record_counts.append("Study-level sample records were not retrieved")
    experiment_record_value = experiment
    if sample_records and input_record_type in ("GEO Series", "SRA Study"):
        experiment_record_value = (
            f"{len(experiment_accessions)} linked experiment(s); see sample table"
            if experiment_accessions
            else "Not reported"
        )
    elif not experiment_record_value or experiment_record_value == "—":
        experiment_record_value = (
            f"{len(experiment_accessions)} linked experiment(s); see sample table"
            if experiment_accessions
            else "Not reported"
        )
    run_record_value = run
    if input_record_type != "SRA Run" and run_accessions:
        run_record_value = f"{len(run_accessions)} linked run(s); see sample table"
    elif not run_record_value or run_record_value == "—":
        run_record_value = (
            f"{len(run_accessions)} linked run(s); see sample table"
            if run_accessions
            else "Not reported"
        )

    from rnaseq_nav.ui.workspace import decision, checks
    from reportlab.platypus import PageBreak
    verdict = decision(result)
    story.append(Paragraph(escape(verdict["Bulk assessment"]), heading_style))
    story.append(Paragraph("Conventional bulk RNA-seq compatible? " +
                           {"yes": "Yes", "review": "Uncertain"}.get(verdict["tone"], "No"), body_style))
    add_table([
        ("Input record", f"{input_accession} ({input_record_type})"),
        ("Dataset title", title),
        ("Assay", verdict["Assay"]),
        ("Bulk RNA-seq compatibility", verdict["Bulk assessment"]),
        ("Suitability", verdict["Suitability"]),
        ("Reanalysis readiness", verdict["Readiness"]),
        ("Records retrieved", "; ".join(record_counts)),
        ("Raw files", files),
        ("Next step", verdict["Next step"]),
    ])
    story.append(Paragraph("This screen uses repository metadata. A representative library may not describe the full study. Read quality has not been assessed.", body_style))
    story.append(Paragraph("Evidence to review", heading_style))
    for reason in (get_value(modality, "observed_evidence", []) or [])[:3]:
        story.append(Paragraph(escape(_format_report_value(reason)), body_style))
    if verdict["tone"] == "other":
        story.append(Paragraph("A specialised assay may still be useful for its intended purpose.", body_style))
    story.append(PageBreak())
    story.append(Paragraph("Before choosing a comparison", section_style))
    add_table([(r["Field"], str(r["Scout summary"]) + " | Check " + r["Where to check"].lower()) for r in checks(result)])
    if summary and summary != "—":
        story.append(Paragraph("Summary", heading_style))
        story.append(Paragraph(escape(_format_report_value(summary)).replace("\n", "<br/>"), body_style))
        story.append(Spacer(1, 6))


    # ======================================================
    # Dataset Overview
    # ======================================================

    story.append(
        Paragraph(
            "Repository records",
            section_style,
        )
    )

    add_table(
        [
            ("Input accession", input_accession),
            ("Record type", input_record_type),
            ("GEO Series / study", study),
            ("SRA experiment(s)", experiment_record_value),
            ("SRA run(s)", run_record_value),
            ("BioProject", project),
            ("Repository sample records", f"{len(sample_accessions)} identified"),
            ("Unique BioSamples", f"{len(biosample_accessions)} identified"),
            ("Organism(s)", "; ".join(organisms) or organism),
        ]
    )


    # ======================================================
    # Experiment Information
    # ======================================================

    story.append(
        Paragraph(
            "Experiment Information",
            section_style,
        )
    )

    add_table(
        [
            (
                "Experiment title",
                title,
            ),
            (
                "Library strategy",
                strategy,
            ),
            (
                "Layout",
                layout,
            ),
            (
                "Sequencing description",
                sequencing_description,
            ),
        ]
    )


    # ======================================================
    # Sequencing Information
    # ======================================================

    story.append(
        Paragraph(
            "Sequencing Information",
            section_style,
        )
    )

    add_table(
        [
            (
                "Platform",
                platform,
            ),
            (
                "Instrument",
                instrument,
            ),
            (
                "Layout",
                layout,
            ),
        ]
    )


    # ======================================================
    # Dataset Statistics
    # ======================================================

    story.append(
        Paragraph(
            "Dataset Statistics",
            section_style,
        )
    )

    add_table(
        [
            (
                "Reported spots",
                spots_summary,
            ),
            (
                "Reported bases",
                bases_summary,
            ),
            (
                "Runs with per-run counts",
                f"{sum(get_value(detail, 'total_spots', None) is not None for detail in run_details_by_accession.values())} of {len(run_details_by_accession)} for spots; "
                f"{sum(get_value(detail, 'total_bases', None) is not None for detail in run_details_by_accession.values())} of {len(run_details_by_accession)} for bases"
                if run_details_by_accession
                else "No linked SRA run counts were retrieved",
            ),
            (
                "Public",
                public,
            ),
        ]
    )

    if sample_records:
        story.append(Paragraph("Sample and linked SRA records", section_style))
        story.append(Paragraph(
            "Each row describes one retrieved sample/experiment record. Sample-level values stay with their record; study descriptions are not assigned to individual samples.",
            body_style,
        ))
        story.append(Spacer(1, 5))
        sample_header_style = ParagraphStyle(
            "RNASeqReportSampleHeader",
            parent=body_style,
            fontName="Helvetica-Bold",
            fontSize=7.5,
            leading=9,
        )
        sample_cell_style = ParagraphStyle(
            "RNASeqReportSampleCell",
            parent=body_style,
            fontSize=7.2,
            leading=9,
        )
        sample_table_rows = [[
            Paragraph("Repository sample", sample_header_style),
            Paragraph("BioSample", sample_header_style),
            Paragraph("SRA experiment", sample_header_style),
            Paragraph("Linked run(s)", sample_header_style),
            Paragraph("Organism, strategy and reported attributes", sample_header_style),
        ]]
        for sample_record in sample_records:
            attributes = []
            for attribute in get_value(sample_record, "sample_attributes", []) or []:
                name = (
                    get_value(attribute, "display_name", "")
                    or get_value(attribute, "harmonized_name", "")
                    or get_value(attribute, "name", "")
                )
                value = get_value(attribute, "value", "")
                if not str(value or "").strip():
                    continue
                value_text = " ".join(str(value).split())
                if len(value_text) > 140:
                    value_text = value_text[:137] + "..."
                attributes.append(
                    f"Repository: {str(name or 'Attribute').strip()}: {value_text}"
                )
            biosample_id = str(
                get_value(sample_record, "biosample_accession", "") or ""
            ).strip().upper()
            biosample_record = biosample_evidence_by_accession.get(biosample_id)
            biosample_attributes = get_value(biosample_record, "attributes", []) or []
            existing_attributes = set(attributes)
            for attribute in biosample_attributes:
                name = (
                    get_value(attribute, "display_name", "")
                    or get_value(attribute, "harmonized_name", "")
                    or get_value(attribute, "name", "")
                )
                value = get_value(attribute, "value", "")
                if not str(value or "").strip():
                    continue
                value_text = " ".join(str(value).split())
                if len(value_text) > 140:
                    value_text = value_text[:137] + "..."
                formatted = f"BioSample: {str(name or 'Attribute').strip()}: {value_text}"
                if formatted not in existing_attributes:
                    attributes.append(formatted)
                    existing_attributes.add(formatted)
            detail_lines = []
            record_organism = get_value(sample_record, "organism", "")
            record_strategy = get_value(sample_record, "library_strategy", "")
            if record_organism:
                detail_lines.append(f"Organism: {record_organism}")
            if record_strategy:
                detail_lines.append(f"Library strategy: {record_strategy}")
            if biosample_record is not None:
                detail_lines.append(
                    "BioSample retrieval: "
                    + str(get_value(biosample_record, "retrieval_status", "Retrieved"))
                )
            if attributes:
                detail_lines.extend(attributes)
            detail_lines = [_format_report_value(value) for value in detail_lines]
            # Bound plain text before HTML escaping. Truncating escaped text
            # can cut an entity such as &amp; in half and break PDF parsing.
            plain_details = "\n".join(str(value) for value in detail_lines)
            if len(plain_details) > 700:
                plain_details = plain_details[:697] + "..."
            details_text = "<br/>".join(
                escape(line) for line in plain_details.splitlines()
            )
            linked_runs = get_value(sample_record, "run_accessions", []) or []
            detail_by_run_id = {
                str(get_value(detail, "accession", "") or "").strip().upper(): detail
                for detail in (get_value(sample_record, "run_details", []) or [])
                if str(get_value(detail, "accession", "") or "").strip()
            }
            linked_run_text = []
            for run_id in linked_runs:
                detail = detail_by_run_id.get(str(run_id).strip().upper(), {})
                spots = get_value(detail, "total_spots", None)
                bases = get_value(detail, "total_bases", None)
                counts = []
                if spots is not None:
                    counts.append(f"spots {format_number(spots)}")
                if bases is not None:
                    counts.append(f"bases {format_number(bases)}")
                linked_run_text.append(
                    f"{run_id} ({'; '.join(counts)})" if counts else str(run_id)
                )
            sample_table_rows.append([
                Paragraph(escape(_format_report_value(get_value(sample_record, "sample_accession", ""))), sample_cell_style),
                Paragraph(escape(_format_report_value(get_value(sample_record, "biosample_accession", ""))), sample_cell_style),
                Paragraph(escape(_format_report_value(get_value(sample_record, "experiment_accession", ""))), sample_cell_style),
                Paragraph(escape(_format_report_value(linked_run_text)), sample_cell_style),
                Paragraph(details_text or "Not reported", sample_cell_style),
            ])
        sample_table = LongTable(
            sample_table_rows,
            colWidths=[25 * mm, 27 * mm, 28 * mm, 34 * mm, 64 * mm],
            repeatRows=1,
        )
        sample_table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#E7EEF3")),
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#AAB7C2")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 4),
            ("RIGHTPADDING", (0, 0), (-1, -1), 4),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ]))
        story.append(sample_table)
        story.append(Spacer(1, 8))
    else:
        story.append(Paragraph("Sample and linked SRA records", section_style))
        story.append(Paragraph(
            "No study-level sample table was retrieved for this accession. This means sample-level links are unavailable in this report; it does not establish that the study has no samples.",
            body_style,
        ))
        story.append(Spacer(1, 8))

    if study_description and study_description != "—":
        story.append(Paragraph("Study description (study-level evidence)", section_style))
        story.append(Paragraph(
            "This repository description provides study context. It is not assigned to individual samples unless a sample record supports that link.",
            body_style,
        ))
        story.append(Spacer(1, 4))
        story.append(Paragraph(
            escape(_format_report_value(study_description)).replace("\n", "<br/>"),
            body_style,
        ))
        story.append(Spacer(1, 8))


    # Export evidence without rendering Streamlit widgets as a side effect.
    def add_evidence_section(title, values):
        rows = [
            (label, value)
            for label, value in values
            if value not in (None, "", [], {})
        ]
        if not rows:
            return
        story.append(Paragraph(escape(title), section_style))
        add_table(rows)

    if coverage_warnings:
        add_evidence_section(
            "Retrieval coverage and warnings",
            [("Warnings", coverage_warnings)],
        )

    modality = get_value(result, "modality_insight", None)
    compatible = get_value(modality, "rna_seq_compatible", None)
    add_evidence_section("Sequencing modality", [
        ("Modality", get_value(modality, "modality", "")),
        ("Conventional bulk RNA-seq compatible", {"yes": "Yes", "review": "Uncertain"}.get(verdict["tone"], "No")),
        ("Rationale", get_value(modality, "rationale", "")),
        ("Warnings", get_value(modality, "warnings", [])),
    ])
    for field, title in (("metadata_insight", "Metadata interpretation"),
                         ("design_insight", "Experimental design"),
                         ("suitability_insight", "Dataset suitability"),
                         ("reanalysis_readiness", "Reanalysis readiness"),
                         ("analysis_plan", "Analysis plan")):
        if compatible is False and field in ("design_insight", "reanalysis_readiness"):
            add_evidence_section(title, [("Bulk RNA-seq assessment", "Not assessed for bulk RNA-seq")])
            continue
        data = object_to_dict(get_value(result, field, None))
        if isinstance(data, dict):
            add_evidence_section(title, [(key.replace("_", " ").capitalize(), value)
                                        for key, value in data.items()])

    sources = get_value(result, "source_aware_evidence", None)
    if sources:
        add_evidence_section("Publication evidence", [
            ("Retrieval status", get_value(sources, "retrieval_status", "")),
            ("Searched accessions", get_value(sources, "searched_accessions", [])),
            ("Source discrepancies", get_value(sources, "source_conflicts", [])),
            ("Retrieval warnings", get_value(sources, "warnings", [])),
        ])
        for item in get_value(sources, "items", []):
            details = get_value(item, "details", {})
            evidence = get_value(details, "methods_evidence", [])
            add_evidence_section(str(get_value(item, "identifier", "Source")), [
                ("Title", get_value(item, "title", "")),
                ("Source URL", get_value(item, "url", "")),
                ("Link basis", get_value(details, "link_basis", "Repository record")),
                ("Scope", get_value(details, "scope", "")),
                ("Methods observations", [entry.get("observations", []) for entry in evidence]),
            ])

    # ======================================================
    # Validation and normalization
    # ======================================================

    story.append(
        Paragraph(
            "Validation and normalization",
            section_style,
        )
    )
    story.append(Paragraph(
        "These checks describe whether expected metadata fields were present and standardized. They are not a measure of biological quality or proof that an analysis is valid.",
        body_style,
    ))
    issues = list(get_value(validation, "issues", []) or [])
    severity_counts = {}
    for issue in issues:
        severity = str(get_value(issue, "severity", "Finding")).upper()
        severity_counts[severity] = severity_counts.get(severity, 0) + 1
    issue_summary = "; ".join(
        f"{count} {severity.lower()}(s)"
        for severity, count in severity_counts.items()
    ) or "No validation findings"
    add_table([
        ("Validation findings", issue_summary),
        ("Normalization changes", normalization_changes),
    ])
    if issues:
        issue_rows = [[
            Paragraph("Severity", body_style),
            Paragraph("Field", body_style),
            Paragraph("Finding", body_style),
        ]]
        for issue in issues:
            issue_rows.append([
                Paragraph(escape(_format_report_value(get_value(issue, "severity", ""))), body_style),
                Paragraph(escape(" · ".join(filter(None, [
                    str(get_value(issue, "section", "") or ""),
                    str(get_value(issue, "field", "") or ""),
                ]))) or "General", body_style),
                Paragraph(escape(_format_report_value(get_value(issue, "message", ""))), body_style),
            ])
        issue_table = Table(issue_rows, colWidths=[25 * mm, 45 * mm, 104 * mm], repeatRows=1)
        issue_table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#E7EEF3")),
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#AAB7C2")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 5),
            ("RIGHTPADDING", (0, 0), (-1, -1), 5),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ]))
        story.append(issue_table)
        story.append(Spacer(1, 8))

    normalization_changes_list = list(get_value(normalization, "report", []) or [])
    if normalization_changes_list:
        normalization_rows = [[
            Paragraph("Field", body_style),
            Paragraph("Submitted value", body_style),
            Paragraph("Standardized value", body_style),
        ]]
        for change in normalization_changes_list:
            normalization_rows.append([
                Paragraph(escape(" · ".join(filter(None, [
                    str(get_value(change, "section", "") or ""),
                    str(get_value(change, "field", "") or ""),
                ]))), body_style),
                Paragraph(escape(_format_report_value(get_value(change, "original", ""))), body_style),
                Paragraph(escape(_format_report_value(get_value(change, "normalized", ""))), body_style),
            ])
        normalization_table = Table(normalization_rows, colWidths=[48 * mm, 65 * mm, 61 * mm], repeatRows=1)
        normalization_table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#E7EEF3")),
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#AAB7C2")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 5),
            ("RIGHTPADDING", (0, 0), (-1, -1), 5),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ]))
        story.append(normalization_table)
    else:
        story.append(Paragraph("No metadata fields needed standardization.", body_style))

    if strengths or limitations or sequencing:
        story.append(Paragraph("Interpretation notes", section_style))
        if sequencing and sequencing != "—":
            story.append(Paragraph(escape(_format_report_value(sequencing)).replace("\n", "<br/>"), body_style))
        for label, values in (("Strengths", strengths), ("Limitations", limitations)):
            if values:
                story.append(Paragraph(label, heading_style))
                for item in values:
                    story.append(Paragraph("• " + escape(_format_report_value(item)), body_style))


    # ======================================================
    # Build PDF
    # ======================================================

    def draw_report_footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 8)
        canvas.setFillColor(colors.HexColor("#536575"))
        canvas.drawString(doc.leftMargin, 8 * mm, f"RNASeq Scout · {input_accession}")
        canvas.drawRightString(
            A4[0] - doc.rightMargin,
            8 * mm,
            f"Page {doc.page}",
        )
        canvas.restoreState()

    document.build(
        story,
        onFirstPage=draw_report_footer,
        onLaterPages=draw_report_footer,
    )

    buffer.seek(0)

    return buffer.getvalue()


# ==========================================================
# Header / Landing workspace
# ==========================================================

# USAGE_COUNTER_TURSO_SETUP
_turso_url = os.environ.get("TURSO_DATABASE_URL", "").strip()
_turso_token = os.environ.get("TURSO_AUTH_TOKEN", "").strip()

try:
    _turso_url = str(
        st.secrets.get("TURSO_DATABASE_URL", _turso_url)
    ).strip()
    _turso_token = str(
        st.secrets.get("TURSO_AUTH_TOKEN", _turso_token)
    ).strip()
except Exception:
    # Streamlit Secrets may not be configured during local development.
    pass

try:
    usage_tracker = UsageTracker(
        turso_database_url=_turso_url or None,
        turso_auth_token=_turso_token or None,
    )
except Exception:
    # Keep public inspection available when the statistics database is offline.
    usage_tracker = None

NCBI_EMAIL = os.environ.get(
    "NCBI_EMAIL",
    "gshankar.bbaul@gmail.com",
)

from rnaseq_nav.ui import workspace as desk
import hashlib
import tempfile

st.markdown(desk.STYLE, unsafe_allow_html=True)
desk.introduction(st)
usage_slot = st.empty()
desk.usage_display(usage_slot, usage_tracker)

with st.sidebar:
    st.subheader("Reading your result")
    st.write("**Compatibility** checks the type of library.")
    st.write("**Suitability** considers whether the available evidence supports reuse.")
    st.write("**Readiness** highlights what you still need to verify.")
    st.caption("A compatible library can still lack the sample information needed for a comparison.")
    st.markdown("[Source code and documentation](https://github.com/Gsinfobuild/RNASeq-Scout)")

mode = st.radio("Workspace", ["Inspect", "Compare", "Discover"], horizontal=True, key="workspace_mode")
inspect_clicked = batch_clicked = False
if mode == "Discover":
    desk.discover(st, NCBI_EMAIL)
if mode == "Inspect":
    with st.container(border=True):
        st.subheader("Check one SRA or GEO accession")
        st.caption("Enter a run, experiment, study or GEO series. Scout reads public records without downloading sequencing reads.")
        st.session_state.setdefault("accession_entry", st.session_state.get("chosen_accession", ""))
        accession = st.text_input("Accession", key="accession_entry", placeholder="For example, SRR17730393 or GSE135553")
        st.session_state["chosen_accession"] = accession
        with st.expander("Inspection options · linked records, samples and FASTQ files"):
            for option, default in {"extra_links": False, "extra_samples": False,
                                    "sample_limit": 500, "experiment_limit": 500, "extra_files": False}.items():
                st.session_state.setdefault(option, st.session_state.get("_saved_" + option, default))
            st.caption("Optional lookups take longer. For GEO, Scout follows sample links to SRA where available.")
            study_accession_prefixes = (
                "SRR", "SRX", "SRP", "ERR", "ERX", "ERP", "DRR", "DRX", "DRP", "GSE",
            )
            explore_linked_records = st.checkbox(
                "Also explore linked SRA experiments and runs",
                key="extra_links",
                disabled=not accession.strip().upper().startswith(
                    study_accession_prefixes
                ),
                help=(
                    "Follow the parent study or GEO sample links. Scout examines up to "
                    "500 records. Some links may be missing."
                ),
            )
            include_study_biosamples = st.checkbox(
                "Retrieve BioSample attributes across this study",
                key="extra_samples",
                disabled=not accession.strip().upper().startswith(study_accession_prefixes),
                help=(
                    "Optional sample-level retrieval. For a run or experiment, Scout "
                    "follows its parent study and retrieves BioSamples from up to "
                    "500 experiments. This can take longer."
                ),
            )

            study_biosample_limit = st.select_slider(
                "Study BioSample retrieval cap",
                key="sample_limit",
                options=[100, 250, 500],
                disabled=not include_study_biosamples,
                help="Maximum study experiments used for optional sample-level evidence.",
            )
            linked_record_limit = st.select_slider(
                "Linked experiment retrieval cap",
                key="experiment_limit",
                options=[100, 250, 500],
                disabled=not explore_linked_records,
                help="Maximum linked experiments to retrieve and show.",
            )
            check_fastq_files = st.checkbox(
                "Check ENA FASTQ file listings and draft a sample sheet",
                key="extra_files",
                help="Looks up repository file URLs, reported checksums and sizes. It does not download or quality-check reads.",
            )
            for option in ("extra_links", "extra_samples", "sample_limit", "experiment_limit", "extra_files"):
                st.session_state["_saved_" + option] = st.session_state[option]
            explore_linked_records = explore_linked_records and accession.strip().upper().startswith(study_accession_prefixes)
        inspect_button_clicked = st.button(
            "Assess dataset",
            type="primary",
            width="stretch",
        )

        request_signature = (
            accession.strip().upper(), bool(explore_linked_records),
            linked_record_limit if explore_linked_records else None,
            bool(include_study_biosamples),
            study_biosample_limit if include_study_biosamples else None,
        )
        if inspect_button_clicked:
            st.session_state["_scout_request_signature"] = request_signature
            st.session_state["_scout_inspection_run_id"] = uuid.uuid4().hex
            st.session_state.pop("_scout_result", None)
            st.session_state.pop("_scout_linked", None)
            st.session_state.pop("_scout_linked_error", None)
        inspect_clicked = bool(
            inspect_button_clicked
            or (
                st.session_state.get("_scout_request_signature") == request_signature
                and st.session_state.get("_scout_result") is not None
            )
        )

if mode == "Compare":
    with st.container(border=True):
        st.subheader("Compare up to 50 accessions")
        st.caption("Enter one accession per line or separate them with commas. Duplicates are removed. Use Inspect for optional sample and file checks.")
        st.session_state.setdefault("batch_accessions", st.session_state.get("last_batch_input", ""))
        batch_input = st.text_area(
            "Batch accessions",
            height=280,
            placeholder=(
                "Enter one accession per line (maximum 50 unique accessions)\n"
                "SRR17730393\n"
                "SRX13893142\n"
                "GSE135553"
            ),
            label_visibility="collapsed",
            key="batch_accessions",
        )

        batch_clicked = st.button(
            "Compare datasets",
            type="primary",
            width="stretch",
            key="run_batch_analysis",
        )

        st.session_state["last_batch_input"] = batch_input
        st.caption("Download your comparison before closing the session. Batch checkpoints are temporary.")
if batch_clicked:

    # ------------------------------------------------------
    # Parse accession input
    # ------------------------------------------------------

    raw_accessions = []

    for line in batch_input.splitlines():

        line = line.strip()

        if not line:
            continue

        # Permit comma-separated values as a convenience.
        for value in line.split(","):

            value = value.strip()

            if value:
                raw_accessions.append(value.upper())


    # ------------------------------------------------------
    # Remove duplicates while preserving order
    # ------------------------------------------------------

    unique_accessions = []

    seen = set()

    for accession_value in raw_accessions:

        if accession_value not in seen:

            seen.add(accession_value)
            unique_accessions.append(accession_value)


    # ------------------------------------------------------
    # Validate batch size

    batch_limit = BatchConfig().max_accessions
    # ------------------------------------------------------

    if not unique_accessions:

        st.warning(
            "Please enter at least one accession."
        )

        st.stop()


    MAX_BATCH_ACCESSIONS = 50

    if len(unique_accessions) > batch_limit:

        st.error(
            f"Batch inspection supports a maximum of "
            f"{MAX_BATCH_ACCESSIONS} unique accessions. "
            f"You entered {len(unique_accessions)} unique accessions."
        )

        st.stop()


    # ------------------------------------------------------
    # Batch output directory
    # ------------------------------------------------------


    digest = hashlib.sha256("\n".join(unique_accessions).encode()).hexdigest()
    if "_batch_root" not in st.session_state:
        st.session_state["_batch_root"] = tempfile.TemporaryDirectory(prefix="scout-")
    batch_output_dir = Path(st.session_state["_batch_root"].name) / digest
    batch_output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )


    config = BatchConfig(


        max_accessions=batch_limit,
        checkpoint_path=str(
            batch_output_dir / "checkpoint.json"
        ),
        results_jsonl_path=str(
            batch_output_dir / "results.jsonl"
        ),
        summary_csv_path=str(
            batch_output_dir / "summary.csv"
        ),
        max_retries=2,
        retry_backoff_seconds=2.0,
    )


    # ------------------------------------------------------
    # Run production batch executor
    # ------------------------------------------------------

    with st.spinner(
        f"Running batch analysis for "
        f"{len(unique_accessions)} accessions..."
    ):

        try:

            batch_navigator = RNASeqNavigator(
                email=NCBI_EMAIL
            )

            batch_executor = BatchExecutor(
                navigator=batch_navigator,
                config=config,
            )

            batch_result = batch_executor.run(
                unique_accessions,
                resume=True,
            )

        except Exception as exc:

            st.error(
                "RNASeq Scout encountered an unexpected "
                "batch execution error."
            )

            with st.expander("Technical details (for troubleshooting)"):
                st.code(f"{type(exc).__name__}: {exc}")

            st.stop()


    # Record each accession processed in this invocation once.
    # Retries are counted once; checkpoint-skipped items are excluded.
    try:
        processed = set(batch_result.processed_accessions)
        for item in batch_result.items:
            if item.accession not in processed:
                continue
            usage_tracker.record_result(
                item.accession,
                bool(item.success),
                source="batch",
            )
    except Exception:
        # Usage telemetry must never prevent scientific results displaying.
        pass

    desk.usage_display(usage_slot, usage_tracker)
    st.session_state["_last_batch"] = batch_output_dir
    st.session_state["_batch_errors"] = [(item.accession, item.error) for item in batch_result.items if not item.success]

if mode == "Compare" and "_last_batch" in st.session_state:
    for code, error in st.session_state["_batch_errors"]:
        st.error(f"{code} · {error or 'Inspection failed'}")
    desk.compare(st, st.session_state["_last_batch"])
if inspect_clicked:

    accession = accession.strip().upper()


    # ------------------------------------------------------
    # Input validation
    # ------------------------------------------------------

    if not accession:

        st.error(
            "Please enter a dataset accession."
        )

        st.stop()


    # ------------------------------------------------------
    # Run inspection
    # ------------------------------------------------------

    reuse_cached_result = bool(
        not inspect_button_clicked
        and st.session_state.get("_scout_request_signature") == request_signature
        and st.session_state.get("_scout_result") is not None
    )
    progress_bar = st.progress(0, text="Preparing inspection...")

    def update_inspection_progress(stage, completed, total):
        total = max(1, int(total or 1))
        completed = max(0, min(int(completed or 0), total))
        progress_bar.progress(completed / total, text=f"{stage} ({completed}/{total})")

    with st.spinner(
        f"Retrieving dataset information for {accession}..."
    ):

        try:

            navigator = RNASeqNavigator(
                email=NCBI_EMAIL
            )

            if reuse_cached_result:
                result = st.session_state["_scout_result"]
            else:
                # Callback updates are emitted as retrieval stages complete;
                # the result object remains the single source of truth.
                update_inspection_progress("Starting metadata retrieval", 0, 1)

            # A run or experiment enriches its directly linked BioSample.
            # The optional study control can also retrieve up to 500
            # experiment-linked BioSamples from the parent study.
            is_run_or_experiment = accession.upper().startswith(
                ("SRR", "ERR", "DRR", "SRX", "ERX", "DRX")
            )

            if not reuse_cached_result:
                result = navigator.inspect(
                    accession,
                    enrich_biosample=is_run_or_experiment,
                    enrich_study_biosamples=(
                        include_study_biosamples
                        and accession.startswith(study_accession_prefixes)
                    ),
                    study_biosample_limit=study_biosample_limit,
                    progress_callback=update_inspection_progress,
                )
                st.session_state["_scout_result"] = result
                st.session_state["_scout_request_signature"] = request_signature

            progress_bar.progress(1.0, text="Inspection result ready")

        except Exception as exc:

            try:
                usage_tracker.record_failure(accession, source="single")
                desk.usage_display(usage_slot, usage_tracker)
            except Exception:
                pass

            st.error(
                "RNASeq Scout encountered an unexpected error."
            )

            with st.expander("Technical details (for troubleshooting)"):
                st.code(f"{type(exc).__name__}: {exc}")

            st.stop()

    progress_bar.empty()


    # ------------------------------------------------------
    # Inspection failure
    # ------------------------------------------------------

    if not result.success:

        try:
            if not reuse_cached_result:
                usage_tracker.record_failure(accession, source="single")
                desk.usage_display(usage_slot, usage_tracker)
        except Exception:
            pass

        st.error(
            f"RNASeq Scout could not inspect {accession}."
        )

        if result.error:

            st.code(
                str(result.error)
            )

        st.stop()


    # ------------------------------------------------------
    # Success
    # ------------------------------------------------------

    try:
        if not reuse_cached_result:
            usage_tracker.record_success(accession, source="single")
            desk.usage_display(usage_slot, usage_tracker)
    except Exception:
        pass




    # Optional linked-record retrieval must not invalidate a
    # successful standard inspection if the additional lookup fails.
    linked_records_result = None
    linked_records_error = None

    if explore_linked_records:
        cached_linked = (
            st.session_state.get("_scout_linked")
            if st.session_state.get("_scout_linked_signature") == request_signature
            else None
        )
        cached_linked_error = (
            st.session_state.get("_scout_linked_error")
            if st.session_state.get("_scout_linked_signature") == request_signature
            else None
        )
        if cached_linked is not None:
            linked_records_result = cached_linked
        elif cached_linked_error:
            linked_records_error = cached_linked_error
        else:
            linked_progress = st.progress(0, text="Starting linked-record retrieval...")
            def update_linked_progress(stage, completed, total):
                total = max(1, int(total or 1))
                linked_progress.progress(
                    max(0, min(int(completed or 0), total)) / total,
                    text=f"{stage} ({completed}/{total})",
                )
        with st.spinner("Exploring linked SRA records through the parent study..."):
            if cached_linked is None and not cached_linked_error:
                try:
                    linked_records_result = navigator.discovery.fetch_linked_sra_records(
                        accession,
                        max_records=linked_record_limit,
                        progress_callback=update_linked_progress,
                    )
                    st.session_state["_scout_linked"] = linked_records_result
                    st.session_state["_scout_linked_signature"] = request_signature
                except Exception as exc:
                    linked_records_error = f"{type(exc).__name__}: {exc}"
                    st.session_state["_scout_linked_error"] = linked_records_error
                    st.session_state["_scout_linked_signature"] = request_signature
                finally:
                    linked_progress.empty()


    # ======================================================
    # Inspection Summary
    # ======================================================

    for retrieval_warning in get_value(result, "retrieval_warnings", []) or []:
        st.warning(str(retrieval_warning))
    sample_evidence_rows = get_value(result, "sample_design_evidence", []) or []


    # ======================================================
    # Extract objects
    # ======================================================

    report = result.report

    metadata = result.metadata

    normalization = result.normalization

    validation = result.validation


    st.subheader(f"Assessment · {accession}")
    if linked_records_error:
        st.warning("Linked records could not be retrieved. The main assessment is available. See Study & samples for details.")
    elif linked_records_result and (linked_records_result.get("truncated") or linked_records_result.get("retrieval_errors")):
        st.warning("Linked study coverage is partial. See Study & samples before applying this result to the whole study.")
    tabs = st.tabs(["Overview", "Study & samples", "Sequencing", "Experimental design",
                    "Suitability & readiness", "Data & plan", "Evidence & export"])
    preflight_rows = []
    with tabs[0]:
        overview_slot = st.container()
        quick_exports = st.container()
    with overview_slot:
        file_slot = desk.overview(st, result)
    with tabs[1]:
        desk.relationships(st, result, linked_records_result)
    with tabs[3]:
        desk.sample_groups(st, sample_evidence_rows)
    with tabs[4]:
        desk.guidance(st, result)
    with tabs[5]:
        if not check_fastq_files:
            st.info("To check raw file listings and prepare a sample sheet, enable ENA lookup under Inspection options.")
    with tabs[6]:
        st.caption("Scout annotations are automated. Worksheet edits are exported separately and do not constitute independent validation of the report.")
    with tabs[3]:
        if sample_evidence_rows:
            with st.expander("Sample-by-sample design evidence", expanded=True):
                st.caption("Scout fields are read-only. Add your independent labels and evidence in the reviewer columns; these entries are exported separately and do not alter Scout's result.")
                reviewer_rows = []
                for row in sample_evidence_rows:
                    reviewer_row = {key: value for key, value in row.items() if key != "source_fields"}
                    reviewer_row.update({
                        "reviewer_condition": "",
                        "reviewer_control": "",
                        "reviewer_treatment": "",
                        "reviewer_time_point": "",
                        "reviewer_replicate_status": "",
                        "reviewer_evidence_note": "",
                        "reviewer_id": "",
                        "review_complete": False,
                    })
                    reviewer_rows.append(reviewer_row)
                review_frame = pd.DataFrame(reviewer_rows)
                scout_columns = [column for column in review_frame.columns if not column.startswith("reviewer_") and column != "review_complete"]
                editable_review = st.data_editor(
                    review_frame,
                    key=f"human_review_{st.session_state.get('_scout_inspection_run_id', 'current')}",
                    disabled=scout_columns,
                    num_rows="fixed",
                    width="stretch",
                    hide_index=True,
                    column_config={
                        "reviewer_condition": st.column_config.TextColumn("Reviewer condition"),
                        "reviewer_control": st.column_config.TextColumn("Reviewer control"),
                        "reviewer_treatment": st.column_config.TextColumn("Reviewer treatment"),
                        "reviewer_time_point": st.column_config.TextColumn("Reviewer time point"),
                        "reviewer_replicate_status": st.column_config.TextColumn("Reviewer replicate status"),
                        "reviewer_evidence_note": st.column_config.TextColumn("Reviewer evidence note", width="large"),
                        "reviewer_id": st.column_config.TextColumn("Reviewer ID"),
                        "review_complete": st.column_config.CheckboxColumn("Reviewed"),
                    },
                )
                review_csv = editable_review.to_csv(index=False)
                review_json = editable_review.to_json(orient="records", indent=2, force_ascii=False)
                download_cols = st.columns(2)
                download_cols[0].download_button("Download review worksheet (CSV)", review_csv,
                                                 file_name=f"{accession}_human_review.csv", mime="text/csv")
                download_cols[1].download_button("Download review worksheet (JSON)", review_json,
                                                 file_name=f"{accession}_human_review.json", mime="application/json")

    with tabs[6]:
        ledger_rows = get_value(result, "evidence_ledger", []) or []
        if ledger_rows:
            with st.expander("Source-linked evidence ledger", expanded=False):
                st.caption("Observed repository fields and Scout interpretations are labelled separately. Source links open the corresponding public record where possible.")
                st.dataframe(
                    ledger_rows,
                    width="stretch",
                    hide_index=True,
                    column_config={"source_url": st.column_config.LinkColumn("Source record", display_text="Open source")},
                )
                ledger_frame = pd.DataFrame(ledger_rows)
                ledger_download_cols = st.columns(2)
                ledger_download_cols[0].download_button("Download evidence ledger (CSV)", ledger_frame.to_csv(index=False),
                                                         file_name=f"{accession}_evidence_ledger.csv", mime="text/csv")
                ledger_download_cols[1].download_button("Download evidence ledger (JSON)", json.dumps(ledger_rows, indent=2, ensure_ascii=False),
                                                         file_name=f"{accession}_evidence_ledger.json", mime="application/json")

        completeness = get_value(result, "metadata_completeness", {}) or {}
        completeness_rows = completeness.get("checks", []) if isinstance(completeness, dict) else []
        if completeness_rows:
            with st.expander("Metadata completeness checklist", expanded=False):
                st.caption(completeness.get("notice", "Planning checklist; not a formal compliance score."))
                st.dataframe(completeness_rows, width="stretch", hide_index=True)
                st.download_button("Download metadata checklist (CSV)", pd.DataFrame(completeness_rows).to_csv(index=False),
                                   file_name=f"{accession}_metadata_checklist.csv", mime="text/csv")
    with tabs[1]:
        if explore_linked_records:
            render_section_title(
                "Linked SRA Records",
                "Experiment and run records retrieved through the parent study.",
            )

            if linked_records_error:
                st.warning(
                    "The main dataset inspection succeeded, but linked-record "
                    "discovery could not be completed."
                )
                with st.expander("Linked-record troubleshooting details"):
                    st.code(linked_records_error)

            elif linked_records_result is not None:
                linked = linked_records_result

                st.caption(
                    f"Starting accession: {linked['starting_accession']} · "
                    f"Parent study: {linked['study_accession']} · "
                    f"Retrieval scope: {linked.get('retrieval_scope', 'parent_study')}"
                )

                metric_cols = st.columns(2)
                metric_cols[0].metric(
                    "Experiments retrieved",
                    linked["experiment_count"],
                )
                metric_cols[1].metric(
                    "Unique runs retrieved",
                    linked["run_count"] if linked["run_count"] is not None else "Unknown",

                )

                if linked.get("retrieval_errors"):
                    st.warning("Some GEO-to-SRA links could not be retrieved. Counts describe retrieved records only.")
                    with st.expander("Link retrieval details"):
                        st.json(linked["retrieval_errors"])
                rows = []
                for record in linked["experiments"]:
                    runs = getattr(record, "run_accessions", []) or []
                    rows.append({
                        "Experiment accession": (
                            getattr(record, "experiment_accession", "") or "—"
                        ),
                        "Experiment title": (
                            getattr(record, "experiment_title", "") or "—"
                        ),
                        "Organism": getattr(record, "organism", "") or "—",
                        "Library strategy": (
                            getattr(record, "library_strategy", "") or "—"
                        ),
                        "Sample accession": (
                            getattr(record, "sample_accession", "") or "—"
                        ),
                        "BioSample": (
                            getattr(record, "biosample_accession", "") or "—"
                        ),
                        "Run accessions": ", ".join(str(run) for run in runs) or "—",
                    })

                if rows:
                    page_size = 50
                    page_count = max(1, (len(rows) + page_size - 1) // page_size)
                    page_key = f"linked_page_{st.session_state.get('_scout_inspection_run_id', 'current')}"
                    linked_page = st.number_input(
                        f"Page of linked experiments (showing {page_size} per page)",
                        min_value=1,
                        max_value=page_count,
                        value=min(int(st.session_state.get(page_key, 1)), page_count),
                        step=1,
                        key=page_key,
                    )
                    start = (int(linked_page) - 1) * page_size
                    st.caption(f"Showing experiments {start + 1}–{min(start + page_size, len(rows))} of {len(rows)} retrieved.")
                    st.dataframe(
                        rows[start:start + page_size],
                        width="stretch",
                        hide_index=True,
                    )
                else:
                    st.info(
                        "No experiment records were returned for this parent study."
                    )

                if linked["truncated"]:
                    if linked.get("retrieval_scope") == "geo_sample_links":
                        st.warning(
                            f"GEO sample retrieval is limited to "
                            f"{linked['max_records']} samples. Additional samples "
                            "or linked experiments may be available."
                        )
                    else:
                        st.warning(
                            f"The display is limited to {linked['max_records']} "
                            "experiments. Additional experiments may be available."
                        )

                if linked["study_retrieval_cap_reached"]:
                    st.warning(
                        "The study retrieval reached its configured cap of "
                        f"{linked['study_retrieval_limit']} records. "
                        "Additional records may exist; this does not prove that "
                        "the study contains more records."
                    )

                st.caption(
                    "Counts cover only the retrieved subset, not the complete study or independent biological replicates. "
                    "Complete coverage of all links shown by NCBI has not been verified."
                )


        # ======================================================
        # FASTQ Preflight and Draft Analysis Handoff
        # ======================================================

    with tabs[5]:
        if check_fastq_files:
            render_section_title(
                "FASTQ preflight and draft sample sheet",
                "Repository-reported file listings, checksums, sizes, and a starting nf-core/rnaseq sample sheet.",
            )
            run_records = list(get_value(linked_records_result, "experiments", []) or [])
            if not run_records:
                run_records = list(get_value(get_value(result, "experiment_at_glance", None), "study_experiments", []) or [])
            run_accessions = list(dict.fromkeys(
                str(run).strip().upper()
                for record in run_records
                for run in (get_value(record, "run_accessions", []) or [])
                if str(run).strip()
            ))
            direct_run = get_value(get_value(get_value(result, "metadata", None), "run", None), "accession", "")
            if direct_run and direct_run not in run_accessions:
                run_accessions.insert(0, str(direct_run).strip().upper())
            if not run_accessions:
                st.info("No run accessions were available for an ENA FASTQ lookup. Try linked-record retrieval for a study accession.")
            else:
                st.caption(f"Checking ENA file listings for {len(run_accessions)} run(s). This checks repository metadata only; it does not download files or run read-quality checks.")
                try:
                    with st.spinner("Checking ENA FASTQ file listings..."):
                        file_report = _cached_ena_file_report(tuple(run_accessions))
                    draft_rows, preflight_rows = build_sample_sheet(result, file_report, linked_records=linked_records_result)
                    if preflight_rows:
                        st.dataframe(preflight_rows, width="stretch", hide_index=True)
                        st.download_button(
                            "Download FASTQ preflight report (CSV)",
                            pd.DataFrame(preflight_rows).to_csv(index=False),
                            file_name=f"{accession}_fastq_preflight.csv",
                            mime="text/csv",
                        )
                    st.warning("Draft only: confirm sample identity, file pairing, strandedness, reference genome, and access from the machine that will run the workflow. The listed MD5 values are supplied by ENA and have not been checked against downloaded files.")
                    if draft_rows:
                        edited_sample_sheet = st.data_editor(
                            pd.DataFrame(draft_rows),
                            key=f"sample_sheet_{st.session_state.get('_scout_inspection_run_id', 'current')}",
                            num_rows="fixed",
                            width="stretch",
                            hide_index=True,
                            column_config={
                                "sample": st.column_config.TextColumn("sample", required=True),
                                "fastq_1": st.column_config.TextColumn("fastq_1", required=True, width="large"),
                                "fastq_2": st.column_config.TextColumn("fastq_2", width="large"),
                                "strandedness": st.column_config.SelectboxColumn("strandedness", options=["auto", "forward", "reverse", "unstranded"], required=True),
                            },
                        )
                        st.download_button(
                            "Download draft sample sheet (CSV)",
                            edited_sample_sheet.to_csv(index=False),
                            file_name=f"{accession}_nfcore_rnaseq_samplesheet.csv",
                            mime="text/csv",
                        )
                except Exception as exc:
                    st.warning("ENA file preflight could not be completed; the metadata inspection remains available.")
                    with st.expander("ENA lookup details"):
                        st.code(f"{type(exc).__name__}: {exc}")

    with tabs[1]:

        # ======================================================
        # Dataset Overview
        # ======================================================

        render_section_title(
            "Dataset Overview",
            "Basic identity and biological information.",
        )


        # ------------------------------------------------------
        # Accession handling
        # ------------------------------------------------------
        #
        # Keep accession types semantically distinct.
        # An experiment accession must never be displayed as a run.
        # ------------------------------------------------------

        run = get_value(
            report,
            "run",
            None,
        )

        study = get_value(
            report,
            "study",
            None,
        )

        experiment = get_value(
            report,
            "experiment",
            None,
        )

        organism = get_value(
            report,
            "organism",
            None,
        )

        project = get_value(
            report,
            "project",
            None,
        )


        # ------------------------------------------------------
        # Accession-aware overview
        # ------------------------------------------------------
        #
        # The overview reflects the type of accession supplied
        # by the user. Accession types are never substituted for
        # one another.
        # ------------------------------------------------------

        accession_upper = accession.strip().upper()

        if accession_upper.startswith(("SRX", "ERX", "DRX")):
            primary_label = "Experiment"
            primary_value = experiment
        elif accession_upper.startswith(("SRR", "ERR", "DRR")):
            primary_label = "Run"
            primary_value = run
        elif accession_upper.startswith(("SRP", "ERP", "DRP")):
            primary_label = "Study"
            primary_value = study
        elif accession_upper.startswith(("PRJNA", "PRJEB", "PRJDB")):
            primary_label = "Project"
            primary_value = project
        else:
            primary_label = "Accession"
            primary_value = accession

        col1, col2, col3, col4 = st.columns(4)


        with col1:

            st.metric(
                primary_label,
                clean_ui_value(primary_value),
            )


        with col2:

            st.metric(
                "Study",
                clean_ui_value(study),
            )


        with col3:

            st.metric(
                "BioProject",
                clean_ui_value(project),
            )


        with col4:

            st.metric(
                "Organism",
                clean_ui_value(organism),
            )


        # ======================================================
        # Dataset Identity
        # ======================================================

        render_section_title(
            "Dataset Identity"
        )


        # ------------------------------------------------------
        # BioSample
        # ------------------------------------------------------

        sample = "—"

        if metadata is not None:

            sample_object = get_value(
                metadata,
                "sample",
                None,
            )

            sample = get_value(
                sample_object,
                "accession",
            )


        col1, col2 = st.columns(2)


        with col1:

            render_field(
                "Input accession",
                accession,
                accession=True,
            )

            render_field(
                "Study accession",
                study,
                accession=True,
            )

            render_field(
                "Experiment accession",
                experiment,
                accession=True,
            )


        with col2:

            render_field(
                "BioProject",
                project,
                accession=True,
            )

            render_field(
                "Repository sample accession",
                sample,
                accession=True,
            )
            render_field(
                "BioSample accession",
                get_value(get_value(metadata, "sample", None), "biosample", ""),
                accession=True,
            )

            if run:

                render_field(
                    "Run accession",
                    run,
                    accession=True,
                )


        # ======================================================
        # Experiment Information
        # ======================================================

    with tabs[2]:
        render_section_title(
            "Experiment Information",
            "Information describing the sequencing experiment.",
        )


        title = get_value(
            report,
            "title",
        )

        strategy = get_value(
            report,
            "strategy",
        )

        layout = get_value(
            report,
            "layout",
        )

        sequencing_description = get_value(
            report,
            "sequencing",
        )


        col1, col2 = st.columns(2)


        with col1:

            render_field(
                "Experiment title",
                title,
                long=True,
            )

            render_field(
                "Library strategy",
                strategy,
            )


        with col2:

            render_field(
                "Layout",
                layout,
            )

            render_field(
                "Sequencing description",
                sequencing_description,
                long=True,
            )


        # ======================================================
        # Sequencing Information
        # ======================================================

        render_section_title(
            "Sequencing Information"
        )


        platform = get_value(
            report,
            "platform",
        )

        instrument = get_value(
            report,
            "instrument",
        )


        col1, col2, col3 = st.columns(3)


        with col1:

            st.metric(
                "Platform",
                clean_ui_value(platform),
            )


        with col2:

            st.metric(
                "Instrument",
                clean_ui_value(instrument),
            )


        with col3:

            st.metric(
                "Layout",
                clean_ui_value(layout),
            )


        # ======================================================
        # Dataset Statistics
        # ======================================================

        render_section_title(
            "Dataset Statistics",
            "Sequencing statistics reported for the run.",
        )


        total_spots = get_value(
            report,
            "total_spots",
            None,
        )

        total_bases = get_value(
            report,
            "total_bases",
            None,
        )


        # ------------------------------------------------------
        # Public status
        # ------------------------------------------------------

        public = "—"

        # GEO Series records represent public study-level records.
        # They should not be forced through SRA run-level public status.
        if str(get_value(metadata, "study", None)).strip():
            study_object = get_value(
                metadata,
                "study",
                None,
            )

            study_accession = get_value(
                study_object,
                "accession",
                "",
            )

            if str(study_accession).upper().startswith("GSE"):
                public = "Yes (GEO)"

        if metadata is not None and public == "—":

            run_object = get_value(
                metadata,
                "run",
                None,
            )

            public_value = get_value(
                run_object,
                "public",
                None,
            )

            if public_value is not None:

                if isinstance(
                    public_value,
                    bool,
                ):

                    public = (
                        "Yes"
                        if public_value
                        else "No"
                    )

                else:

                    public = str(
                        public_value
                    )


        col1, col2, col3 = st.columns(3)


        with col1:

            st.metric(
                "Reported spots",
                format_number(total_spots),
            )


        with col2:

            st.metric(
                "Bases",
                format_number(total_bases),
            )


        with col3:

            st.metric(
                "Public",
                clean_ui_value(public),
            )


        # ======================================================
        # Experiment at a Glance
        # ======================================================
        #
        # Study-level context retrieved by the navigator.
        # This section is available for study accessions such as
        # GSE, SRP, ERP, and DRP. Individual run/experiment
        # accessions intentionally do not trigger study-wide retrieval.

    with tabs[1]:
        experiment_at_glance = get_value(
            result,
            "experiment_at_glance",
            None,
        )

        if experiment_at_glance is not None:

            render_section_title(
                "Experiment at a Glance",
                "Study-level context for rapid understanding of the experiment collection.",
            )

            study_title = get_value(
                experiment_at_glance,
                "study_title",
                "",
            )

            study_description = get_value(
                experiment_at_glance,
                "study_description",
                "",
            )

            unique_sample_count = get_value(
                experiment_at_glance,
                "unique_sample_count",
                0,
            )

            unique_biosample_count = get_value(
                experiment_at_glance,
                "unique_biosample_count",
                0,
            )

            experiment_count = get_value(
                experiment_at_glance,
                "experiment_count",
                0,
            )

            run_count = get_value(
                experiment_at_glance,
                "run_count",
                0,
            )

            if study_title:

                st.subheader(
                    clean_ui_value(study_title)
                )

            col1, col2, col3, col4 = st.columns(4)

            with col1:

                sample_label = (
                    "GEO samples"
                    if accession_upper.startswith("GSE")
                    else "SRA samples"
                )

                st.metric(
                    sample_label,
                    clean_ui_value(
                        unique_sample_count
                    ),
                )

            with col2:

                st.metric(
                    "BioSamples",
                    clean_ui_value(
                        unique_biosample_count
                    ),
                )

            with col3:

                total_experiments = get_value(
                    experiment_at_glance, "total_experiment_count", None
                )
                truncated = get_value(
                    experiment_at_glance, "experiments_truncated", False
                )
                experiment_display = (
                    f"{experiment_count:,} of {total_experiments:,}"
                    if truncated and total_experiments is not None
                    else clean_ui_value(experiment_count)
                )
                experiment_label = (
                    "GEO sample records retrieved"
                    if accession_upper.startswith("GSE")
                    else "SRA experiments retrieved"
                )
                st.metric(
                    experiment_label,
                    experiment_display,
                )

            with col4:

                st.metric(
                    "SRA runs",
                    clean_ui_value(
                        run_count if run_count is not None else "Unknown — not fully retrieved"
                    ),
                )

            for retrieval_warning in get_value(experiment_at_glance, "retrieval_warnings", []) or []:
                st.warning(str(retrieval_warning))
            if study_description:

                with st.expander(
                    "Study description",
                    expanded=False,
                ):

                    st.write(
                        clean_ui_value(
                            study_description
                        )
                    )


            # --------------------------------------------------
            # Study BioSample Evidence
            # --------------------------------------------------
            #
            # This section reports retrieved BioSample metadata
            # as observed evidence. It does not infer biological
            # conditions, controls, replicates, or contrasts.

            study_biosample_evidence = get_value(
                result,
                "study_biosample_evidence",
                None,
            )

            if study_biosample_evidence is not None:

                render_section_title(
                    "Study BioSample Evidence",
                    "Observed BioSample metadata retrieved across the study.",
                )

                total_study_experiments = get_value(
                    study_biosample_evidence,
                    "total_study_experiments",
                    0,
                )

                unique_biosample_count = get_value(
                    study_biosample_evidence,
                    "unique_biosample_count",
                    0,
                )

                retrieved_biosample_count = get_value(
                    study_biosample_evidence,
                    "retrieved_biosample_count",
                    0,
                )

                failed_biosample_count = get_value(
                    study_biosample_evidence,
                    "failed_biosample_count",
                    0,
                )

                missing_biosample_count = get_value(
                    study_biosample_evidence,
                    "missing_biosample_count",
                    0,
                )

                evidence_columns = st.columns(5)

                with evidence_columns[0]:
                    st.metric(
                        "Study experiments",
                        clean_ui_value(
                            total_study_experiments
                        ),
                    )

                with evidence_columns[1]:
                    st.metric(
                        "Unique BioSamples",
                        clean_ui_value(
                            unique_biosample_count
                        ),
                    )

                with evidence_columns[2]:
                    st.metric(
                        "Retrieved",
                        clean_ui_value(
                            retrieved_biosample_count
                        ),
                    )

                with evidence_columns[3]:
                    st.metric(
                        "Failed",
                        clean_ui_value(
                            failed_biosample_count
                        ),
                    )

                with evidence_columns[4]:
                    st.metric(
                        "Missing",
                        clean_ui_value(
                            missing_biosample_count
                        ),
                    )

                samples = get_value(
                    study_biosample_evidence,
                    "samples",
                    [],
                )

                if samples:

                    for sample in samples:

                        biosample_accession = get_value(
                            sample,
                            "biosample_accession",
                            "",
                        )

                        sample_accession = get_value(
                            sample,
                            "sample_accession",
                            "",
                        )

                        organism = get_value(
                            sample,
                            "organism",
                            "",
                        )

                        retrieval_status = get_value(
                            sample,
                            "retrieval_status",
                            "",
                        )

                        experiment_accessions = get_value(
                            sample,
                            "experiment_accessions",
                            [],
                        )

                        run_accessions = get_value(
                            sample,
                            "run_accessions",
                            [],
                        )

                        attributes = get_value(
                            sample,
                            "attributes",
                            [],
                        )

                        label = (
                            biosample_accession
                            or sample_accession
                            or "BioSample"
                        )

                        with st.expander(
                            f"BioSample {clean_ui_value(label)}",
                            expanded=False,
                        ):

                            sample_columns = st.columns(4)

                            with sample_columns[0]:
                                st.metric(
                                    "BioSample",
                                    clean_ui_value(
                                        biosample_accession
                                    ),
                                )

                            with sample_columns[1]:
                                st.metric(
                                    "SRA sample",
                                    clean_ui_value(
                                        sample_accession
                                    ),
                                )

                            with sample_columns[2]:
                                st.metric(
                                    "Experiments",
                                    clean_ui_value(
                                        len(
                                            experiment_accessions
                                            or []
                                        )
                                    ),
                                )

                            with sample_columns[3]:
                                st.metric(
                                    "Runs",
                                    clean_ui_value(
                                        len(
                                            run_accessions
                                            or []
                                        )
                                    ),
                                )

                            if organism:
                                st.write(
                                    f"**Organism:** "
                                    f"{escape(clean_ui_value(organism))}",
                                )

                            if retrieval_status:
                                st.write(
                                    f"**Retrieval status:** "
                                    f"{escape(clean_ui_value(retrieval_status))}",
                                )

                            if attributes:

                                st.subheader(
                                    "Observed BioSample attributes"
                                )

                                attribute_rows = []

                                for attribute in attributes:

                                    name = get_value(
                                        attribute,
                                        "display_name",
                                        "",
                                    ) or get_value(
                                        attribute,
                                        "name",
                                        "",
                                    )

                                    value = get_value(
                                        attribute,
                                        "value",
                                        "",
                                    )

                                    if name or value:
                                        attribute_rows.append(
                                            {
                                                "Attribute": clean_ui_value(
                                                    name
                                                ),
                                                "Observed value": clean_ui_value(
                                                    value
                                                ),
                                            }
                                        )

                                if attribute_rows:
                                    st.dataframe(
                                        attribute_rows,
                                        width="stretch",
                                        hide_index=True,
                                    )

                warnings = get_value(
                    study_biosample_evidence,
                    "warnings",
                    [],
                )

                if warnings:

                    st.warning(
                        "Some study BioSample evidence could not be "
                        "retrieved completely."
                    )

                    for warning in warnings:
                        st.markdown(
                            f"- {escape(clean_ui_value(warning))}",
                            unsafe_allow_html=True,
                        )


        # ======================================================
        # Metadata Checks
        # ======================================================

    with tabs[6]:
        render_section_title(
            "Metadata checks",
            "Rule-based checks for expected identifiers, metadata fields and normalization. These checks do not measure biological quality or prove that an analysis is valid.",
        )


        validation_score = get_value(
            report,
            "validation_score",
            None,
        )

        normalization_changes = get_value(
            report,
            "normalization_changes",
            None,
        )


        col1, col2 = st.columns(2)


        with col1:

            st.subheader(
                "Validation"
            )

            st.metric(
                "Rule-check score",
                (
                    clean_ui_value(validation_score)
                    if validation_score is not None
                    else "—"
                ),
            )

            st.caption(
                "This score reflects metadata validation rules only; it is not a biological quality score."
            )

            if validation is not None:

                issues = get_value(
                    validation,
                    "issues",
                    None,
                )

                if issues is not None:

                    try:
                        issue_count = len(issues)
                    except TypeError:
                        issue_count = 0

                    st.write(
                        f"Issues reported: {issue_count}"
                    )


        with col2:

            st.subheader(
                "Normalization"
            )

            st.metric(
                "Normalization changes",
                (
                    clean_ui_value(normalization_changes)
                    if normalization_changes is not None
                    else "—"
                ),
            )


        # ======================================================
        # Dataset Report
        # ======================================================


    render_intelligence_details(result, tabs)
    files = desk.file_note(preflight_rows, check_fastq_files)
    file_slot.info("Raw files · " + files)
    with tabs[6]:
        # ======================================================
        # Source-Aware Evidence
        # ======================================================

        source_aware_evidence = get_value(
            result,
            "source_aware_evidence",
            None,
        )

        if source_aware_evidence is not None:
            render_section_title(
                "Source-Aware Evidence",
                "Public repository and publication evidence discovered for "
                "this accession. This evidence is retained separately from "
                "normalized metadata.",
            )

            status = get_value(
                source_aware_evidence,
                "retrieval_status",
                "—",
            )
            publication_count = get_value(
                source_aware_evidence,
                "publication_count",
                0,
            )
            pmc_count = get_value(
                source_aware_evidence,
                "pmc_count",
                0,
            )

            c1, c2, c3 = st.columns(3)

            with c1:
                st.metric(
                    "Enrichment status",
                    clean_ui_value(status),
                )

            with c2:
                st.metric(
                    "PubMed records",
                    clean_ui_value(publication_count),
                )

            with c3:
                st.metric(
                    "PMC records",
                    clean_ui_value(pmc_count),
                )

            items = get_value(
                source_aware_evidence,
                "items",
                [],
            )

            searched = get_value(source_aware_evidence, "searched_accessions", [])
            if searched:
                st.caption("Publication searches: " + ", ".join(searched))
            for conflict in get_value(source_aware_evidence, "source_conflicts", []):
                st.warning(conflict)

            for item in items:
                source_type = get_value(
                    item,
                    "source_type",
                    "Source",
                )
                source_name = get_value(
                    item,
                    "source_name",
                    "",
                )
                identifier = get_value(
                    item,
                    "identifier",
                    "",
                )
                title = get_value(
                    item,
                    "title",
                    "",
                )
                url = get_value(
                    item,
                    "url",
                    "",
                )
                details = get_value(
                    item,
                    "details",
                    {},
                )

                label = " · ".join(
                    value
                    for value in [
                        clean_ui_value(source_type),
                        clean_ui_value(source_name),
                        clean_ui_value(identifier),
                    ]
                    if value not in ("", "—")
                )

                with st.expander(
                    label or "Source evidence",
                    expanded=False,
                ):
                    if title:
                        st.markdown(
                            f"**Title:** {escape(clean_ui_value(title))}",
                            unsafe_allow_html=True,
                        )

                    journal = get_value(
                        details,
                        "journal",
                        "",
                    )
                    pubdate = get_value(
                        details,
                        "pubdate",
                        "",
                    )
                    authors = get_value(
                        details,
                        "authors",
                        [],
                    )

                    st.write("Evidence link: " + str(get_value(details, "link_basis", "Repository record")))
                    scope = get_value(details, "scope", "")
                    if scope:
                        st.info(scope)
                    linked = get_value(details, "linked_accessions", [])
                    if linked:
                        st.write("Accessions verified in article text: " + ", ".join(linked))
                    for evidence in get_value(details, "methods_evidence", []):
                        st.write("; ".join(evidence.get("observations", [])))
                        st.caption("Source section: " + evidence.get("section", "Methods"))
                        st.text(evidence.get("excerpt", ""))

                    if journal:
                        st.write(
                            f"**Journal:** "
                            f"{escape(clean_ui_value(journal))}"
                        )

                    if pubdate:
                        st.write(
                            f"**Publication date:** "
                            f"{escape(clean_ui_value(pubdate))}"
                        )

                    if authors:
                        st.write(
                            f"**Authors:** "
                            f"{escape(clean_ui_value(', '.join(authors)))}"
                        )

                    if url:
                        st.markdown(
                            f"[Open source record]"
                            f"({escape(clean_ui_value(url))})"
                        )

            warnings = get_value(
                source_aware_evidence,
                "warnings",
                [],
            )

            if warnings:
                with st.expander(
                    f"Source-enrichment warnings ({len(warnings)})",
                    expanded=False,
                ):
                    for warning in warnings:
                        st.markdown(
                            f"- {escape(clean_ui_value(warning))}",
                            unsafe_allow_html=True,
                        )

    with tabs[6], st.expander("Full narrative report"):
        render_section_title(
            "Dataset Report",
            "Integrated information available from the reporting layer.",
        )


        # ------------------------------------------------------
        # Summary
        # ------------------------------------------------------

        summary = get_value(
            report,
            "summary",
            "",
        )

        if summary:

            st.subheader(
                "Summary"
            )

            st.markdown(
                f"""
                <div class="report-text">
                    {escape(clean_ui_value(summary))}
                </div>
                """,
                unsafe_allow_html=True,
            )


        # ------------------------------------------------------
        # Sequencing interpretation
        # ------------------------------------------------------

        sequencing = get_value(
            report,
            "sequencing",
            "",
        )

        if sequencing:

            st.subheader(
                "Sequencing interpretation"
            )

            st.markdown(
                f"""
                <div class="report-text">
                    {escape(clean_ui_value(sequencing))}
                </div>
                """,
                unsafe_allow_html=True,
            )


        # ------------------------------------------------------
        # Technical characteristics
        # ------------------------------------------------------

        technical_characteristics = []

        library_strategy = clean_ui_value(
            get_value(
                metadata.experiment,
                "library_strategy",
                "",
            )
        )

        library_layout = clean_ui_value(
            get_value(
                metadata.experiment,
                "library_layout",
                "",
            )
        )

        platform = clean_ui_value(
            get_value(
                metadata.experiment,
                "platform",
                "",
            )
        )

        instrument = clean_ui_value(
            get_value(
                metadata.experiment,
                "instrument",
                "",
            )
        )

        if library_strategy not in ("", "—"):
            technical_characteristics.append(
                f"Library strategy: {library_strategy}"
            )

        if library_layout not in ("", "—"):
            technical_characteristics.append(
                f"Read layout: {library_layout}"
            )

        if platform not in ("", "—"):
            technical_characteristics.append(
                f"Platform: {platform}"
            )

        if instrument not in ("", "—"):
            technical_characteristics.append(
                f"Instrument: {instrument}"
            )

        total_spots = get_value(
            metadata.run,
            "total_spots",
            None,
        )

        if total_spots is not None:
            technical_characteristics.append(
                f"Reported spots: {format_number(total_spots)}"
            )

        public = get_value(
            metadata.run,
            "public",
            None,
        )

        # GEO Series records are public repository records even when the
        # representative run-level metadata object has no SRR/public flag.
        input_accession = str(
            get_value(
                result,
                "accession",
                "",
            )
            or ""
        ).strip().upper()

        if input_accession.startswith("GSE"):
            public = True


        # GEO Series records are public repository records even when representative SRA run-level metadata does not expose the public flag directly.
        if str(getattr(result, "accession", "")).upper().startswith("GSE"):
            public = True

        if isinstance(public, bool):
            technical_characteristics.append(
                f"Public: {'Yes (GEO)' if input_accession.startswith('GSE') else ('Yes' if public else 'No')}"
            )

        if technical_characteristics:

            st.subheader(
                "Technical characteristics"
            )

            for characteristic in technical_characteristics:

                st.markdown(
                    f"- {escape(characteristic)}",
                    unsafe_allow_html=True,
                )


        # ------------------------------------------------------
        # Limitations
        # ------------------------------------------------------

        limitations = get_value(
            report,
            "limitations",
            [],
        )

        if limitations:

            st.subheader(
                "Limitations"
            )

            for limitation in limitations:

                st.markdown(
                    f"- {escape(clean_ui_value(limitation))}",
                    unsafe_allow_html=True,
                )


        # ======================================================
        # Structured Metadata
        # ======================================================

    with tabs[6]:
        with st.expander(
            "View structured metadata"
        ):

            metadata_dict = object_to_dict(
                metadata
            )

            st.json(
                metadata_dict
            )


        # ======================================================
        # Normalization Details
        # ======================================================

        with st.expander(
            "View normalization details"
        ):

            normalization_dict = object_to_dict(
                normalization
            )

            st.json(
                normalization_dict
            )


        # ======================================================
        # Validation Details
        # ======================================================

        with st.expander(
            "View validation details"
        ):

            validation_dict = object_to_dict(
                validation
            )

            st.json(
                validation_dict
            )


        # ======================================================
        # Complete Inspection Result
        # ======================================================

        with st.expander(
            "View complete inspection result"
        ):

            result_dict = object_to_dict(
                result
            )

            st.json(
                result_dict
            )


        # ======================================================
        # Export
        # ======================================================

        render_section_title(
            "Export"
        )


        result_dict = object_to_dict(
            result
        )


        # ------------------------------------------------------
        # JSON
        # ------------------------------------------------------

        json_data = json.dumps(
            result_dict,
            indent=2,
            ensure_ascii=False,
            default=str,
        )


        col1, col2 = st.columns(2)
        quick_json, quick_pdf = quick_exports.columns(2)
        quick_json.download_button("Save full record · JSON", json_data, f"{accession}_inspection.json",
                                   "application/json", key="quick_json", width="stretch")

        with col1:
            st.download_button(
                label="⬇️ Download inspection result (JSON)",
                data=json_data,
                file_name=f"{accession}_inspection.json",
                mime="application/json",
                width="stretch",
            )


        # ------------------------------------------------------
        # PDF
        # ------------------------------------------------------

        with col2:

            try:

                pdf_data = build_pdf(
                    result,
                    accession,
                    files=files,
                )

                quick_pdf.download_button("Save report · PDF", pdf_data, f"{accession}_inspection.pdf",
                                          "application/pdf", key="quick_pdf", width="stretch")
                st.download_button(
                    label="Download inspection report (PDF)",
                    data=pdf_data,
                    file_name=f"{accession}_inspection.pdf",
                    mime="application/pdf",
                    width="stretch",
                )

            except RuntimeError as exc:

                st.warning(
                    str(exc)
                )

            except Exception as exc:

                logging.exception(
                    "PDF report generation failed for accession %s",
                    accession,
                )

                st.error(
                    f"PDF report could not be generated ({type(exc).__name__}): {exc}"
                )

# ==========================================================
# Application Footer
# ==========================================================

render_html(
    """
    <div class="scout-footer">
        <div>
            <strong>RNASeq Scout</strong>
            &nbsp;·&nbsp; v0.1.0
            &nbsp;·&nbsp; Open-source scientific workflow
        </div>
        <div>
            Developed by Dr. G. Shankar &nbsp;·&nbsp; Dr. Ranjana Soni
        </div>
        <div>
            Evidence-aware public RNA-seq dataset inspection
        </div>
    </div>
    """
)
