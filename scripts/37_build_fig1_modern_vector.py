#!/usr/bin/env python3
"""
37_build_fig1_modern_vector.py
Generates a publication-grade (NeurIPS / Nature Methods editorial aesthetic)
100% lossless vector PDF + 300-DPI PNG for Figure 1 using modern HTML+SVG
rendered directly via headless Chromium (--print-to-pdf).
"""
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path("/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper")
FIGS = ROOT / "paper_outputs/figures"
ART = Path("/Users/lichen/.gemini/antigravity/brain/a4d5a0d8-c9a1-4947-82a2-e85d8f270f12")
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

HTML_CONTENT = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<style>
  @page {
    size: 1180px 714px;
    margin: 0;
  }
  * {
    box-sizing: border-box;
    margin: 0;
    padding: 0;
  }
  html, body {
    width: 1180px;
    height: 714px;
    overflow: hidden;
    background: #FFFFFF;
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    color: #0F172A;
    -webkit-font-smoothing: antialiased;
  }
  .canvas {
    position: relative;
    width: 1180px;
    height: 714px;
    background: #FFFFFF;
  }

  /* Soft zone containers */
  .zone {
    position: absolute;
    border-radius: 14px;
    border: 1.4px solid;
  }
  .zone-fast {
    left: 224px; top: 18px; width: 676px; height: 200px;
    background: linear-gradient(180deg, #F0F7FF 0%, #F8FBFF 100%);
    border-color: #BAE6FD;
  }
  .zone-slow {
    left: 224px; top: 340px; width: 676px; height: 194px;
    background: linear-gradient(180deg, #FFFBEB 0%, #FFFDF5 100%);
    border-color: #FDE68A;
  }
  .zone-label {
    position: absolute;
    top: 8px; left: 14px;
    font-size: 10.5px;
    font-weight: 700;
    letter-spacing: 0.05em;
    text-transform: uppercase;
    display: flex;
    align-items: center;
    gap: 7px;
  }
  .zone-badge {
    font-size: 9.4px;
    font-weight: 600;
    letter-spacing: 0.01em;
    text-transform: none;
    padding: 1.5px 7.5px;
    border-radius: 999px;
  }

  /* Individual crisp cards */
  .card {
    position: absolute;
    background: #FFFFFF;
    border-radius: 10px;
    border: 1.25px solid #E2E8F0;
    box-shadow: 0 2px 6px rgba(15, 23, 42, 0.05), 0 1px 2px rgba(15, 23, 42, 0.04);
    padding: 10px 11px;
  }
  .card-head {
    display: flex;
    align-items: center;
    gap: 7px;
    margin-bottom: 6px;
  }
  .icon-box {
    width: 24px;
    height: 24px;
    border-radius: 6px;
    display: flex;
    align-items: center;
    justify-content: center;
    flex-shrink: 0;
  }
  .mod-tag {
    font-size: 9.2px;
    font-weight: 700;
    padding: 1px 5px;
    border-radius: 4px;
    letter-spacing: 0.02em;
    vertical-align: 0.5px;
  }
  .card-title {
    font-size: 11.6px;
    font-weight: 700;
    color: #0F172A;
    line-height: 1.15;
    white-space: nowrap;
  }
  .card-sub {
    font-size: 9.4px;
    color: #64748B;
    line-height: 1.2;
    margin-top: 1px;
  }

  /* Compact bullet list */
  .blist {
    list-style: none;
    margin-top: 5px;
    display: flex;
    flex-direction: column;
    gap: 3.5px;
  }
  .blist li {
    font-size: 10.1px;
    color: #334155;
    line-height: 1.28;
    padding-left: 10px;
    position: relative;
  }
  .blist li::before {
    content: "";
    position: absolute;
    left: 1px;
    top: 5px;
    width: 4px;
    height: 4px;
    border-radius: 50%;
    background: #94A3B8;
  }
  .blist.blue li::before { background: #0284C7; }
  .blist.emerald li::before { background: #059669; }
  .blist.amber li::before { background: #D97706; }
  .blist.slate li::before { background: #64748B; }

  .mono {
    font-family: Menlo, Consolas, "Courier New", monospace;
    font-size: 9.2px;
  }
  .math {
    font-family: "Times New Roman", Georgia, serif;
    font-style: italic;
  }
  .pill {
    display: inline-block;
    font-size: 9px;
    font-weight: 600;
    padding: 1.5px 6px;
    border-radius: 5px;
    line-height: 1.25;
    white-space: nowrap;
  }

  /* Incoming study thumbnails */
  .in-row {
    display: flex;
    align-items: center;
    gap: 8px;
    padding: 5px 6px;
    border-radius: 7px;
    background: #F8FAFC;
    border: 1px solid #E2E8F0;
    margin-bottom: 5.5px;
  }
  .in-row:last-child { margin-bottom: 0; }
  .in-txt { font-size: 10px; color: #1E293B; font-weight: 700; line-height: 1.2; }
  .in-sub { font-size: 8.8px; color: #64748B; line-height: 1.15; margin-top: 1px; }

  /* Worked example card */
  .ex-box {
    border-radius: 7px;
    padding: 6px 7px;
    border: 1px solid;
    margin-top: 6px;
  }
  .ex-head {
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 4px;
    font-size: 9.4px;
    font-weight: 700;
    margin-bottom: 3px;
  }
  .ex-quote {
    font-size: 9.0px;
    color: #334155;
    font-style: italic;
    line-height: 1.25;
  }

  /* Mini contingency table */
  .ctab {
    border-collapse: collapse;
    font-size: 8.4px;
    width: 100%;
    margin-top: 4px;
    text-align: center;
    font-family: Menlo, Consolas, monospace;
  }
  .ctab th, .ctab td {
    border: 1px solid #CBD5E1;
    padding: 1.8px 3px;
  }
  .ctab th { background: #F1F5F9; color: #475569; font-weight: 600; }
  .ctab td.hi { background: #FEF3C7; color: #92400E; font-weight: 700; }

  /* M6 layer rows */
  .m6-row {
    display: flex;
    align-items: center;
    gap: 6px;
    padding: 5px 6.5px;
    border-radius: 6px;
    background: #F0FDF4;
    border: 1px solid #BBF7D0;
    margin-bottom: 5px;
  }
  .m6-row:last-child { margin-bottom: 0; }
  .m6-badge {
    font-size: 8.8px;
    font-weight: 800;
    color: #FFFFFF;
    background: #059669;
    padding: 1.5px 5px;
    border-radius: 4px;
    flex-shrink: 0;
  }
  .m6-txt {
    font-size: 9.5px;
    color: #064E3B;
    line-height: 1.2;
    font-weight: 500;
  }

  /* Registry chips */
  .reg-grid {
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 8px;
    margin-top: 6px;
  }
  .reg-chip {
    background: #FFFFFF;
    border: 1px solid #DDD6FE;
    border-radius: 7px;
    padding: 5px 8px;
    display: flex;
    align-items: center;
    gap: 7px;
  }
  .reg-sym {
    font-family: "Times New Roman", Georgia, serif;
    font-style: italic;
    font-weight: 700;
    font-size: 13px;
    color: #6D28D9;
    background: #F5F3FF;
    border: 1px solid #DDD6FE;
    border-radius: 6px;
    width: 28px;
    height: 26px;
    display: flex;
    align-items: center;
    justify-content: center;
    flex-shrink: 0;
  }

  /* Footer legend */
  .legend {
    position: absolute;
    left: 18px; right: 18px; bottom: 10px;
    height: 28px;
    display: flex;
    align-items: center;
    justify-content: center;
    gap: 18px;
    background: #F8FAFC;
    border: 1px solid #E2E8F0;
    border-radius: 8px;
    font-size: 9.8px;
    color: #334155;
    font-weight: 500;
  }
  .leg-item {
    display: inline-flex;
    align-items: center;
    gap: 5px;
  }
  .leg-dot {
    width: 11px;
    height: 11px;
    border-radius: 3px;
    border: 1.2px solid;
    flex-shrink: 0;
  }

  /* SVG arrow overlay */
  .arrows-svg {
    position: absolute;
    top: 0; left: 0;
    width: 1180px;
    height: 714px;
    pointer-events: none;
    z-index: 20;
  }
</style>
</head>
<body>
<div class="canvas">

  <!-- ==================== 1. LEFT COLUMN: INCOMING STUDY ==================== -->
  <div class="card" style="left:18px; top:18px; width:174px; height:204px; border-color:#CBD5E1;">
    <div class="card-head" style="margin-bottom:7px;">
      <div class="icon-box" style="background:#F1F5F9; border:1px solid #CBD5E1;">
        <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="#334155" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><path d="M21 16V8a2 2 0 0 0-1-1.73l-7-4a2 2 0 0 0-2 0l-7 4A2 2 0 0 0 3 8v8a2 2 0 0 0 1 1.73l7 4a2 2 0 0 0 2 0l7-4A2 2 0 0 0 21 16z"/><polyline points="3.27 6.96 12 12.01 20.73 6.96"/><line x1="12" y1="22.08" x2="12" y2="12"/></svg>
      </div>
      <div>
        <div class="card-title">Study Package <span class="math">S</span><sub><span class="math">t</span></sub></div>
        <div class="card-sub">Unstructured input</div>
      </div>
    </div>

    <div class="in-row">
      <svg width="24" height="20" viewBox="0 0 24 20" style="flex-shrink:0;">
        <rect x="0" y="0" width="5" height="5" rx="1" fill="#0284C7"/>
        <rect x="6" y="0" width="5" height="5" rx="1" fill="#38BDF8"/>
        <rect x="12" y="0" width="5" height="5" rx="1" fill="#BAE6FD"/>
        <rect x="18" y="0" width="5" height="5" rx="1" fill="#0369A1"/>
        <rect x="0" y="6" width="5" height="5" rx="1" fill="#7DD3FC"/>
        <rect x="6" y="6" width="5" height="5" rx="1" fill="#0284C7"/>
        <rect x="12" y="6" width="5" height="5" rx="1" fill="#0EA5E9"/>
        <rect x="18" y="6" width="5" height="5" rx="1" fill="#E0F2FE"/>
        <rect x="0" y="12" width="5" height="5" rx="1" fill="#0369A1"/>
        <rect x="6" y="12" width="5" height="5" rx="1" fill="#BAE6FD"/>
        <rect x="12" y="12" width="5" height="5" rx="1" fill="#0284C7"/>
        <rect x="18" y="12" width="5" height="5" rx="1" fill="#38BDF8"/>
      </svg>
      <div>
        <div class="in-txt">Count Matrix <span class="math">X</span><sub><span class="math">t</span></sub></div>
        <div class="in-sub">Integer RNA-seq counts</div>
      </div>
    </div>

    <div class="in-row">
      <svg width="24" height="20" viewBox="0 0 24 20" style="flex-shrink:0;">
        <rect x="1" y="1" width="22" height="18" rx="2" fill="#FFFFFF" stroke="#94A3B8" stroke-width="1.2"/>
        <rect x="1" y="1" width="22" height="5" rx="1.5" fill="#CBD5E1"/>
        <line x1="8" y1="6" x2="8" y2="19" stroke="#CBD5E1" stroke-width="1"/>
        <line x1="16" y1="6" x2="16" y2="19" stroke="#CBD5E1" stroke-width="1"/>
        <line x1="1" y1="12" x2="23" y2="12" stroke="#E2E8F0" stroke-width="1"/>
      </svg>
      <div>
        <div class="in-txt">Sample Sheet <span class="math">M</span><sub><span class="math">t</span></sub></div>
        <div class="in-sub">Heterogeneous columns</div>
      </div>
    </div>

    <div class="in-row">
      <svg width="24" height="20" viewBox="0 0 24 20" style="flex-shrink:0;">
        <rect x="1" y="2" width="22" height="3" rx="1.5" fill="#94A3B8"/>
        <rect x="1" y="8" width="14" height="3.5" rx="1.5" fill="#F59E0B"/>
        <rect x="17" y="8" width="6" height="3" rx="1.5" fill="#CBD5E1"/>
        <rect x="1" y="14" width="18" height="3" rx="1.5" fill="#CBD5E1"/>
      </svg>
      <div>
        <div class="in-txt">Prose &amp; Query</div>
        <div class="in-sub">Notes <span class="math">d</span><sub><span class="math">t</span></sub>, contrast <span class="math">q</span><sub><span class="math">t</span></sub>, opt. <span class="math">p</span><sub><span class="math">t</span></sub></div>
      </div>
    </div>
  </div>

  <!-- ==================== 2. LEFT BOTTOM: WORKED EXAMPLE ==================== -->
  <div class="card" style="left:18px; top:246px; width:174px; height:412px; background:#F8FAFC; border-color:#CBD5E1;">
    <div class="card-head" style="margin-bottom:5px;">
      <div class="icon-box" style="background:#E2E8F0; border:1px solid #CBD5E1;">
        <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="#334155" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="10"/><line x1="12" y1="16" x2="12" y2="12"/><line x1="12" y1="8" x2="12.01" y2="8"/></svg>
      </div>
      <div>
        <div class="card-title" style="font-size:10.9px;">Algebra vs. Semantics</div>
        <div class="card-sub">Worked example</div>
      </div>
    </div>

    <div style="font-size:9.5px; color:#334155; line-height:1.3; margin-bottom:4px;">
      M1 detects identical <strong>1:1 colinearity</strong> between <span class="mono" style="background:#E2E8F0;padding:0.5px 3px;border-radius:3px;">col_x</span> and <span class="mono" style="background:#E2E8F0;padding:0.5px 3px;border-radius:3px;">cond</span>:
    </div>

    <table class="ctab">
      <tr><th>col_x \ cond</th><th>Ctrl</th><th>Trt</th></tr>
      <tr><td><strong>A</strong></td><td class="hi">4</td><td>0</td></tr>
      <tr><td><strong>B</strong></td><td>0</td><td class="hi">4</td></tr>
    </table>

    <div style="font-size:9.1px; color:#64748B; text-align:center; margin:5px 0 3px;">
      Same matrix, opposite decisions:
    </div>

    <div class="ex-box" style="background:#ECFDF5; border-color:#A7F3D0;">
      <div class="ex-head" style="color:#065F46;">
        <span>Redundant Alias</span>
        <span class="pill" style="background:#059669; color:#FFF; font-size:8px; padding:1px 4.5px;">EXECUTE</span>
      </div>
      <div class="ex-quote">&ldquo;col_x is an alternate label for condition&rdquo;</div>
      <div style="font-size:8.7px; color:#047857; margin-top:3px; font-weight:600;">&rarr; Drop alias, run <span class="mono">~ cond</span></div>
    </div>

    <div class="ex-box" style="background:#FFF5F5; border-color:#FECACA;">
      <div class="ex-head" style="color:#991B1B;">
        <span>Library Confound</span>
        <span class="pill" style="background:#DC2626; color:#FFF; font-size:8px; padding:1px 4.5px;">ABSTAIN</span>
      </div>
      <div class="ex-quote">&ldquo;Ctrl prepared in batch A, Trt in batch B&rdquo;</div>
      <div style="font-size:8.7px; color:#B91C1C; margin-top:3px; font-weight:600;">&rarr; Non-identifiable, halt</div>
    </div>

    <div class="ex-box" style="background:#FFFBEB; border-color:#FDE68A;">
      <div class="ex-head" style="color:#92400E;">
        <span>Unquoted Role</span>
        <span class="pill" style="background:#D97706; color:#FFF; font-size:8px; padding:1px 4.5px;">NO-INFO</span>
      </div>
      <div class="ex-quote">No verbatim substring in <span class="math">d</span><sub><span class="math">t</span></sub></div>
      <div style="font-size:8.7px; color:#B45309; margin-top:3px; font-weight:600;">&rarr; Fail-closed (0 false deliv.)</div>
    </div>
  </div>

  <!-- ==================== 3. TOP LANE: ZERO-LLM FAST PATH ==================== -->
  <div class="zone zone-fast">
    <div class="zone-label" style="color:#0369A1;">
      <span>Zero-LLM Fast Path</span>
      <span class="zone-badge" style="background:#E0F2FE; color:#0369A1; border:1px solid #BAE6FD;">Deterministic Algebra &amp; Locked Kernel &middot; 0 API Tokens</span>
    </div>

    <!-- M1: left 14, width 192 -> right 206 (abs 238..430) -->
    <div class="card" style="left:14px; top:34px; width:192px; height:156px; border-color:#BAE6FD;">
      <div class="card-head">
        <div class="icon-box" style="background:#E0F2FE; color:#0284C7;">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><rect x="3" y="3" width="7" height="7"/><rect x="14" y="3" width="7" height="7"/><rect x="14" y="14" width="7" height="7"/><rect x="3" y="14" width="7" height="7"/></svg>
        </div>
        <div>
          <div class="card-title"><span class="mod-tag" style="background:#0284C7;color:#FFF;">M1</span> Structural Probe</div>
          <div class="card-sub">Pure algebraic inspection</div>
        </div>
      </div>
      <div style="display:flex; gap:4px; margin-bottom:4px;">
        <span class="pill" style="background:#F0F9FF; color:#0369A1; border:1px solid #BAE6FD;">QR rank(<span class="math">Z</span>)</span>
        <span class="pill" style="background:#F0F9FF; color:#0369A1; border:1px solid #BAE6FD;">cross-tabs</span>
      </div>
      <ul class="blist blue">
        <li>Strict ID alignment &amp; integer check</li>
        <li>Flags 1:1 colinearity &amp; nesting</li>
        <li>Verifies <span class="math">n</span><sub>bio</sub> &ge; 2 &amp; full rank</li>
      </ul>
    </div>

    <!-- M2: left 228, width 192 -> right 420 (abs 452..644) -->
    <div class="card" style="left:228px; top:34px; width:192px; height:156px; border-color:#BAE6FD;">
      <div class="card-head">
        <div class="icon-box" style="background:#E0F2FE; color:#0284C7;">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><path d="M12 22s8-4 8-10V5l-8-3-8 3v7c0 6 8 10 8 10z"/><polyline points="9 12 11 14 15 10"/></svg>
        </div>
        <div>
          <div class="card-title"><span class="mod-tag" style="background:#0284C7;color:#FFF;">M2</span> Contract Matcher</div>
          <div class="card-sub">Role cache &amp; guard router</div>
        </div>
      </div>
      <div style="background:#F5F3FF; border:1px solid #DDD6FE; border-radius:5px; padding:3px 6px; font-size:8.9px; color:#5B21B6; font-weight:600; margin-bottom:4px;">
        Key: <span class="mono">(col, pattern)</span> &isin; <span class="math">&Phi;</span><sub><span class="math">t</span></sub> ?
      </div>
      <ul class="blist blue">
        <li>Matches verified contracts <span class="math">&Phi;</span><sub><span class="math">t</span></sub>, <span class="math">K</span><sub><span class="math">t</span></sub></li>
        <li>Cache hit &rarr; 0-LLM execution</li>
        <li>Novel col / regime &rarr; Slow Path</li>
      </ul>
    </div>

    <!-- M3: left 480, width 182 -> right 662 (abs 704..886) -->
    <div class="card" style="left:480px; top:34px; width:182px; height:156px; border-color:#A7F3D0; background:linear-gradient(180deg, #FFFFFF 0%, #F7FEFA 100%);">
      <div class="card-head">
        <div class="icon-box" style="background:#D1FAE5; color:#059669;">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><polyline points="4 17 10 11 4 5"/><line x1="12" y1="19" x2="20" y2="19"/></svg>
        </div>
        <div>
          <div class="card-title"><span class="mod-tag" style="background:#059669;color:#FFF;">M3</span> Locked R Kernel</div>
          <div class="card-sub">Parameterized execution</div>
        </div>
      </div>
      <div style="background:#ECFDF5; border:1px solid #A7F3D0; border-radius:5px; padding:2.5px 6px; font-size:8.9px; color:#065F46; font-weight:700; margin-bottom:4px;">
        <span class="mono">R 4.5.3 &middot; DESeq2 1.50.2</span>
      </div>
      <ul class="blist emerald">
        <li>Explicit ID align &amp; run collapse</li>
        <li>Host-anchored Wald contrast</li>
        <li>Emits <span class="mono">fitted_audit.json</span></li>
      </ul>
    </div>
  </div>

  <!-- ==================== 4. MIDDLE CORRIDOR: EPISTEMIC STOP GATE ==================== -->
  <div class="card" style="left:552px; top:246px; width:348px; height:72px; background:#FFF5F5; border-color:#FECACA; padding:8px 11px;">
    <div style="display:flex; align-items:center; justify-content:space-between; margin-bottom:5px;">
      <div style="display:flex; align-items:center; gap:6px;">
        <div class="icon-box" style="width:20px; height:20px; background:#FEE2E2; color:#DC2626;">
          <svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"><polygon points="7.86 2 16.14 2 22 7.86 22 16.14 16.14 22 7.86 22 2 16.14 2 7.86 7.86 2"/><line x1="12" y1="8" x2="12" y2="12"/><line x1="12" y1="16" x2="12.01" y2="16"/></svg>
        </div>
        <span style="font-size:11.5px; font-weight:700; color:#991B1B;">Epistemic Stop Gate</span>
      </div>
      <span class="pill" style="background:#DC2626; color:#FFFFFF; font-size:8.6px;">Fail-Closed &middot; 0 False Delivery</span>
    </div>
    <div style="display:flex; flex-direction:column; gap:3px; font-size:9.4px; color:#7F1D1D;">
      <div><span class="mono" style="font-weight:700; background:#FEE2E2; padding:0.5px 4px; border-radius:3px;">ABSTAIN</span>&nbsp; Batch confound, <span class="math">n</span><sub>bio</sub> &lt; 2, 1-donor scRNA, cross-species</div>
      <div><span class="mono" style="font-weight:700; background:#FEE2E2; padding:0.5px 4px; border-radius:3px;">INSUFFICIENT_INFO</span>&nbsp; Missing or unquoted critical provenance</div>
    </div>
  </div>

  <!-- ==================== 5. BOTTOM LANE: SLOW PATH + M6 GATE ==================== -->
  <div class="zone zone-slow">
    <div class="zone-label" style="color:#B45309; left:14px;">
      <span>Slow Path</span>
    </div>
    <div class="zone-label" style="color:#92400E; left:144px;">
      <span class="zone-badge" style="background:#FEF3C7; color:#92400E; border:1px solid #FDE68A;">Evidence-Quoted Compilation &amp; Verification Gate &middot; Cache Miss / Unseen Schema</span>
    </div>

    <!-- M4: left 14, width 196 (abs 238..434, y=374..520) -->
    <div class="card" style="left:14px; top:34px; width:196px; height:146px; border-color:#FDE68A;">
      <div class="card-head">
        <div class="icon-box" style="background:#FEF3C7; color:#D97706;">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><path d="M21 15a2 2 0 0 1-2 2H7l-4 4V5a2 2 0 0 1 2-2h14a2 2 0 0 1 2 2z"/></svg>
        </div>
        <div>
          <div class="card-title"><span class="mod-tag" style="background:#D97706;color:#FFF;">M4</span> Role Binding</div>
          <div class="card-sub">LLM + host substring check</div>
        </div>
      </div>
      <div style="background:#FFFBEB; border:1px solid #FDE68A; border-radius:6px; padding:4.5px 6.5px; margin-bottom:6px;">
        <div style="font-size:8.9px; color:#92400E; font-style:italic; line-height:1.25;">&ldquo;&hellip;two <span style="background:#FDE68A; padding:0 2.5px; border-radius:2px; font-weight:700;">seq_batch</span> runs&hellip;&rdquo;</div>
        <div style="font-size:8.4px; color:#059669; font-weight:700; margin-top:2px;">&#10003; Verbatim substring in <span class="math">d</span><sub><span class="math">t</span></sub></div>
      </div>
      <ul class="blist amber">
        <li>Maps columns to role taxonomy</li>
        <li>Unquoted &rarr; fail-closed stop</li>
      </ul>
    </div>

    <!-- M5: left 232, width 196 (abs 456..652, y=374..520) -->
    <div class="card" style="left:232px; top:34px; width:196px; height:146px; border-color:#FDE68A;">
      <div class="card-head">
        <div class="icon-box" style="background:#FEF3C7; color:#D97706;">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><polyline points="16 18 22 12 16 6"/><polyline points="8 6 2 12 8 18"/></svg>
        </div>
        <div>
          <div class="card-title"><span class="mod-tag" style="background:#D97706;color:#FFF;">M5</span> Guarded Compile</div>
          <div class="card-sub">Constrained spec synthesis</div>
        </div>
      </div>
      <div style="background:#F8FAFC; border:1px solid #CBD5E1; border-radius:6px; padding:4.5px 6px; margin-bottom:6px; display:flex; align-items:center; justify-content:space-between; gap:4px;">
        <span class="mono" style="font-weight:700; font-size:8.7px; color:#0F172A;">~ seq_batch + cond</span>
        <span class="pill" style="background:#E2E8F0; color:#334155; font-size:7.6px; padding:1px 4px;">Locked</span>
      </div>
      <ul class="blist amber">
        <li>Compiles formula &amp; collapse spec</li>
        <li>LLM cannot weaken rank guards</li>
      </ul>
    </div>

    <!-- M6: left 450, width 212 (abs 674..886, y=374..520) -->
    <div class="card" style="left:450px; top:34px; width:212px; height:146px; border-color:#6EE7B7; background:linear-gradient(180deg, #FFFFFF 0%, #F4FDF9 100%);">
      <div class="card-head" style="margin-bottom:5px;">
        <div class="icon-box" style="background:#D1FAE5; color:#059669;">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><path d="M12 22s8-4 8-10V5l-8-3-8 3v7c0 6 8 10 8 10z"/><path d="M9 12l2 2 4-4"/></svg>
        </div>
        <div>
          <div class="card-title"><span class="mod-tag" style="background:#059669;color:#FFF;">M6</span> 3-Layer Gate <span style="font-size:8.8px; color:#059669; font-weight:700;">(0 LLM)</span></div>
          <div class="card-sub">Oracle-free branch verification</div>
        </div>
      </div>
      <div class="m6-row">
        <span class="m6-badge">L1</span>
        <span class="m6-txt">Fitted <span class="mono">dds</span> direction anchor</span>
      </div>
      <div class="m6-row">
        <span class="m6-badge">L2</span>
        <span class="m6-txt">Reversal (&plusmn;LFC), ID shuffle, collapse</span>
      </div>
      <div class="m6-row">
        <span class="m6-badge">L3</span>
        <span class="m6-txt">Spec &amp; routing regression replay</span>
      </div>
    </div>
  </div>

  <!-- ==================== 6. PERSISTENT VERSIONED REGISTRY ==================== -->
  <div class="card" style="left:224px; top:572px; width:676px; height:86px; background:linear-gradient(180deg, #FAF8FF 0%, #F5F3FF 100%); border-color:#C4B5FD; padding:8px 12px;">
    <div style="display:flex; align-items:center; justify-content:space-between;">
      <div style="display:flex; align-items:center; gap:7px;">
        <div class="icon-box" style="width:22px; height:22px; background:#EDE9FE; color:#6D28D9;">
          <svg width="13" height="13" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><ellipse cx="12" cy="5" rx="9" ry="3"/><path d="M21 12c0 1.66-4 3-9 3s-9-1.34-9-3"/><path d="M3 5v14c0 1.66 4 3 9 3s9-1.34 9-3V5"/></svg>
        </div>
        <span style="font-size:11.6px; font-weight:700; color:#4C1D95;">Persistent Versioned Registry&nbsp; <span class="math">R</span><sub><span class="math">t</span></sub> = (<span class="math">K</span><sub><span class="math">t</span></sub>, <span class="math">&Phi;</span><sub><span class="math">t</span></sub>, <span class="math">E</span><sub><span class="math">t</span></sub>)</span>
      </div>
      <span class="pill" style="background:#6D28D9; color:#FFFFFF; font-size:8.8px;">Training-Free &middot; Zero LLM Weight Updates</span>
    </div>
    <div class="reg-grid">
      <div class="reg-chip">
        <div class="reg-sym">K<sub>t</sub></div>
        <div>
          <div style="font-size:9.8px; font-weight:700; color:#1E293B;">Capsule Specs</div>
          <div style="font-size:8.6px; color:#64748B;">Admitted branches</div>
        </div>
      </div>
      <div class="reg-chip">
        <div class="reg-sym">&Phi;<sub>t</sub></div>
        <div>
          <div style="font-size:9.8px; font-weight:700; color:#1E293B;">Role Cache</div>
          <div style="font-size:8.6px; color:#64748B;">Evidence-bound roles</div>
        </div>
      </div>
      <div class="reg-chip">
        <div class="reg-sym">E<sub>t</sub></div>
        <div>
          <div style="font-size:9.8px; font-weight:700; color:#1E293B;">Replay Receipts</div>
          <div style="font-size:8.6px; color:#64748B;">Zero hidden labels</div>
        </div>
      </div>
    </div>
  </div>

  <!-- ==================== 7. RIGHT COLUMN: ISOLATED OFFLINE REFEREE ==================== -->
  <div class="card" style="left:944px; top:18px; width:218px; height:640px; background:linear-gradient(180deg, #F8FAFC 0%, #F1F5F9 100%); border:1.4px solid #CBD5E1; padding:13px 13px;">
    <div class="card-head" style="margin-bottom:9px;">
      <div class="icon-box" style="width:26px; height:26px; background:#FEE2E2; color:#DC2626; border:1px solid #FECACA;">
        <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.3" stroke-linecap="round" stroke-linejoin="round"><rect x="3" y="11" width="18" height="11" rx="2" ry="2"/><path d="M7 11V7a5 5 0 0 1 10 0v4"/></svg>
      </div>
      <div>
        <div class="card-title" style="font-size:12.2px;">Isolated Offline Referee</div>
        <div class="card-sub">Post-hoc evaluation only</div>
      </div>
    </div>

    <div style="background:#FFF5F5; border:1px solid #FECACA; border-radius:8px; padding:7px 9px; margin-bottom:11px; text-align:center;">
      <div style="font-size:9.9px; font-weight:800; color:#B91C1C; letter-spacing:0.03em;">&#10005; NEVER READ AT RUNTIME</div>
      <div style="font-size:8.9px; color:#7F1D1D; margin-top:2px;">Physical isolation &middot; 0 feedback</div>
    </div>

    <div style="background:#FFFFFF; border:1px solid #E2E8F0; border-radius:8px; padding:9px 10px; margin-bottom:11px;">
      <div style="font-size:9.8px; font-weight:700; color:#334155; text-transform:uppercase; letter-spacing:0.04em; margin-bottom:6px;">Engineering Guarantees</div>
      <ul class="blist slate">
        <li>Physical directory <span class="mono" style="background:#F1F5F9;padding:0.5px 3px;border-radius:3px;">referee/</span></li>
        <li>Zero shared Python imports</li>
        <li>Path-guard blocks runtime reads</li>
        <li><strong>8/8</strong> mutation tests verified</li>
      </ul>
    </div>

    <div style="background:#FFFFFF; border:1px solid #E2E8F0; border-radius:8px; padding:9px 10px; margin-bottom:11px;">
      <div style="font-size:9.8px; font-weight:700; color:#334155; text-transform:uppercase; letter-spacing:0.04em; margin-bottom:6px;">Offline Scoring Metrics</div>
      <div style="display:flex; flex-direction:column; gap:6px;">
        <div style="display:flex; align-items:center; gap:6px; font-size:9.9px; color:#1E293B;">
          <span style="color:#059669; font-weight:800;">&#10003;</span> Valid completion concordance
        </div>
        <div style="display:flex; align-items:center; gap:6px; font-size:9.9px; color:#1E293B;">
          <span style="color:#059669; font-weight:800;">&#10003;</span> Exact 3-state stop fidelity
        </div>
        <div style="display:flex; align-items:center; gap:6px; font-size:9.9px; color:#1E293B;">
          <span style="color:#059669; font-weight:800;">&#10003;</span> All-task false delivery rate
        </div>
        <div style="display:flex; align-items:center; gap:6px; font-size:9.9px; color:#1E293B;">
          <span style="color:#059669; font-weight:800;">&#10003;</span> ERCC92 &amp; DEG reference match
        </div>
      </div>
    </div>

    <div style="background:#FFFFFF; border:1px solid #E2E8F0; border-radius:8px; padding:9px 10px;">
      <div style="font-size:9.8px; font-weight:700; color:#334155; text-transform:uppercase; letter-spacing:0.04em; margin-bottom:5px;">Audited Scope</div>
      <div style="font-size:9.6px; color:#475569; line-height:1.45;">
        &bull; 229 hash-locked bulk cohorts<br>
        &bull; 9 public cohorts (<span class="mono">R1&ndash;R8</span>)<br>
        &bull; 9 LLMs &times; matched <span class="mono">sim55</span><br>
        &bull; 24 scRNA pseudobulk cohorts<br>
        &bull; <strong>5,662</strong> audited runs total
      </div>
    </div>
  </div>

  <!-- ==================== 8. VECTOR ARROWS & FIREWALL OVERLAY ==================== -->
  <svg class="arrows-svg" viewBox="0 0 1180 714" xmlns="http://www.w3.org/2000/svg">
    <defs>
      <marker id="arr-slate" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
        <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="#475569"/>
      </marker>
      <marker id="arr-blue" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
        <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="#0284C7"/>
      </marker>
      <marker id="arr-emerald" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
        <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="#059669"/>
      </marker>
      <marker id="arr-amber" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
        <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="#D97706"/>
      </marker>
      <marker id="arr-red" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
        <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="#DC2626"/>
      </marker>
      <marker id="arr-violet" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
        <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="#6D28D9"/>
      </marker>
      <marker id="arr-gray" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
        <path d="M 1 1.5 L 9 5 L 1 8.5 z" fill="#94A3B8"/>
      </marker>
    </defs>

    <!-- Study (right=192) -> M1 (left=238) -->
    <path d="M 192 128 L 235 128" fill="none" stroke="#475569" stroke-width="2.1" marker-end="url(#arr-slate)"/>

    <!-- M1 (right=430) -> M2 (left=452) -->
    <path d="M 430 128 L 449 128" fill="none" stroke="#0284C7" stroke-width="2.1" marker-end="url(#arr-blue)"/>

    <!-- M2 (right=644) -> M3 (left=704): generous 60px gap with centered pill -->
    <path d="M 644 128 L 701 128" fill="none" stroke="#059669" stroke-width="2.2" marker-end="url(#arr-emerald)"/>
    <rect x="652" y="102" width="44" height="19" rx="5" fill="#ECFDF5" stroke="#6EE7B7" stroke-width="1"/>
    <text x="674" y="114.5" text-anchor="middle" font-size="8.6" font-weight="700" fill="#065F46">0-LLM</text>
    <text x="674" y="143" text-anchor="middle" font-size="8.6" font-weight="600" fill="#059669">Hit</text>

    <!-- M2 (bottom=208) -> Epistemic Stop (top=246) -->
    <path d="M 608 208 L 608 243" fill="none" stroke="#DC2626" stroke-width="2.1" marker-end="url(#arr-red)"/>
    <rect x="616" y="218" width="136" height="18" rx="5" fill="#FFF5F5" stroke="#FECACA" stroke-width="1"/>
    <text x="684" y="230" text-anchor="middle" font-size="8.8" font-weight="700" fill="#B91C1C">Non-identifiable / conflict</text>

    <!-- M2 (bottom=208, x=524) -> M4 (top=374, x=336): clean 90° rounded orthogonal elbow, ZERO crossing -->
    <path d="M 524 208 L 524 274 Q 524 284 514 284 L 346 284 Q 336 284 336 294 L 336 371" fill="none" stroke="#D97706" stroke-width="2.1" marker-end="url(#arr-amber)"/>
    <rect x="352" y="273" width="156" height="21" rx="6" fill="#FFFBEB" stroke="#FCD34D" stroke-width="1.1"/>
    <text x="430" y="286.8" text-anchor="middle" font-size="9.1" font-weight="700" fill="#92400E">Cache miss / novel column</text>

    <!-- M4 (right=434) -> M5 (left=456) -->
    <path d="M 434 447 L 453 447" fill="none" stroke="#D97706" stroke-width="2.1" marker-end="url(#arr-amber)"/>

    <!-- M5 (right=652) -> M6 (left=674) -->
    <path d="M 652 447 L 671 447" fill="none" stroke="#059669" stroke-width="2.1" marker-end="url(#arr-emerald)"/>

    <!-- M6 (bottom=520) -> Registry (top=572) -->
    <path d="M 780 520 L 780 569" fill="none" stroke="#059669" stroke-width="2.2" marker-end="url(#arr-emerald)"/>
    <rect x="788" y="538" width="96" height="20" rx="6" fill="#ECFDF5" stroke="#6EE7B7" stroke-width="1.1"/>
    <text x="836" y="551" text-anchor="middle" font-size="9.1" font-weight="700" fill="#065F46">3/3 Pass: Admit</text>

    <!-- Registry -> M2 Fast Path return bus (planar route along x=208 alley, ZERO crossings!) -->
    <path d="M 224 615 L 214 615 Q 207 615 207 608 L 207 244 Q 207 236 215 236 L 474 236 Q 482 236 482 228 L 482 211" fill="none" stroke="#6D28D9" stroke-width="2.0" stroke-dasharray="5.5 3.5" marker-end="url(#arr-violet)"/>
    <rect x="242" y="226" width="218" height="20" rx="6" fill="#F5F3FF" stroke="#C4B5FD" stroke-width="1.1"/>
    <text x="351" y="239" text-anchor="middle" font-size="9.0" font-weight="700" fill="#5B21B6">Feeds M2 Role Cache (0-LLM Fast Path)</text>

    <!-- Post-run offline outputs crossing firewall (one-way only) -->
    <path d="M 886 128 L 941 128" fill="none" stroke="#94A3B8" stroke-width="1.6" stroke-dasharray="3.5 3" marker-end="url(#arr-gray)"/>
    <path d="M 900 282 L 941 282" fill="none" stroke="#94A3B8" stroke-width="1.6" stroke-dasharray="3.5 3" marker-end="url(#arr-gray)"/>

    <!-- Hard Isolation Vertical Firewall Line -->
    <line x1="922" y1="20" x2="922" y2="656" stroke="#DC2626" stroke-width="1.8" stroke-dasharray="6 4"/>
    <rect x="911" y="348" width="22" height="240" rx="11" fill="#FFF5F5" stroke="#FCA5A5" stroke-width="1.1"/>
    <text x="922" y="468" text-anchor="middle" font-size="8.8" font-weight="800" fill="#B91C1C" letter-spacing="0.06em" transform="rotate(-90 922 468)">HARD ISOLATION &middot; ZERO FEEDBACK</text>
  </svg>

  <!-- ==================== 9. BOTTOM LEGEND BAR ==================== -->
  <div class="legend">
    <div class="leg-item"><span class="leg-dot" style="background:#E0F2FE; border-color:#0284C7;"></span><span>Fast Path (0 LLM: M1, M2)</span></div>
    <div class="leg-item"><span class="leg-dot" style="background:#D1FAE5; border-color:#059669;"></span><span>Locked Kernel &amp; M6 Gate (0 LLM: M3, M6)</span></div>
    <div class="leg-item"><span class="leg-dot" style="background:#FEF3C7; border-color:#D97706;"></span><span>LLM-Assisted Slow Path (M4, M5)</span></div>
    <div class="leg-item"><span class="leg-dot" style="background:#EDE9FE; border-color:#6D28D9;"></span><span>Versioned Registry (<span class="math">K</span><sub><span class="math">t</span></sub>, <span class="math">&Phi;</span><sub><span class="math">t</span></sub>, <span class="math">E</span><sub><span class="math">t</span></sub>)</span></div>
    <div class="leg-item"><span class="leg-dot" style="background:#FEE2E2; border-color:#DC2626;"></span><span>Fail-Closed Stops &amp; Isolated Referee</span></div>
  </div>

</div>
</body>
</html>
"""

def build(preview_only: bool = True):
    out_pdf = FIGS / ("fig1_modern_preview.pdf" if preview_only else "fig1_architecture_overview.pdf")
    out_png = FIGS / ("fig1_modern_preview.png" if preview_only else "fig1_architecture_overview.png")
    with tempfile.TemporaryDirectory() as td:
        html_path = Path(td) / "fig1.html"
        html_path.write_text(HTML_CONTENT, encoding="utf-8")
        subprocess.run(
            [
                CHROME,
                "--headless=new",
                "--disable-gpu",
                "--no-sandbox",
                f"--print-to-pdf={out_pdf}",
                "--no-pdf-header-footer",
                "--print-to-pdf-no-header",
                str(html_path),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        prefix = Path(td) / "fig1_page"
        subprocess.run(
            ["pdftoppm", "-png", "-r", "300", "-singlefile", str(out_pdf), str(prefix)],
            check=True,
        )
        shutil.copy2(Path(f"{prefix}.png"), out_png)

    art_copy = ART / ("fig1_modern_preview.png" if preview_only else "fig1_architecture_overview.png")
    shutil.copy2(out_png, art_copy)
    info = subprocess.check_output(["pdfinfo", str(out_pdf)], text=True)
    pages = [l for l in info.splitlines() if "Pages:" in l or "Page size:" in l]
    print(f"Built {out_pdf.name} ({out_pdf.stat().st_size/1024:.1f} KB) | {' | '.join(pages)}")
    print(f"Built {out_png.name} ({out_png.stat().st_size/1024:.1f} KB) -> {art_copy}")

if __name__ == "__main__":
    import sys
    deploy = "--deploy" in sys.argv
    build(preview_only=not deploy)
