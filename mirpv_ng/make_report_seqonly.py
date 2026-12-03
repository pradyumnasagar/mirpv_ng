# mirpv_ng/make_report_seqonly.py
"""
HTML + PDF report generator for sequence-only mode.

Mirrors the sRNA-seq make_report.py visual style:
- Dark theme, Chart.js charts, lazy Fornac structure viewer (on-click only)

Entry point: generate_seqonly_report()
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
from typing import Optional


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _safe_float(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _safe_int(v, default=None):
    try:
        return int(v)
    except (TypeError, ValueError):
        return default


# ---------------------------------------------------------------------------
# HTML generation
# ---------------------------------------------------------------------------

_CSS = """
:root {
  --bg: #0f1117; --surface: #1a1d2e; --surface2: #252840;
  --accent: #6366f1; --accent2: #22d3ee; --green: #10b981;
  --red: #ef4444; --text: #e2e8f0; --muted: #94a3b8;
  --radius: 12px; --shadow: 0 4px 24px rgba(0,0,0,.4);
}
* { box-sizing: border-box; margin: 0; padding: 0; }
body { background: var(--bg); color: var(--text); font-family: 'Inter', sans-serif; }
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;600;700&display=swap');
header { background: linear-gradient(135deg,#1e1b4b,#0f172a);
  padding: 2rem 2.5rem; border-bottom: 1px solid #2d3748; }
header h1 { font-size: 1.9rem; font-weight: 700; color: var(--accent2); }
header p { color: var(--muted); margin-top: .4rem; }
.container { max-width: 1280px; margin: 0 auto; padding: 2rem 2rem; }
/* Summary cards */
.summary-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(160px,1fr)); gap:1rem; margin-bottom:2rem; }
.stat-card { background: var(--surface); border-radius: var(--radius); padding: 1.2rem 1rem; text-align:center; box-shadow: var(--shadow); }
.stat-card .val { font-size:2rem; font-weight:700; color: var(--accent2); }
.stat-card .lbl { font-size:.8rem; color: var(--muted); margin-top:.3rem; }
/* Charts */
.charts-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(400px,1fr)); gap:1.5rem; margin-bottom:2.5rem; }
.chart-card { background: var(--surface); border-radius: var(--radius); padding:1.2rem; box-shadow: var(--shadow); }
.chart-card h3 { font-size:.95rem; color: var(--muted); margin-bottom:.8rem; }
/* Candidates */
.section-title { font-size:1.2rem; font-weight:700; margin-bottom:1rem; color: var(--accent2); }
.cand-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(360px,1fr)); gap:1.2rem; }
.cand-card { background: var(--surface); border-radius: var(--radius); padding:1.2rem; box-shadow: var(--shadow); }
.cand-header { display:flex; justify-content:space-between; align-items:center; margin-bottom:.6rem; }
.cand-id { font-weight:700; font-size:.9rem; color: var(--text); word-break:break-all; }
.badges { display:flex; gap:.4rem; flex-wrap:wrap; margin:.4rem 0; }
.badge { padding:.2rem .55rem; border-radius:20px; font-size:.72rem; font-weight:600; }
.badge-rf  { background:#312e81; color:#a5b4fc; }
.badge-mfe { background:#134e4a; color:#6ee7b7; }
.badge-len { background:#1e3a5f; color:#93c5fd; }
.badge-pass   { background:#14532d; color:#86efac; }
.badge-fail   { background:#450a0a; color:#fca5a5; }
.badge-arm { background:#3b0764; color:#d8b4fe; }
.badge-mat { background:#1c1917; color:#d6d3d1; }
.show-structure-btn { background:linear-gradient(135deg,#3b82f6,#2563eb);
  color:#fff; border:none; border-radius:6px; padding:7px 14px;
  cursor:pointer; font-weight:600; margin-top:.7rem; width:100%; transition:opacity .2s; font-size:.85rem; }
.show-structure-btn:hover { opacity:.85; }
.fornac-container { width:100%; height:280px; background:#fff; border-radius:8px;
  overflow:hidden; position:relative; display:none; margin-top:.6rem; }
.loading-text { position:absolute; top:50%; left:50%; transform:translate(-50%,-50%); color:#333; }
"""

_HTML_TMPL = """\
<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8"/>
<meta name="viewport" content="width=device-width,initial-scale=1"/>
<title>miRPV-NG Sequence-only Report — {sample_id}</title>
<meta name="description" content="Sequence-only pre-miRNA scoring report for {sample_id}"/>
<script src="https://cdn.jsdelivr.net/npm/chart.js@4.4.0/dist/chart.umd.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/fornac@0.1.23/dist/fornac.js"></script>
<style>{css}</style>
</head>
<body>
<header>
  <h1>miRPV-NG · Sequence-only Report</h1>
  <p>Sample: <strong>{sample_id}</strong></p>
</header>
<div class="container">

<!-- Summary -->
<div class="summary-grid" id="summaryGrid"></div>

<!-- Charts -->
<div class="charts-grid">
  <div class="chart-card"><h3>RF Score Distribution</h3><canvas id="rfHist" height="220"></canvas></div>
  <div class="chart-card"><h3>Predicted Label</h3><canvas id="labelBar" height="220"></canvas></div>
  <div class="chart-card"><h3>Hairpin Length Distribution</h3><canvas id="lenHist" height="220"></canvas></div>
  <div class="chart-card"><h3>MFE Distribution</h3><canvas id="mfeHist" height="220"></canvas></div>
  <div class="chart-card"><h3>RF Score vs MFE</h3><canvas id="rfMfeScatter" height="220"></canvas></div>
  {mature_chart_placeholders}
</div>

<!-- Candidates -->
<div class="section-title">Top Candidates (by RF Score)</div>
<div class="cand-grid" id="candidateGrid"></div>

</div><!-- /container -->

<script>
const SAMPLE = "{sample_id}";
const scored = {scored_json};
const mature_map = {mature_map_json};

/* ─── summary ─── */
(function buildSummary() {{
  const total = scored.length;
  const passing = scored.filter(r => r.pred_label == 1).length;
  const rate = total > 0 ? (passing/total*100).toFixed(1) : '0.0';
  const topRf = total > 0 ? Math.max(...scored.map(r => parseFloat(r.rf_score)||0)).toFixed(4) : 'NA';
  const mfes = scored.map(r => parseFloat(r.mfe)).filter(n => !isNaN(n));
  const avgMfe = mfes.length ? (mfes.reduce((a,b)=>a+b,0)/mfes.length).toFixed(2) : 'NA';
  const cards = [
    [total,'Total Sequences'],
    [passing,'Pre-miRNA Positive'],
    [rate+'%','Pass Rate'],
    [topRf,'Top RF Score'],
    [avgMfe+' kcal/mol','Avg MFE'],
    [Object.keys(mature_map).length || '—','Mature Predicted'],
  ];
  const g = document.getElementById('summaryGrid');
  cards.forEach(([v,l]) => {{
    g.innerHTML += `<div class="stat-card"><div class="val">${{v}}</div><div class="lbl">${{l}}</div></div>`;
  }});
}})();

/* ─── chart helpers ─── */
const C = {{}};
const GRID = {{ color:'rgba(255,255,255,.06)' }};
const TICK = {{ color:'#94a3b8', font:{{size:10}} }};
function hist(arr, n=20) {{
  if(!arr.length) return {{labels:[],data:[]}};
  const mn=Math.min(...arr), mx=Math.max(...arr);
  const bw=(mx-mn)/n||1;
  const bins=Array.from({{length:n}},(_,i)=>mn+i*bw);
  const counts=new Array(n).fill(0);
  arr.forEach(v=>{{ let i=Math.min(Math.floor((v-mn)/bw),n-1); counts[i]++; }});
  return {{labels:bins.map(b=>b.toFixed(2)),data:counts}};
}}

/* RF histogram */
(function(){{
  const rf = scored.map(r=>parseFloat(r.rf_score)).filter(n=>!isNaN(n));
  const h = hist(rf,20);
  new Chart(document.getElementById('rfHist'),{{
    type:'bar',
    data:{{labels:h.labels,datasets:[{{label:'Count',data:h.data,backgroundColor:'#818cf8',borderRadius:3}}]}},
    options:{{plugins:{{legend:{{display:false}}}},scales:{{x:{{grid:GRID,ticks:TICK}},y:{{grid:GRID,ticks:TICK}}}}}}
  }});
}})();

/* Label bar */
(function(){{
  const pos = scored.filter(r=>r.pred_label==1).length;
  const neg = scored.filter(r=>r.pred_label==0).length;
  new Chart(document.getElementById('labelBar'),{{
    type:'bar',
    data:{{labels:['Pre-miRNA','Non-miRNA'],
      datasets:[{{data:[pos,neg],backgroundColor:['#10b981','#ef4444'],borderRadius:5}}]}},
    options:{{plugins:{{legend:{{display:false}}}},scales:{{x:{{grid:GRID,ticks:TICK}},y:{{grid:GRID,ticks:TICK}}}}}}
  }});
}})();

/* Length histogram */
(function(){{
  const lens = scored.map(r=>parseInt(r.length)).filter(n=>!isNaN(n));
  const h = hist(lens,20);
  new Chart(document.getElementById('lenHist'),{{
    type:'bar',
    data:{{labels:h.labels,datasets:[{{label:'Count',data:h.data,backgroundColor:'#22d3ee',borderRadius:3}}]}},
    options:{{plugins:{{legend:{{display:false}}}},scales:{{x:{{grid:GRID,ticks:TICK}},y:{{grid:GRID,ticks:TICK}}}}}}
  }});
}})();

/* MFE histogram */
(function(){{
  const mfes = scored.map(r=>parseFloat(r.mfe)).filter(n=>!isNaN(n));
  const h = hist(mfes,20);
  new Chart(document.getElementById('mfeHist'),{{
    type:'bar',
    data:{{labels:h.labels,datasets:[{{label:'Count',data:h.data,backgroundColor:'#34d399',borderRadius:3}}]}},
    options:{{plugins:{{legend:{{display:false}}}},scales:{{x:{{grid:GRID,ticks:TICK}},y:{{grid:GRID,ticks:TICK}}}}}}
  }});
}})();

/* RF vs MFE scatter */
(function(){{
  const pts = scored
    .map(r=>{{return{{x:parseFloat(r.mfe),y:parseFloat(r.rf_score),label:r.pred_label}};}} )
    .filter(p=>!isNaN(p.x)&&!isNaN(p.y));
  const pass = pts.filter(p=>p.label==1);
  const fail = pts.filter(p=>p.label!=1);
  new Chart(document.getElementById('rfMfeScatter'),{{
    type:'scatter',
    data:{{datasets:[
      {{label:'Pre-miRNA',data:pass.map(p=>{{return{{x:p.x,y:p.y}}}}) ,backgroundColor:'rgba(16,185,129,.7)',pointRadius:4}},
      {{label:'Non-miRNA',data:fail.map(p=>{{return{{x:p.x,y:p.y}}}}) ,backgroundColor:'rgba(239,68,68,.4)',pointRadius:3}},
    ]}},
    options:{{plugins:{{legend:{{labels:{{color:'#94a3b8'}}}}}},
      scales:{{
        x:{{title:{{display:true,text:'MFE (kcal/mol)',color:'#94a3b8'}},grid:GRID,ticks:TICK}},
        y:{{title:{{display:true,text:'RF Score',color:'#94a3b8'}},grid:GRID,ticks:TICK}},
      }}
    }}
  }});
}})();

{mature_chart_js}

/* ─── candidate cards ─── */
document.addEventListener('DOMContentLoaded', function() {{
  const grid = document.getElementById('candidateGrid');
  const top = scored
    .filter(r => r.pred_label==1 || true) // show all, sorted
    .sort((a,b)=>(parseFloat(b.rf_score)||0)-(parseFloat(a.rf_score)||0))
    .slice(0,{top_n});

  if(!top.length) {{
    grid.innerHTML='<p style="color:#94a3b8;padding:1rem;">No candidates found.</p>';
    return;
  }}

  top.forEach((r, idx) => {{
    const divId = `fornac-${{idx}}`;
    const btnId = `btn-${{idx}}`;
    const mat = mature_map[r.input_id] || null;
    const passLabel = r.pred_label==1
      ? '<span class="badge badge-pass">Pre-miRNA ✓</span>'
      : '<span class="badge badge-fail">Non-miRNA</span>';
    const matBadge = mat
      ? `<span class="badge badge-arm">${{mat.arm}}</span>
         <span class="badge badge-mat">mat score: ${{parseFloat(mat.score).toFixed(3)}}</span>`
      : '';
    const rfVal = parseFloat(r.rf_score);
    const mfeVal = parseFloat(r.mfe);

    const card = document.createElement('div');
    card.className = 'cand-card';
    card.innerHTML = `
      <div class="cand-header">
        <div class="cand-id">${{r.input_id}}</div>
        ${{passLabel}}
      </div>
      <div class="badges">
        <span class="badge badge-rf">RF: ${{isNaN(rfVal)?r.rf_score:rfVal.toFixed(4)}}</span>
        <span class="badge badge-mfe">MFE: ${{isNaN(mfeVal)?r.mfe:mfeVal.toFixed(2)}}</span>
        <span class="badge badge-len">len: ${{r.length}}</span>
        ${{matBadge}}
      </div>
      ${{mat ? `<div style="font-size:.78rem;color:#94a3b8;margin-top:.3rem;">
        ${{mat.mature_seq || ''}} (${{mat.arm}}, pos ${{mat.start}}–${{mat.end}})
      </div>` : ''}}
      <button id="${{btnId}}" class="show-structure-btn">&#9654; Show Structure</button>
      <div id="${{divId}}" class="fornac-container">
        <div class="loading-text">Rendering…</div>
      </div>
    `;
    grid.appendChild(card);

    document.getElementById(btnId).addEventListener('click', function() {{
      const container = document.getElementById(divId);
      const btn = this;
      if(container.dataset.rendered==='true') {{
        if(container.style.display==='none'||container.style.display==='') {{
          container.style.display='block';
          btn.textContent='\\u25BC Hide Structure';
        }} else {{
          container.style.display='none';
          btn.textContent='\\u25BA Show Structure';
        }}
        return;
      }}
      if(!r.dotbracket || r.dotbracket==='NA' || r.dotbracket==='') {{
        container.innerHTML='<div style="padding:16px;color:#ef4444;font-size:.85rem;">No structure available (dotbracket missing)</div>';
        container.style.display='block';
        container.dataset.rendered='true';
        btn.textContent='\\u25BC Hide Structure';
        return;
      }}
      container.style.display='block';
      btn.textContent='\\u25BC Hide Structure';
      container.dataset.rendered='true';
      setTimeout(()=>{{
        try {{
          if(typeof fornac==='undefined'||typeof fornac.FornaContainer==='undefined')
            throw new Error('Fornac library not loaded');
          container.innerHTML='';
          const fc=new fornac.FornaContainer('#'+divId,{{zoomable:true,editable:false,animation:true,labelInterval:0}});
          fc.addRNA(r.dotbracket,{{sequence:r.hairpin_seq||r.input_id}});
        }} catch(e) {{
          container.innerHTML=`<div style="padding:16px;color:#ef4444;font-size:.85rem;">Viz Error: ${{e.message}}</div>`;
        }}
      }},50);
    }});
  }});
}});
</script>
</body>
</html>
"""

_MATURE_CHART_PLACEHOLDERS = """\
  <div class="chart-card"><h3>Mature Arm Distribution</h3><canvas id="armBar" height="220"></canvas></div>
  <div class="chart-card"><h3>Mature Score Distribution</h3><canvas id="matScoreHist" height="220"></canvas></div>
"""

_MATURE_CHART_JS = """\
(function(){{
  const arms = {{\"5p\":0,\"3p\":0}};
  Object.values(mature_map).forEach(m=>{{ if(m.arm in arms) arms[m.arm]++; }});
  if(arms[\"5p\"]+arms[\"3p\"]>0) {{
    new Chart(document.getElementById('armBar'),{{
      type:'bar',
      data:{{labels:[\"5p\",\"3p\"],datasets:[{{data:[arms[\"5p\"],arms[\"3p\"]],backgroundColor:[\"#818cf8\",\"#34d399\"],borderRadius:5}}]}},
      options:{{plugins:{{legend:{{display:false}}}},scales:{{x:{{grid:GRID,ticks:TICK}},y:{{grid:GRID,ticks:TICK}}}}}}
    }});
  }}
  const ms = Object.values(mature_map).map(m=>parseFloat(m.score)).filter(n=>!isNaN(n));
  if(ms.length) {{
    const h = hist(ms,15);
    new Chart(document.getElementById('matScoreHist'),{{
      type:'bar',
      data:{{labels:h.labels,datasets:[{{label:'Count',data:h.data,backgroundColor:'#a78bfa',borderRadius:3}}]}},
      options:{{plugins:{{legend:{{display:false}}}},scales:{{x:{{grid:GRID,ticks:TICK}},y:{{grid:GRID,ticks:TICK}}}}}}
    }});
  }}
}})();
"""


# ---------------------------------------------------------------------------
# PDF generation (simple)
# ---------------------------------------------------------------------------

def _generate_pdf(outdir: Path, sample_id: str, rows: list[dict], mature_map: dict) -> Path:
    try:
        from reportlab.lib.pagesizes import A4
        from reportlab.lib.units import cm
        from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle
        from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
        from reportlab.lib import colors
    except ImportError:
        print("[make-report-seqonly] reportlab not available, skipping PDF", file=sys.stderr)
        return outdir / "report.pdf"  # non-existent, that's OK

    pdf_path = outdir / "report.pdf"
    doc = SimpleDocTemplate(str(pdf_path), pagesize=A4, leftMargin=2*cm, rightMargin=2*cm,
                            topMargin=2*cm, bottomMargin=2*cm)
    styles = getSampleStyleSheet()
    H1 = ParagraphStyle("H1", parent=styles["Heading1"], fontSize=18, spaceAfter=6)
    H2 = ParagraphStyle("H2", parent=styles["Heading2"], fontSize=13, spaceAfter=4)
    story = []
    story.append(Paragraph(f"miRPV-NG Sequence-only Report: {sample_id}", H1))
    story.append(Spacer(1, .4*cm))

    total = len(rows)
    passing = sum(1 for r in rows if str(r.get("pred_label","0")) == "1")
    story.append(Paragraph("Summary", H2))
    summary_data = [
        ["Total sequences", str(total)],
        ["Pre-miRNA positive (pred_label=1)", str(passing)],
        ["Pass rate", f"{passing/total*100:.1f}%" if total else "N/A"],
        ["Mature predictions", str(len(mature_map))],
    ]
    t = Table(summary_data, colWidths=[8*cm, 6*cm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0,0),(-1,0), colors.HexColor("#1e1b4b")),
        ("TEXTCOLOR", (0,0),(-1,-1), colors.black),
        ("GRID", (0,0),(-1,-1), 0.5, colors.grey),
        ("ROWBACKGROUNDS", (0,0),(-1,-1), [colors.white, colors.HexColor("#f1f5f9")]),
    ]))
    story.append(t)
    story.append(Spacer(1, .5*cm))

    # Top candidates table
    top = sorted(rows, key=lambda r: float(r.get("rf_score", 0) or 0), reverse=True)[:20]
    story.append(Paragraph("Top 20 Candidates by RF Score", H2))
    hdr = ["Input ID", "RF Score", "MFE", "Length", "Label", "Mature Arm", "Mature Score"]
    tdata = [hdr] + [
        [
            r.get("input_id","")[:40],
            r.get("rf_score",""),
            r.get("mfe",""),
            r.get("length",""),
            "miRNA" if str(r.get("pred_label","0"))=="1" else "non",
            mature_map.get(r.get("input_id",""), {}).get("arm",""),
            mature_map.get(r.get("input_id",""), {}).get("score",""),
        ] for r in top
    ]
    cw = [4.5*cm, 2.5*cm, 2.5*cm, 2*cm, 2*cm, 2.5*cm, 2.5*cm]
    ctable = Table(tdata, colWidths=cw)
    ctable.setStyle(TableStyle([
        ("BACKGROUND", (0,0),(-1,0), colors.HexColor("#312e81")),
        ("TEXTCOLOR", (0,0),(-1,0), colors.white),
        ("FONTSIZE", (0,0),(-1,-1), 7),
        ("GRID", (0,0),(-1,-1), 0.5, colors.grey),
        ("ROWBACKGROUNDS", (0,1),(-1,-1), [colors.white, colors.HexColor("#f1f5f9")]),
    ]))
    story.append(ctable)
    doc.build(story)
    return pdf_path


# ---------------------------------------------------------------------------
# Main entry
# ---------------------------------------------------------------------------

def generate_seqonly_report(
    scored_tsv: Path,
    outdir: Path,
    sample_id: str,
    mature_tsv: Optional[Path] = None,
    top_n: int = 20,
) -> int:
    print(f"[make-report-seqonly] Reading {scored_tsv}", file=sys.stderr)
    if not scored_tsv.exists():
        print(f"[make-report-seqonly] ERROR: scored-tsv not found: {scored_tsv}", file=sys.stderr)
        return 1

    rows = _read_tsv(scored_tsv)
    print(f"[make-report-seqonly] {len(rows)} rows loaded", file=sys.stderr)

    # Build mature map: input_id → row dict
    mature_map: dict[str, dict] = {}
    if mature_tsv and mature_tsv.exists():
        for m in _read_tsv(mature_tsv):
            key = m.get("id") or m.get("input_id") or ""
            if key:
                mature_map[key] = m
        print(f"[make-report-seqonly] {len(mature_map)} mature predictions loaded", file=sys.stderr)

    outdir.mkdir(parents=True, exist_ok=True)

    # Serialise for JS
    scored_json = json.dumps(rows, ensure_ascii=False)
    mature_map_json = json.dumps(mature_map, ensure_ascii=False)

    has_mature = bool(mature_map)
    html = _HTML_TMPL.format(
        sample_id=sample_id,
        css=_CSS,
        scored_json=scored_json,
        mature_map_json=mature_map_json,
        top_n=top_n,
        mature_chart_placeholders=_MATURE_CHART_PLACEHOLDERS if has_mature else "",
        mature_chart_js=_MATURE_CHART_JS if has_mature else "",
    )

    html_path = outdir / "report.html"
    html_path.write_text(html, encoding="utf-8")
    print(f"[make-report-seqonly] HTML report written to {html_path}", file=sys.stderr)

    pdf_path = _generate_pdf(outdir, sample_id, rows, mature_map)
    if pdf_path.exists():
        print(f"[make-report-seqonly] PDF report written to {pdf_path}", file=sys.stderr)

    return 0
