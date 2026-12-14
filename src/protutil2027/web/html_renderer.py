"""Self-contained interactive HTML/SVG gene isoform visualizer with protein-grouped tracks."""

from __future__ import annotations

import hashlib
import html
import json
from pathlib import Path
from typing import Mapping

from ..models.events import BoundaryMode
from ..models.gene import Gene
from .payload import DEFAULT_GENE_ALIASES, build_gene_visualizer_payload

_APP_CSS = """
    :root {
      --bg: #f8fafc;
      --card: #ffffff;
      --border: #cbd5e1;
      --text: #0f172a;
      --muted: #64748b;
      --accent: #2D2A6E;
      --nav-accent: #2563eb;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
      background: var(--bg);
      color: var(--text);
    }
    .topbar {
      position: sticky;
      top: 0;
      z-index: 40;
      background: #0f172a;
      color: #f8fafc;
      padding: 10px 20px;
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 16px;
      border-bottom: 1px solid #1e293b;
    }
    .topbar-brand {
      display: flex;
      align-items: center;
      gap: 10px;
      font-weight: 800;
      font-size: 1rem;
      white-space: nowrap;
    }
    .topbar-count {
      font-size: 0.75rem;
      font-weight: 600;
      background: #1e293b;
      color: #cbd5e1;
      padding: 2px 8px;
      border-radius: 999px;
    }
    .topbar-logout {
      border: 1px solid #334155;
      background: #1e293b;
      color: #e2e8f0;
      border-radius: 8px;
      padding: 6px 12px;
      font-size: 0.78rem;
      font-weight: 600;
      cursor: pointer;
      white-space: nowrap;
    }
    .topbar-logout:hover {
      background: #334155;
    }
    .auth-overlay {
      position: fixed;
      inset: 0;
      z-index: 200;
      background: linear-gradient(135deg, #0f172a 0%, #1e293b 100%);
      display: flex;
      align-items: center;
      justify-content: center;
      padding: 20px;
    }
    .auth-card {
      width: 100%;
      max-width: 380px;
      background: #ffffff;
      color: #0f172a;
      border-radius: 14px;
      padding: 28px;
      box-shadow: 0 24px 48px rgba(0, 0, 0, 0.35);
    }
    .auth-title {
      margin: 0 0 6px;
      font-size: 1.2rem;
      font-weight: 800;
    }
    .auth-sub {
      margin: 0 0 18px;
      font-size: 0.85rem;
      color: #475569;
    }
    .auth-field {
      display: flex;
      flex-direction: column;
      gap: 6px;
      margin-bottom: 14px;
      font-size: 0.82rem;
      font-weight: 600;
      color: #334155;
    }
    .auth-field input {
      padding: 9px 12px;
      border: 1px solid #cbd5e1;
      border-radius: 8px;
      font-size: 0.92rem;
      outline: none;
    }
    .auth-field input:focus {
      border-color: #2d2a6e;
      box-shadow: 0 0 0 3px rgba(45, 42, 110, 0.14);
    }
    .auth-btn {
      width: 100%;
      padding: 10px 14px;
      border: none;
      border-radius: 8px;
      background: #2d2a6e;
      color: #ffffff;
      font-size: 0.92rem;
      font-weight: 700;
      cursor: pointer;
    }
    .auth-btn:hover {
      background: #232059;
    }
    .auth-err {
      margin-top: 10px;
      min-height: 1.1em;
      font-size: 0.82rem;
      color: #dc2626;
      font-weight: 600;
    }
    .top-search-wrap {
      position: relative;
      flex: 1;
      max-width: 520px;
    }
    .top-search-input {
      width: 100%;
      padding: 8px 14px;
      border-radius: 8px;
      border: 1.5px solid #334155;
      background: #1e293b;
      color: #f8fafc;
      font-size: 0.92rem;
      outline: none;
    }
    .top-search-input::placeholder { color: #94a3b8; }
    .top-search-input:focus {
      border-color: #60a5fa;
      background: #0f172a;
    }
    .search-dropdown {
      position: absolute;
      top: calc(100% + 6px);
      left: 0;
      right: 0;
      background: #ffffff;
      color: var(--text);
      border: 1.5px solid var(--border);
      border-radius: 10px;
      box-shadow: 0 10px 28px rgba(15, 23, 42, 0.22);
      max-height: 380px;
      overflow-y: auto;
      display: none;
      z-index: 60;
    }
    .search-dropdown.open { display: block; }
    .ac-item {
      width: 100%;
      text-align: left;
      background: #ffffff;
      border: none;
      border-bottom: 1px solid #f1f5f9;
      padding: 9px 12px;
      cursor: pointer;
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 10px;
    }
    .ac-item:last-child { border-bottom: none; }
    .ac-item:hover, .ac-item.selected { background: #eff6ff; }
    .ac-main { font-weight: 700; font-size: 0.92rem; color: var(--text); }
    .ac-alias {
      font-size: 0.76rem;
      color: var(--muted);
      background: #f1f5f9;
      padding: 1px 6px;
      border-radius: 999px;
      margin-left: 6px;
      font-weight: 600;
    }
    .ac-meta { font-size: 0.76rem; color: var(--muted); white-space: nowrap; }
    .app-shell {
      display: flex;
      min-height: calc(100vh - 56px);
    }
    .sidebar {
      width: 270px;
      flex-shrink: 0;
      background: #ffffff;
      border-right: 1.5px solid var(--border);
      display: flex;
      flex-direction: column;
      transition: width 0.2s ease;
    }
    .sidebar.collapsed {
      width: 48px;
      overflow: hidden;
    }
    .sidebar-header {
      display: flex;
      align-items: center;
      justify-content: space-between;
      padding: 14px 12px;
      border-bottom: 1px solid #e2e8f0;
      gap: 8px;
    }
    .sidebar-title {
      font-weight: 800;
      font-size: 0.95rem;
      white-space: nowrap;
    }
    .sidebar.collapsed .sidebar-title,
    .sidebar.collapsed .sidebar-body {
      display: none;
    }
    .toggle-btn {
      background: #f1f5f9;
      border: 1px solid var(--border);
      border-radius: 6px;
      width: 28px;
      height: 28px;
      cursor: pointer;
      font-weight: 700;
      color: var(--text);
      flex-shrink: 0;
    }
    .sidebar-body {
      padding: 12px;
      display: flex;
      flex-direction: column;
      gap: 10px;
      overflow-y: auto;
      flex: 1;
    }
    .search-input {
      width: 100%;
      padding: 8px 10px;
      border: 1.5px solid var(--border);
      border-radius: 8px;
      font-size: 0.88rem;
      outline: none;
    }
    .search-input:focus { border-color: var(--nav-accent); }
    .gene-list {
      display: flex;
      flex-direction: column;
      gap: 6px;
    }
    .gene-item {
      text-align: left;
      background: #f8fafc;
      border: 1.5px solid #e2e8f0;
      border-radius: 8px;
      padding: 9px 10px;
      cursor: pointer;
      transition: background 0.12s, border-color 0.12s;
    }
    .gene-item:hover { background: #f1f5f9; border-color: #94a3b8; }
    .gene-item.active { background: #eff6ff; border-color: var(--nav-accent); }
    .gene-item-top {
      display: flex;
      justify-content: space-between;
      align-items: baseline;
      gap: 6px;
    }
    .gene-item-name { font-weight: 700; font-size: 0.95rem; color: var(--text); }
    .gene-item-id { font-size: 0.75rem; color: var(--muted); font-family: ui-monospace, monospace; }
    .gene-item-sub { font-size: 0.75rem; color: var(--muted); margin-top: 3px; }
    .main-area {
      flex: 1;
      padding: 22px 24px;
      min-width: 0;
    }
    .page { max-width: 1320px; margin: 0 auto; }
    .header {
      display: flex;
      flex-wrap: wrap;
      justify-content: space-between;
      align-items: flex-end;
      margin-bottom: 16px;
      gap: 12px;
    }
    .gene-title { margin: 0; font-size: 2rem; letter-spacing: -0.02em; }
    .alias-tag {
      font-size: 0.9rem;
      font-weight: 600;
      color: var(--muted);
      background: #e2e8f0;
      padding: 2px 9px;
      border-radius: 999px;
      vertical-align: middle;
      margin-left: 6px;
    }
    .gene-meta { color: var(--muted); font-size: 0.9rem; margin-top: 4px; }
    .pst-pills { display: flex; gap: 8px; flex-wrap: wrap; }
    .pill {
      background: #e2e8f0;
      padding: 5px 10px;
      border-radius: 999px;
      font-size: 0.82rem;
      font-weight: 600;
    }
    .section-tag {
      display: inline-block;
      padding: 4px 12px;
      border-radius: 999px;
      border: 1.5px solid var(--text);
      font-weight: 700;
      font-size: 0.9rem;
      margin-bottom: 8px;
      background: var(--card);
    }
    .grid-top {
      display: grid;
      grid-template-columns: minmax(0, 2.25fr) minmax(0, 1fr);
      gap: 16px;
      margin-bottom: 20px;
    }
    .grid-bottom {
      display: grid;
      grid-template-columns: minmax(0, 1.35fr) minmax(0, 1fr);
      gap: 16px;
    }
    .card {
      background: var(--card);
      border: 1.5px solid var(--border);
      border-radius: 12px;
      padding: 14px 16px;
      box-shadow: 0 1px 3px rgba(15, 23, 42, 0.05);
      min-width: 0;
    }
    .card-header-row {
      display: flex;
      justify-content: space-between;
      align-items: center;
      flex-wrap: wrap;
      gap: 8px;
      margin-bottom: 10px;
    }
    .card-title {
      font-size: 0.9rem;
      font-weight: 700;
      color: var(--muted);
      text-transform: uppercase;
      letter-spacing: 0.04em;
      margin: 0;
    }
    .dom-legend-row {
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
      align-items: center;
    }
    .dom-legend-chip {
      display: inline-flex;
      align-items: center;
      gap: 6px;
      font-size: 0.78rem;
      font-weight: 700;
      color: var(--accent);
      background: #eef2ff;
      border: 1px solid #c7d2fe;
      padding: 2px 9px;
      border-radius: 999px;
    }
    .dom-legend-swatch {
      width: 14px;
      height: 14px;
      border-radius: 3px;
      border: 1px solid var(--accent);
      flex-shrink: 0;
      display: block;
    }
    .tx-rows-scroll {
      max-height: 540px;
      overflow-y: auto;
      padding-right: 4px;
    }
    .isoform-row {
      display: grid;
      grid-template-columns: 245px minmax(0, 1fr);
      gap: 12px;
      align-items: center;
      border-bottom: 1px dashed #e2e8f0;
      padding: 6px 0;
    }
    .isoform-row:last-child { border-bottom: none; }
    .tx-svg-cell { min-width: 0; }
    .plot-scroll-y {
      max-height: 540px;
      overflow-y: auto;
    }
    .win-bar {
      display: flex;
      align-items: center;
      flex-wrap: wrap;
      gap: 10px;
      margin-top: 8px;
      padding: 8px 10px;
      background: #f8fafc;
      border: 1px solid #e2e8f0;
      border-radius: 8px;
      font-size: 0.78rem;
      color: var(--muted);
    }
    .win-track {
      position: relative;
      flex: 1;
      min-width: 180px;
      height: 24px;
      background: #e2e8f0;
      border-radius: 6px;
      border: 1px solid #cbd5e1;
      user-select: none;
      touch-action: none;
    }
    .win-sel {
      position: absolute;
      top: 1px;
      bottom: 1px;
      background: rgba(45, 42, 110, 0.22);
      border: 2px solid var(--accent);
      border-radius: 4px;
      cursor: grab;
    }
    .win-sel:active { cursor: grabbing; }
    .win-handle {
      position: absolute;
      top: -2px;
      bottom: -2px;
      width: 10px;
      background: var(--accent);
      border-radius: 3px;
      cursor: ew-resize;
    }
    .win-handle-l { left: -5px; }
    .win-handle-r { right: -5px; }
    .win-readout {
      font-family: ui-monospace, monospace;
      font-weight: 700;
      color: var(--text);
      font-size: 0.75rem;
      white-space: nowrap;
    }
    .zoom-btn {
      background: #ffffff;
      border: 1px solid var(--border);
      border-radius: 5px;
      padding: 2px 8px;
      font-size: 0.76rem;
      font-weight: 700;
      color: var(--text);
      cursor: pointer;
    }
    .zoom-btn:hover { background: #f1f5f9; }
    .selector-card {
      border: 1.5px solid #cbd5e1;
      border-left-width: 5px;
      border-radius: 8px;
      padding: 8px 9px;
      background: #f8fafc;
    }
    .selector-top {
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 6px;
      margin-bottom: 6px;
    }
    .prot-badge {
      font-size: 0.78rem;
      font-weight: 700;
      color: var(--text);
      display: inline-flex;
      align-items: center;
      gap: 5px;
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }
    .prot-dot {
      width: 9px;
      height: 9px;
      border-radius: 50%;
      display: inline-block;
      flex-shrink: 0;
    }
    .tx-btn-list {
      display: flex;
      flex-direction: column;
      gap: 4px;
    }
    .tx-btn {
      width: 100%;
      text-align: left;
      padding: 5px 7px;
      font-size: 0.76rem;
      border: 1px solid #cbd5e1;
      border-radius: 6px;
      background: #ffffff;
      color: var(--text);
      cursor: pointer;
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 6px;
      transition: background 0.12s, border-color 0.12s, transform 0.08s;
    }
    .tx-btn:hover {
      background: #f1f5f9;
      border-color: #94a3b8;
    }
    .tx-btn.active {
      font-weight: 700;
      border-width: 1.5px;
    }
    .tx-btn-id {
      font-family: ui-monospace, monospace;
      font-size: 0.76rem;
    }
    .tx-btn-exp {
      font-size: 0.7rem;
      color: var(--muted);
      white-space: nowrap;
    }
    .selector-stats {
      font-size: 0.71rem;
      color: var(--muted);
      margin-top: 6px;
    }
    .panel-svg {
      width: 100%;
      height: auto;
      display: block;
    }
    .tx-sub { font-size: 11px; fill: var(--text); font-weight: 700; font-family: ui-monospace, monospace; }
    .prot-sub { font-size: 10px; fill: var(--muted); }
    .axis-tick { font-size: 11px; fill: var(--muted); }
    .axis-note { font-size: 11px; fill: var(--muted); font-style: italic; }
    .axis-label { font-size: 12px; font-weight: 700; fill: var(--text); }
    .group-label { font-size: 13px; font-weight: 700; fill: var(--text); }
    .bar-val { font-size: 11px; font-weight: 700; fill: var(--text); }
    .dom-tag { font-size: 10.5px; font-weight: 700; }
    .hoverable { cursor: pointer; transition: opacity 0.12s; }
    .hoverable:hover { opacity: 0.84; }
    .domain-table-wrap {
      max-height: 440px;
      overflow-x: auto;
      overflow-y: auto;
      border: 1px solid #f1f5f9;
      border-radius: 8px;
    }
    .domain-table {
      width: max-content;
      min-width: 100%;
      border-collapse: collapse;
      font-size: 0.86rem;
    }
    .domain-table th, .domain-table td {
      border-bottom: 1px solid #e2e8f0;
      padding: 8px 8px;
      text-align: left;
      vertical-align: middle;
    }
    .domain-table th {
      font-size: 0.78rem;
      color: var(--muted);
      letter-spacing: 0.03em;
      position: sticky;
      top: 0;
      background: #fff;
      z-index: 2;
    }
    .domain-table th:first-child,
    .domain-table td:first-child {
      position: sticky;
      left: 0;
      background: #ffffff;
      z-index: 1;
      min-width: 210px;
      max-width: 260px;
      border-right: 1px solid #e2e8f0;
    }
    .domain-table th:first-child { z-index: 3; }
    .center-cell { text-align: center !important; }
    .dom-name-row { display: flex; align-items: center; gap: 6px; }
    .dom-src {
      font-size: 0.7rem;
      background: #eef2ff;
      color: var(--accent);
      padding: 1px 6px;
      border-radius: 4px;
      font-weight: 700;
    }
    .dom-meta { font-size: 0.74rem; color: var(--muted); margin-top: 2px; }
    .status-pill {
      display: inline-flex;
      align-items: center;
      gap: 4px;
      font-size: 0.75rem;
      font-weight: 600;
      padding: 2px 7px;
      border-radius: 999px;
      white-space: nowrap;
    }
    .status-full { background: #f0fdf4; color: #166534; }
    .status-int { background: #fffbeb; color: #92400e; }
    .status-abs { background: #f8fafc; color: #94a3b8; }
    .domain-legend {
      display: flex;
      gap: 16px;
      margin-top: 10px;
      font-size: 0.8rem;
      color: var(--muted);
    }
    .empty-domains {
      padding: 28px 12px;
      text-align: center;
      color: var(--muted);
      font-size: 0.92rem;
    }
    #tooltip {
      position: fixed;
      pointer-events: none;
      background: rgba(15, 23, 42, 0.94);
      color: #fff;
      padding: 6px 10px;
      border-radius: 6px;
      font-size: 0.8rem;
      display: none;
      z-index: 100;
      box-shadow: 0 4px 12px rgba(0, 0, 0, 0.2);
      max-width: 340px;
    }
    @media (max-width: 1080px) {
      .app-shell { flex-direction: column; }
      .sidebar { width: 100%; border-right: none; border-bottom: 1.5px solid var(--border); }
      .grid-top, .grid-bottom, .tx-panel-split { grid-template-columns: 1fr; }
    }
"""

_SHARED_SVG_DEFS = """
  <svg width="0" height="0" style="position:absolute;overflow:hidden" aria-hidden="true">
    <defs>
      <marker id="tssArr" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto">
        <path d="M 0 1.5 L 8 5 L 0 8.5 z" fill="#0f172a" />
      </marker>
      <pattern id="domPat_0" width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
        <rect width="8" height="8" fill="#e0e7ff" fill-opacity="0.72" />
        <line x1="0" y1="0" x2="0" y2="8" stroke="#2D2A6E" stroke-width="3.4" />
      </pattern>
      <pattern id="domPat_1" width="8" height="8" patternUnits="userSpaceOnUse">
        <rect width="8" height="8" fill="#e0e7ff" fill-opacity="0.78" />
        <circle cx="2.3" cy="2.3" r="1.5" fill="#2D2A6E" />
        <circle cx="6.3" cy="6.3" r="1.5" fill="#2D2A6E" />
      </pattern>
      <pattern id="domPat_2" width="8" height="8" patternUnits="userSpaceOnUse">
        <rect width="8" height="8" fill="#e0e7ff" fill-opacity="0.72" />
        <path d="M0 0 L8 8 M8 0 L0 8" stroke="#2D2A6E" stroke-width="1.7" />
      </pattern>
      <pattern id="domPat_3" width="8" height="8" patternUnits="userSpaceOnUse">
        <rect width="8" height="8" fill="#2D2A6E" fill-opacity="0.88" />
      </pattern>
      <pattern id="domPat_4" width="8" height="8" patternUnits="userSpaceOnUse">
        <rect width="8" height="8" fill="#e0e7ff" fill-opacity="0.75" />
        <line x1="0" y1="2.5" x2="8" y2="2.5" stroke="#2D2A6E" stroke-width="2.4" />
        <line x1="0" y1="6.5" x2="8" y2="6.5" stroke="#2D2A6E" stroke-width="2.4" />
      </pattern>
      <pattern id="domPat_5" width="8" height="8" patternUnits="userSpaceOnUse">
        <rect width="8" height="8" fill="#e0e7ff" fill-opacity="0.75" />
        <line x1="2.5" y1="0" x2="2.5" y2="8" stroke="#2D2A6E" stroke-width="2.4" />
        <line x1="6.5" y1="0" x2="6.5" y2="8" stroke="#2D2A6E" stroke-width="2.4" />
      </pattern>
      <pattern id="domPat_6" width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(-45)">
        <rect width="8" height="8" fill="#e0e7ff" fill-opacity="0.72" />
        <line x1="0" y1="0" x2="0" y2="8" stroke="#2D2A6E" stroke-width="3.4" />
      </pattern>
      <pattern id="domPat_7" width="8" height="8" patternUnits="userSpaceOnUse">
        <rect width="8" height="8" fill="#e0e7ff" fill-opacity="0.72" />
        <rect x="0" y="0" width="4" height="4" fill="#2D2A6E" />
        <rect x="4" y="4" width="4" height="4" fill="#2D2A6E" />
      </pattern>
    </defs>
  </svg>
"""

_RENDERER_JS = r"""
  const ACCENT = "#2D2A6E";

  function esc(str) {
    return String(str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function fmtCoord(c) {
    return Math.abs(c).toLocaleString("en-US");
  }

  function fmtNum(v) {
    if (v >= 1000) return Math.round(v).toLocaleString("en-US");
    if (v >= 10) return v.toFixed(1);
    return v.toFixed(2);
  }

  function mergeIntervals(intervals) {
    if (!intervals.length) return [];
    const sorted = intervals.map(iv => [iv[0], iv[1]]).sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    const out = [sorted[0]];
    for (let i = 1; i < sorted.length; i++) {
      const prev = out[out.length - 1];
      const cur = sorted[i];
      if (cur[0] <= prev[1] + 1) {
        prev[1] = Math.max(prev[1], cur[1]);
      } else {
        out.push(cur);
      }
    }
    return out;
  }

  function buildLinearGenomicBounds(transcripts) {
    const allCoords = [];
    transcripts.forEach(tx => allCoords.push(tx.chrom_start, tx.chrom_end));
    const minC = Math.min(...allCoords);
    const maxC = Math.max(...allCoords);
    const span = Math.max(1, maxC - minC);
    return { minC, maxC, span };
  }

  function makeGenomicWindowMapper(bounds, padL, plotW, winState) {
    const u0 = winState ? winState.u0 : 0;
    const u1 = winState ? winState.u1 : 1;
    const wStart = bounds.minC + u0 * bounds.span;
    const wEnd = bounds.minC + u1 * bounds.span;
    const wSpan = Math.max(1, wEnd - wStart);
    return {
      minC: Math.round(wStart),
      maxC: Math.round(wEnd),
      span: Math.round(wSpan),
      mapX(coord) {
        return padL + ((coord - wStart) / wSpan) * plotW;
      },
    };
  }

  function buildCdsMapper(transcripts, padL, plotW) {
    const blocks = [];
    transcripts.forEach(tx => tx.cds_blocks.forEach(b => blocks.push(b)));
    const merged = mergeIntervals(blocks);
    if (!merged.length) return { totalBp: 0, totalAa: 0, mapX: () => padL };
    const gapPx = 5;
    const totalBp = merged.reduce((acc, [s, e]) => acc + (e - s + 1), 0);
    const totalAa = Math.max(1, Math.round(totalBp / 3));
    const usableW = Math.max(40, plotW - gapPx * (merged.length - 1));
    const segs = [];
    let cx = padL;
    merged.forEach(([s, e]) => {
      const sw = ((e - s + 1) / totalBp) * usableW;
      segs.push([s, e, cx, cx + sw]);
      cx += sw + gapPx;
    });
    return {
      totalBp,
      totalAa,
      mapX(coord) {
        for (const [s, e, x0, x1] of segs) {
          if (coord >= s && coord <= e) {
            return e === s ? x0 : x0 + ((coord - s) / (e - s)) * (x1 - x0);
          }
        }
        return coord < segs[0][0] ? segs[0][2] : segs[segs.length - 1][3];
      },
    };
  }

  function assignLane(lanes, x0, x1, label) {
    const mid = (x0 + x1) / 2;
    const half = (label.length * 6.5 + 14) / 2;
    const l = Math.min(x0 - 4, mid - half);
    const r = Math.max(x1 + 4, mid + half);
    for (let idx = 0; idx < lanes.length; idx++) {
      if (lanes[idx].every(([a, b]) => r < a || l > b)) {
        lanes[idx].push([l, r]);
        return idx;
      }
    }
    lanes.push([[l, r]]);
    return lanes.length - 1;
  }

  function getAllTranscripts(gene) {
    return gene.proteins.flatMap(p => p.transcripts);
  }

  function getSelectedTranscripts(gene, selections) {
    return gene.proteins.map(p => {
      const selId = selections[p.protein_id] || p.major_transcript_id;
      return p.transcripts.find(t => t.transcript_id === selId) || p.transcripts[0];
    });
  }

  function lerpHex(baseRgb, targetRgb, t) {
    const k = Math.max(0, Math.min(1, t));
    const r = Math.round(baseRgb[0] + (targetRgb[0] - baseRgb[0]) * k);
    const g = Math.round(baseRgb[1] + (targetRgb[1] - baseRgb[1]) * k);
    const b = Math.round(baseRgb[2] + (targetRgb[2] - baseRgb[2]) * k);
    return `rgb(${r}, ${g}, ${b})`;
  }

  function pstPillStyle(score, targetRgb) {
    const baseRgb = [226, 232, 240]; // #e2e8f0
    const bg = lerpHex(baseRgb, targetRgb, score);
    const fg = score >= 0.55 ? "#ffffff" : "#0f172a";
    return `style="background:${bg};color:${fg};"`;
  }

  function buildDomainCategoryMap(gene) {
    const cats = [];
    const seen = new Set();
    const addCat = cat => {
      if (cat && !seen.has(cat)) {
        seen.add(cat);
        cats.push(cat);
      }
    };
    (gene.domain_catalog || []).forEach(d => addCat(d.category || d.name));
    gene.proteins.forEach(p => p.transcripts.forEach(t => (t.domain_spans || []).forEach(d => addCat(d.category || d.name))));

    const catToPat = {};
    cats.forEach((cat, idx) => {
      catToPat[cat] = `domPat_${idx % 8}`;
    });
    return { cats, catToPat };
  }

  function renderDomainLegendHTML(domainMap) {
    if (!domainMap.cats.length) {
      return `<span class="axis-note">No domains annotated</span>`;
    }
    const chips = domainMap.cats.map(cat => {
      const patId = domainMap.catToPat[cat];
      return `
        <span class="dom-legend-chip">
          <svg class="dom-legend-swatch" viewBox="0 0 14 14"><rect width="14" height="14" fill="url(#${patId})" /></svg>
          ${esc(cat)}
        </span>
      `;
    }).join("");
    return `<div class="dom-legend-row">${chips}</div>`;
  }

  function wrapCdsWindowMapper(baseMapper, padL, plotW, winState) {
    const u0 = winState ? winState.u0 : 0;
    const u1 = winState ? winState.u1 : 1;
    const winW = Math.max(0.01, u1 - u0);
    return {
      mapX(coord) {
        const u = (baseMapper.mapX(coord) - padL) / plotW;
        return padL + ((u - u0) / winW) * plotW;
      },
    };
  }

  function renderSingleTranscriptTrackSVG(tx, prot, bounds, domainMap, winState) {
    const w = 740, h = 86;
    const padL = 20, padR = 20;
    const plotW = w - padL - padR;
    const mapper = makeGenomicWindowMapper(bounds, padL, plotW, winState);
    const baseY = 66;
    const cdsH = 42;
    const utrH = 21;
    const color = prot.color;
    const elems = [
      `<line x1="${padL - 6}" y1="${baseY}" x2="${w - padR + 6}" y2="${baseY}" stroke="#cbd5e1" stroke-width="1.6" />`,
    ];

    tx.introns.forEach(([i0, i1], ii) => {
      const x0 = mapper.mapX(i0);
      const x1 = mapper.mapX(i1);
      const mx = (x0 + x1) / 2;
      elems.push(
        `<polyline points="${x0.toFixed(1)},${baseY - 14} ${mx.toFixed(1)},${baseY - 52} ${x1.toFixed(1)},${baseY - 14}" ` +
        `fill="none" stroke="${color}" stroke-width="2.0" stroke-linejoin="round" class="hoverable" ` +
        `data-tip="${esc(tx.transcript_id)} Intron ${ii + 1}: ${fmtCoord(i0)}–${fmtCoord(i1)} (${(i1 - i0 - 1).toLocaleString("en-US")} bp)" />`
      );
    });

    tx.segments.forEach(seg => {
      const x0 = mapper.mapX(seg.start);
      const x1 = Math.max(x0 + 2.5, mapper.mapX(seg.end));
      const isCds = seg.kind === "cds";
      const bh = isCds ? cdsH : utrH;
      const yTop = baseY - bh;
      const fill = isCds ? color : "#ffffff";
      elems.push(
        `<rect x="${x0.toFixed(1)}" y="${yTop.toFixed(1)}" width="${(x1 - x0).toFixed(1)}" height="${bh}" ` +
        `fill="${fill}" fill-opacity="0.95" stroke="${color}" stroke-width="1.8" rx="1.5" class="hoverable" ` +
        `data-tip="${esc(tx.transcript_id)} (${isCds ? "CDS" : "UTR"}): ${fmtCoord(seg.start)}–${fmtCoord(seg.end)} (${(seg.end - seg.start + 1).toLocaleString("en-US")} bp)" />`
      );
    });

    tx.domain_spans.forEach(dom => {
      const cat = dom.category || dom.name;
      const patId = domainMap.catToPat[cat] || "domPat_0";
      dom.intervals.forEach(([ds, de]) => {
        const dx0 = mapper.mapX(ds);
        const dx1 = Math.max(dx0 + 3, mapper.mapX(de));
        elems.push(
          `<rect x="${dx0.toFixed(1)}" y="${(baseY - cdsH).toFixed(1)}" width="${(dx1 - dx0).toFixed(1)}" height="${cdsH}" ` +
          `fill="url(#${patId})" stroke="${ACCENT}" stroke-width="1.2" rx="1" class="hoverable" ` +
          `data-tip="Domain [${esc(cat)}]: ${esc(dom.name)} (${esc(dom.domain_id)}, ${esc(dom.source)}) · aa ${dom.aa_start}–${dom.aa_end}" />`
        );
      });
    });

    const tssX = mapper.mapX(tx.chrom_start);
    elems.push(
      `<g class="hoverable" data-tip="${esc(tx.transcript_id)} TSS: ${fmtCoord(tx.chrom_start)} | CAGE: ${esc(tx.cage_id)}">` +
      `<line x1="${tssX.toFixed(1)}" y1="${baseY}" x2="${tssX.toFixed(1)}" y2="${baseY - 56}" stroke="#0f172a" stroke-width="2.2" />` +
      `<line x1="${tssX.toFixed(1)}" y1="${baseY - 56}" x2="${(tssX + 20).toFixed(1)}" y2="${baseY - 56}" stroke="#0f172a" stroke-width="2.2" marker-end="url(#tssArr)" />` +
      `</g>`
    );

    const ttsX = mapper.mapX(tx.chrom_end);
    elems.push(
      `<g class="hoverable" data-tip="${esc(tx.transcript_id)} TTS: ${fmtCoord(tx.chrom_end)} | 3P-seq: ${esc(tx.term_id)}">` +
      `<line x1="${ttsX.toFixed(1)}" y1="${baseY}" x2="${ttsX.toFixed(1)}" y2="${baseY - 48}" stroke="#0f172a" stroke-width="2.2" />` +
      `<line x1="${(ttsX - 7).toFixed(1)}" y1="${baseY - 48}" x2="${(ttsX + 7).toFixed(1)}" y2="${baseY - 48}" stroke="#0f172a" stroke-width="2.4" stroke-linecap="round" />` +
      `</g>`
    );

    const clipId = `txClip_${prot.order}`;
    return `
      <svg viewBox="0 0 ${w} ${h}" class="panel-svg" role="img" aria-label="Transcript track ${esc(tx.transcript_id)}">
        <defs><clipPath id="${clipId}"><rect x="${padL - 8}" y="0" width="${plotW + 16}" height="${h}" /></clipPath></defs>
        <g clip-path="url(#${clipId})">${elems.join("")}</g>
      </svg>
    `;
  }

  function renderTranscriptAxisSVG(gene, bounds, winState) {
    const w = 740, h = 24;
    const padL = 20, padR = 20;
    const plotW = w - padL - padR;
    const mapper = makeGenomicWindowMapper(bounds, padL, plotW, winState);
    const strandTxt = gene.strand === "-" ? "5' → 3' (- strand)" : "5' → 3'";
    return `
      <svg viewBox="0 0 ${w} ${h}" class="panel-svg" role="img" aria-label="Genomic coordinate axis">
        <line x1="${padL}" y1="4" x2="${w - padR}" y2="4" stroke="#94a3b8" stroke-width="1" />
        <text x="${padL}" y="18" class="axis-tick">${fmtCoord(mapper.minC)}</text>
        <text x="${w - padR}" y="18" text-anchor="end" class="axis-tick">${fmtCoord(mapper.maxC)}</text>
        <text x="${(padL + plotW / 2).toFixed(1)}" y="18" text-anchor="middle" class="axis-note">Window: ${mapper.span.toLocaleString("en-US")} bp (${strandTxt})</text>
      </svg>
    `;
  }

  function renderStackedAbundanceSVG(gene) {
    const w = 360;
    const padL = 68, padR = 20, padT = 28, padB = 46;
    const legendRows = Math.ceil(gene.proteins.length / 2);
    const legendH = legendRows * 18 + 10;
    const plotH = 210;
    const h = padT + plotH + padB + legendH;
    const plotW = w - padL - padR;

    const sgTotal = gene.proteins.reduce((acc, p) => acc + p.sg_sum, 0);
    const scTotal = gene.proteins.reduce((acc, p) => acc + p.sc_sum, 0);
    const maxTotal = Math.max(sgTotal, scTotal, 1);
    const yMax = maxTotal * 1.14;

    const mapY = v => padT + plotH - (v / yMax) * plotH;
    const elems = [
      `<line x1="${padL}" y1="${padT}" x2="${padL}" y2="${padT + plotH}" stroke="#334155" stroke-width="1.6" />`,
      `<line x1="${padL}" y1="${padT + plotH}" x2="${w - padR}" y2="${padT + plotH}" stroke="#334155" stroke-width="1.6" />`,
      `<text x="16" y="${(padT + plotH / 2).toFixed(1)}" transform="rotate(-90 16 ${(padT + plotH / 2).toFixed(1)})" text-anchor="middle" class="axis-label">Predicted Protein Isoform Abundance</text>`,
      `<text x="${padL - 6}" y="${padT + plotH + 3}" text-anchor="end" class="axis-tick">0</text>`,
    ];

    [0.5, 1.0].forEach(frac => {
      const gv = maxTotal * frac;
      const gy = mapY(gv);
      elems.push(
        `<line x1="${padL}" y1="${gy.toFixed(1)}" x2="${w - padR}" y2="${gy.toFixed(1)}" stroke="#e2e8f0" stroke-dasharray="3,3" />` +
        `<text x="${padL - 6}" y="${(gy + 3).toFixed(1)}" text-anchor="end" class="axis-tick">${fmtNum(gv)}</text>`
      );
    });

    const bars = [
      { label: "SG (0h)", cx: padL + plotW * 0.30, key: "sg_sum", total: sgTotal },
      { label: "SC (72h)", cx: padL + plotW * 0.70, key: "sc_sum", total: scTotal },
    ];
    const barW = 58;

    bars.forEach(bar => {
      let cum = 0;
      const x = bar.cx - barW / 2;
      gene.proteins.forEach(p => {
        const val = p[bar.key];
        if (val <= 0) return;
        const yBot = mapY(cum);
        cum += val;
        const yTop = mapY(cum);
        const segH = Math.max(1.5, yBot - yTop);
        const pct = bar.total > 0 ? ((val / bar.total) * 100).toFixed(1) : "0.0";
        elems.push(
          `<rect x="${x.toFixed(1)}" y="${yTop.toFixed(1)}" width="${barW}" height="${segH.toFixed(1)}" ` +
          `fill="${p.color}" stroke="#ffffff" stroke-width="1.2" class="hoverable" ` +
          `data-tip="P${p.order} (${esc(p.protein_id)}) at ${bar.label}: ${val.toLocaleString("en-US", { maximumFractionDigits: 1 })} (${pct}%)" />`
        );
      });
      const topY = mapY(bar.total);
      elems.push(
        `<text x="${bar.cx.toFixed(1)}" y="${(topY - 6).toFixed(1)}" text-anchor="middle" class="bar-val">${fmtNum(bar.total)}</text>` +
        `<text x="${bar.cx.toFixed(1)}" y="${padT + plotH + 18}" text-anchor="middle" class="group-label">${bar.label}</text>`
      );
    });

    // Legend below x-axis
    const legTop = padT + plotH + 38;
    gene.proteins.forEach((p, idx) => {
      const colIdx = idx % 2;
      const rowIdx = Math.floor(idx / 2);
      const lx = 16 + colIdx * 172;
      const ly = legTop + rowIdx * 18;
      elems.push(
        `<rect x="${lx}" y="${ly}" width="11" height="11" rx="2" fill="${p.color}" />` +
        `<text x="${lx + 16}" y="${ly + 9.5}" class="axis-tick">P${p.order}: ${esc(p.protein_id)}</text>`
      );
    });

    return `<svg viewBox="0 0 ${w} ${h}" class="panel-svg" role="img" aria-label="Predicted Protein Isoform Abundance">${elems.join("")}</svg>`;
  }

  function renderProteinCdsSVG(gene, selectedTxs, baseMapper, domainMap, winState) {
    const w = 660;
    const padL = 76, padR = 24;
    const plotW = w - padL - padR;
    const mapper = wrapCdsWindowMapper(baseMapper, padL, plotW, winState);

    const barH = 34;
    const rowGap = 24;
    const topPad = 18;
    const bodyH = selectedTxs.length * barH + Math.max(0, selectedTxs.length - 1) * rowGap;
    const h = topPad + bodyH + 34;

    const elems = [];

    selectedTxs.forEach((tx, idx) => {
      const prot = gene.proteins[idx];
      const y = topPad + idx * (barH + rowGap);
      elems.push(
        `<text x="10" y="${y + 15}" class="tx-sub">P${prot.order}</text>` +
        `<text x="10" y="${y + 29}" class="prot-sub">${tx.cds_aa} aa</text>`
      );

      tx.cds_blocks.forEach(([s, e], bi) => {
        const x0 = mapper.mapX(s);
        const x1 = Math.max(x0 + 3, mapper.mapX(e));
        elems.push(
          `<rect x="${x0.toFixed(1)}" y="${y}" width="${(x1 - x0).toFixed(1)}" height="${barH}" ` +
          `fill="${prot.color}" fill-opacity="0.92" stroke="#1e293b" stroke-width="1.2" rx="2" class="hoverable" ` +
          `data-tip="P${prot.order} (${esc(tx.transcript_id)}) CDS block ${bi + 1}: ${fmtCoord(s)}–${fmtCoord(e)} (${(e - s + 1).toLocaleString("en-US")} bp)" />`
        );
      });

      // Full-height category-patterned domains spanning top-to-bottom of CDS blocks
      gene.domain_catalog.forEach(dom => {
        const st = dom.statuses[idx];
        if (!st || st.status === "absent" || !st.cds_intervals.length) return;
        const isInt = st.status === "interrupted";
        const cat = dom.category || dom.name;
        const patId = domainMap.catToPat[cat] || "domPat_0";
        st.cds_intervals.forEach(([ds, de]) => {
          const dx0 = mapper.mapX(ds);
          const dx1 = Math.max(dx0 + 3, mapper.mapX(de));
          const dash = isInt ? ' stroke-dasharray="3,2"' : "";
          elems.push(
            `<rect x="${dx0.toFixed(1)}" y="${y}" width="${(dx1 - dx0).toFixed(1)}" height="${barH}" ` +
            `fill="url(#${patId})" fill-opacity="${isInt ? "0.6" : "1"}" stroke="${ACCENT}" stroke-width="1.2"${dash} rx="1" class="hoverable" ` +
            `data-tip="[${esc(cat)}] ${esc(dom.name)} in P${prot.order}: ${st.status.toUpperCase()} (${Math.round(st.fraction * 100)}%)" />`
          );
        });
      });
    });

    elems.push(
      `<text x="${(padL + plotW / 2).toFixed(1)}" y="${h - 8}" text-anchor="middle" class="axis-note">` +
      `CDS-only exon blocks aligned across protein isoforms (patterns = domain categories)</text>`
    );

    const clipped = [];
    const fixedLabels = [];
    elems.forEach(item => {
      if (item.startsWith("<text x=\"10\"") || item.includes("class=\"axis-note\"")) {
        fixedLabels.push(item);
      } else {
        clipped.push(item);
      }
    });

    return `
      <svg viewBox="0 0 ${w} ${h}" class="panel-svg" role="img" aria-label="Protein CDS and domains">
        <defs>
          <clipPath id="protPlotClip"><rect x="${padL - 4}" y="0" width="${plotW + 8}" height="${h - 20}" /></clipPath>
        </defs>
        ${fixedLabels.join("")}
        <g clip-path="url(#protPlotClip)">${clipped.join("")}</g>
      </svg>
    `;
  }

  function statusBadgeHTML(st) {
    if (st.status === "full") {
      return `<span class="status-pill status-full"><svg width="14" height="14" viewBox="0 0 16 16"><circle cx="8" cy="8" r="6" fill="${ACCENT}" /></svg>Full</span>`;
    }
    if (st.status === "interrupted") {
      const pct = Math.round(st.fraction * 100);
      return `<span class="status-pill status-int"><svg width="14" height="14" viewBox="0 0 16 16"><circle cx="8" cy="8" r="6" fill="none" stroke="${ACCENT}" stroke-width="2" /><path d="M 8 2 A 6 6 0 0 0 8 14 Z" fill="${ACCENT}" /></svg>Int (${pct}%)</span>`;
    }
    return `<span class="status-pill status-abs"><svg width="14" height="14" viewBox="0 0 16 16"><circle cx="8" cy="8" r="6" fill="none" stroke="#cbd5e1" stroke-width="1.8" stroke-dasharray="2,2" /></svg>Absent</span>`;
  }

  function renderDomainTableHTML(gene, domainMap) {
    if (!gene.domain_catalog.length) {
      return `<div class="empty-domains">No protein domains annotated for this gene yet.</div>`;
    }
    const headers = gene.proteins.map(p =>
      `<th class="center-cell" title="${esc(p.protein_id)}"><span class="prot-dot" style="background:${p.color};margin-right:4px"></span>P${p.order}</th>`
    ).join("");

    const rows = gene.domain_catalog.map(dom => {
      const cat = dom.category || dom.name;
      const patId = domainMap.catToPat[cat] || "domPat_0";
      const cells = dom.statuses.map(st => `<td class="center-cell">${statusBadgeHTML(st)}</td>`).join("");
      return `
        <tr>
          <td>
            <div class="dom-name-row">
              <svg class="dom-legend-swatch" viewBox="0 0 14 14"><rect width="14" height="14" fill="url(#${patId})" /></svg>
              <strong>${esc(dom.name)}</strong>
              <span class="dom-src">${esc(cat)} · ${esc(dom.source)}</span>
            </div>
            <div class="dom-meta">${esc(dom.description)} · aa ${dom.aa_start}–${dom.aa_end}</div>
          </td>
          ${cells}
        </tr>
      `;
    }).join("");

    return `
      <div class="domain-table-wrap">
        <table class="domain-table">
          <thead><tr><th>Domain</th>${headers}</tr></thead>
          <tbody>${rows}</tbody>
        </table>
      </div>
      <div class="domain-legend">
        <span>● Full</span>
        <span>◐ Interrupted</span>
        <span>○ Absent</span>
      </div>
    `;
  }

  function bindTooltips(root) {
    const tip = document.getElementById("tooltip");
    root.querySelectorAll(".hoverable").forEach(el => {
      el.addEventListener("mousemove", e => {
        const msg = el.getAttribute("data-tip");
        if (!msg) return;
        tip.textContent = msg;
        tip.style.display = "block";
        tip.style.left = (e.clientX + 12) + "px";
        tip.style.top = (e.clientY + 12) + "px";
      });
      el.addEventListener("mouseleave", () => { tip.style.display = "none"; });
    });
  }

  function formatWindowReadout(panelKey, winState, bounds, cdsMapper) {
    const u0 = Math.max(0, Math.min(1, winState.u0));
    const u1 = Math.max(u0 + 0.001, Math.min(1, winState.u1));
    if (panelKey === "gene") {
      const span = Math.max(1, bounds.maxC - bounds.minC);
      const s = Math.abs(Math.round(bounds.minC + u0 * span));
      const e = Math.abs(Math.round(bounds.minC + u1 * span));
      return `${s.toLocaleString()} – ${e.toLocaleString()} bp`;
    }
    const sAa = Math.round(u0 * cdsMapper.totalAa);
    const eAa = Math.round(u1 * cdsMapper.totalAa);
    return `${sAa.toLocaleString()} – ${eAa.toLocaleString()} aa`;
  }

  function renderWindowBarHTML(panelKey, winState, readoutText) {
    const u0 = Math.max(0, Math.min(0.99, winState.u0));
    const u1 = Math.max(u0 + 0.01, Math.min(1, winState.u1));
    const leftPct = (u0 * 100).toFixed(2);
    const widthPct = ((u1 - u0) * 100).toFixed(2);
    return `
      <div class="win-bar" data-panel="${panelKey}">
        <span>Window:</span>
        <div class="win-track" data-panel="${panelKey}">
          <div class="win-sel" data-panel="${panelKey}" style="left:${leftPct}%;width:${widthPct}%;">
            <div class="win-handle win-handle-l" data-panel="${panelKey}" data-edge="left" title="Drag left bound"></div>
            <div class="win-handle win-handle-r" data-panel="${panelKey}" data-edge="right" title="Drag right bound"></div>
          </div>
        </div>
        <span class="win-readout" id="winVal_${panelKey}">${readoutText}</span>
        <button type="button" class="zoom-btn win-reset" data-panel="${panelKey}">Reset</button>
      </div>
    `;
  }

  const state = {
    activeGene: null,
    selectionsByGene: {},
    winByPanel: {
      gene: { u0: 0, u1: 1 },
      protein: { u0: 0, u1: 1 },
    },
  };

  function renderActiveGene() {
    const gene = GENE_MAP[state.activeGene];
    if (!gene) return;
    if (!state.selectionsByGene[gene.gene_name]) {
      const initSel = {};
      gene.proteins.forEach(p => { initSel[p.protein_id] = p.major_transcript_id; });
      state.selectionsByGene[gene.gene_name] = initSel;
    }
    state.winByPanel.gene = { u0: 0, u1: 1 };
    state.winByPanel.protein = { u0: 0, u1: 1 };

    const sels = state.selectionsByGene[gene.gene_name];
    const allTxs = getAllTranscripts(gene);
    const genomicBounds = buildLinearGenomicBounds(allTxs);
    const cdsMapper = buildCdsMapper(allTxs, 76, 660 - 76 - 24);
    const domainMap = buildDomainCategoryMap(gene);
    const domainLegendHtml = renderDomainLegendHTML(domainMap);
    const selectedTxs = getSelectedTranscripts(gene, sels);

    const aliasBadge = gene.aliases.length
      ? `<span class="alias-tag">aka ${gene.aliases.map(esc).join(", ")}</span>`
      : "";

    const isoformRowsHTML = gene.proteins.map(p => {
      const activeTid = sels[p.protein_id];
      const activeTx = p.transcripts.find(t => t.transcript_id === activeTid) || p.transcripts[0];
      const buttons = p.transcripts.map(t => {
        const isAct = t.transcript_id === activeTid;
        const actCls = isAct ? " active" : "";
        const styleAttr = isAct
          ? ` style="border-color:${p.color};background:${p.color}22;"`
          : "";
        return `
          <button type="button" class="tx-btn${actCls}"${styleAttr}
                  data-protein="${esc(p.protein_id)}"
                  data-tx="${esc(t.transcript_id)}">
            <span class="tx-btn-id">${esc(t.transcript_id)}</span>
            <span class="tx-btn-exp">SG ${fmtNum(t.control_exp)} · SC ${fmtNum(t.test_exp)}</span>
          </button>
        `;
      }).join("");
      const trackSvg = renderSingleTranscriptTrackSVG(activeTx, p, genomicBounds, domainMap, state.winByPanel.gene);
      return `
        <div class="isoform-row" data-protein="${esc(p.protein_id)}">
          <div class="selector-card" style="border-color:${p.color}66;border-left-color:${p.color};background:${p.color}0D">
            <div class="selector-top">
              <span class="prot-badge" title="${esc(p.protein_id)}">
                <span class="prot-dot" style="background:${p.color}"></span>
                P${p.order}: ${esc(p.protein_id)}
              </span>
            </div>
            <div class="tx-btn-list">${buttons}</div>
            <div class="selector-stats">
              ${p.transcripts.length} tx · Sum SG: ${fmtNum(p.sg_sum)} · SC: ${fmtNum(p.sc_sum)}
            </div>
          </div>
          <div class="tx-svg-cell" data-protein="${esc(p.protein_id)}">${trackSvg}</div>
        </div>
      `;
    }).join("");

    const mount = document.getElementById("geneMount");
    mount.innerHTML = `
      <header class="header">
        <div>
          <h1 class="gene-title">${esc(gene.gene_name)}${aliasBadge}</h1>
          <div class="gene-meta">
            Gene ID: <strong>${esc(gene.gene_id)}</strong> · Chr ${esc(gene.chrom)} (${esc(gene.strand)}) ·
            ${gene.protein_count} protein isoform(s) · ${gene.transcript_count} transcript(s)
          </div>
        </div>
        <div class="pst-pills">
          <span class="pill" ${pstPillStyle(gene.pst_scores.promoter, [220, 38, 38])}>Promoter: ${gene.pst_scores.promoter.toFixed(2)}</span>
          <span class="pill" ${pstPillStyle(gene.pst_scores.splicing, [37, 99, 235])}>Splicing: ${gene.pst_scores.splicing.toFixed(2)}</span>
          <span class="pill" ${pstPillStyle(gene.pst_scores.termination, [22, 163, 74])}>Termination: ${gene.pst_scores.termination.toFixed(2)}</span>
        </div>
      </header>

      <div class="section-tag">Transcript</div>
      <section class="grid-top">
        <div class="card">
          <div class="card-header-row">
            <h2 class="card-title">Major Transcripts per Protein Isoform</h2>
            ${domainLegendHtml}
          </div>
          <div id="genePlotHost" class="tx-rows-scroll">${isoformRowsHTML}</div>
          <div id="txAxisHost">${renderTranscriptAxisSVG(gene, genomicBounds, state.winByPanel.gene)}</div>
          ${renderWindowBarHTML("gene", state.winByPanel.gene, formatWindowReadout("gene", state.winByPanel.gene, genomicBounds, cdsMapper))}
        </div>
        <div class="card">
          <div class="card-header-row">
            <h2 class="card-title">Predicted Protein Isoform Abundance</h2>
          </div>
          ${renderStackedAbundanceSVG(gene)}
        </div>
      </section>

      <div class="section-tag">Protein (CDS Only)</div>
      <section class="grid-bottom">
        <div class="card">
          <div class="card-header-row">
            <h2 class="card-title">Protein Isoforms &amp; Domain Architecture</h2>
            ${domainLegendHtml}
          </div>
          <div id="proteinPlotHost" class="plot-scroll-y">${renderProteinCdsSVG(gene, selectedTxs, cdsMapper, domainMap, state.winByPanel.protein)}</div>
          ${renderWindowBarHTML("protein", state.winByPanel.protein, formatWindowReadout("protein", state.winByPanel.protein, genomicBounds, cdsMapper))}
        </div>
        <div class="card">
          <div class="card-header-row">
            <h2 class="card-title">Domain Preservation Summary</h2>
          </div>
          ${renderDomainTableHTML(gene, domainMap)}
        </div>
      </section>
    `;

    function updateWindowBarUI(panelKey) {
      const ws = state.winByPanel[panelKey];
      const selEl = mount.querySelector(`.win-sel[data-panel="${panelKey}"]`);
      if (selEl) {
        selEl.style.left = `${(ws.u0 * 100).toFixed(3)}%`;
        selEl.style.width = `${((ws.u1 - ws.u0) * 100).toFixed(3)}%`;
      }
      const valEl = document.getElementById(`winVal_${panelKey}`);
      if (valEl) valEl.textContent = formatWindowReadout(panelKey, ws, genomicBounds, cdsMapper);
    }

    function rerenderPanel(panelKey, singleProteinId = null) {
      const ws = state.winByPanel[panelKey];
      if (panelKey === "gene") {
        const curSels = state.selectionsByGene[gene.gene_name];
        const protsToUpdate = singleProteinId
          ? gene.proteins.filter(p => p.protein_id === singleProteinId)
          : gene.proteins;
        protsToUpdate.forEach(p => {
          const tid = curSels[p.protein_id];
          const tx = p.transcripts.find(t => t.transcript_id === tid) || p.transcripts[0];
          const cell = mount.querySelector(`.tx-svg-cell[data-protein="${CSS.escape(p.protein_id)}"]`);
          if (cell && tx) {
            cell.innerHTML = renderSingleTranscriptTrackSVG(tx, p, genomicBounds, domainMap, ws);
          }
        });
        if (!singleProteinId) {
          const axisHost = document.getElementById("txAxisHost");
          if (axisHost) axisHost.innerHTML = renderTranscriptAxisSVG(gene, genomicBounds, ws);
        }
      } else {
        const curTxs = getSelectedTranscripts(gene, state.selectionsByGene[gene.gene_name]);
        document.getElementById("proteinPlotHost").innerHTML = renderProteinCdsSVG(gene, curTxs, cdsMapper, domainMap, ws);
      }
      updateWindowBarUI(panelKey);
      bindTooltips(mount);
    }

    mount.querySelectorAll(".win-track").forEach(track => {
      const pk = track.getAttribute("data-panel");
      track.addEventListener("pointerdown", e => {
        const rect = track.getBoundingClientRect();
        if (rect.width <= 0) return;
        const edge = e.target.getAttribute ? e.target.getAttribute("data-edge") : null;
        const isSel = e.target.classList && e.target.classList.contains("win-sel");
        const startX = e.clientX;
        const startU0 = state.winByPanel[pk].u0;
        const startU1 = state.winByPanel[pk].u1;
        const minSpan = 0.01;

        if (!edge && !isSel) {
          const clickU = Math.max(0, Math.min(1, (e.clientX - rect.left) / rect.width));
          const span = startU1 - startU0;
          if (span < 0.995) {
            let nu0 = clickU - span / 2;
            nu0 = Math.max(0, Math.min(1 - span, nu0));
            state.winByPanel[pk] = { u0: nu0, u1: nu0 + span };
            rerenderPanel(pk);
          }
          return;
        }

        e.preventDefault();
        if (track.setPointerCapture) {
          try { track.setPointerCapture(e.pointerId); } catch (_) {}
        }

        function onMove(ev) {
          const du = (ev.clientX - startX) / rect.width;
          if (edge === "left") {
            const nu0 = Math.max(0, Math.min(startU1 - minSpan, startU0 + du));
            state.winByPanel[pk] = { u0: nu0, u1: startU1 };
          } else if (edge === "right") {
            const nu1 = Math.min(1, Math.max(startU0 + minSpan, startU1 + du));
            state.winByPanel[pk] = { u0: startU0, u1: nu1 };
          } else {
            const span = startU1 - startU0;
            const nu0 = Math.max(0, Math.min(1 - span, startU0 + du));
            state.winByPanel[pk] = { u0: nu0, u1: nu0 + span };
          }
          rerenderPanel(pk);
        }

        function onUp() {
          window.removeEventListener("pointermove", onMove);
          window.removeEventListener("pointerup", onUp);
          window.removeEventListener("pointercancel", onUp);
        }

        window.addEventListener("pointermove", onMove);
        window.addEventListener("pointerup", onUp);
        window.addEventListener("pointercancel", onUp);
      });
    });

    mount.querySelectorAll(".win-reset").forEach(btn => {
      btn.addEventListener("click", () => {
        const pk = btn.getAttribute("data-panel");
        state.winByPanel[pk] = { u0: 0, u1: 1 };
        rerenderPanel(pk);
      });
    });

    mount.querySelectorAll(".tx-btn").forEach(btn => {
      btn.addEventListener("click", () => {
        const pid = btn.getAttribute("data-protein");
        const tid = btn.getAttribute("data-tx");
        const prot = gene.proteins.find(p => p.protein_id === pid);
        state.selectionsByGene[gene.gene_name][pid] = tid;

        mount.querySelectorAll(`.tx-btn[data-protein="${CSS.escape(pid)}"]`).forEach(b => {
          const isAct = b.getAttribute("data-tx") === tid;
          b.classList.toggle("active", isAct);
          if (isAct && prot) {
            b.style.borderColor = prot.color;
            b.style.background = prot.color + "22";
          } else {
            b.style.borderColor = "";
            b.style.background = "";
          }
        });

        rerenderPanel("gene", pid);
        rerenderPanel("protein");
      });
    });

    bindTooltips(mount);
  }
"""


def render_gene_html(gene: Gene, mode: BoundaryMode = BoundaryMode.CDS) -> str:
    """Render a standalone interactive HTML5 + SVG visualizer page for a single Gene."""
    payload = build_gene_visualizer_payload(gene, mode=mode)
    gene_map_json = json.dumps({payload["gene_name"]: payload})

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>{html.escape(payload['gene_name'])} — Isoform Switch Visualizer</title>
  <style>{_APP_CSS}</style>
</head>
<body>
  {_SHARED_SVG_DEFS}
  <main class="main-area">
    <div id="geneMount" class="page"></div>
  </main>
  <div id="tooltip"></div>
  <script>
    const GENE_MAP = {gene_map_json};
    {_RENDERER_JS}
    state.activeGene = {json.dumps(payload['gene_name'])};
    renderActiveGene();
  </script>
</body>
</html>
"""


def render_gene_browser_html(
    genes: Mapping[str, Gene],
    mode: BoundaryMode = BoundaryMode.CDS,
    initial_gene: str | None = None,
    aliases: Mapping[str, tuple[str, ...]] | None = None,
) -> str:
    """
    Render a multi-gene HTML visualizer with a collapsible left Gene Lookup sidebar tab.
    """
    alias_map = dict(DEFAULT_GENE_ALIASES)
    if aliases:
        alias_map.update(aliases)

    payloads: dict[str, dict] = {}
    sidebar_buttons: list[str] = []

    for name, gene in genes.items():
        if not gene.transcripts:
            continue
        gene_aliases = alias_map.get(name, ())
        payload = build_gene_visualizer_payload(gene, aliases=gene_aliases, mode=mode)
        payloads[name] = payload

    if not payloads:
        raise ValueError("No valid genes with coding transcripts available to render.")

    valid_names = list(payloads.keys())
    active_name = initial_gene if initial_gene in payloads else valid_names[0]

    index_entries = [
        {
            "gene_name": name,
            "gene_id": p["gene_id"],
            "aliases": p["aliases"],
            "chrom": p["chrom"],
            "strand": p["strand"],
            "protein_count": p["protein_count"],
            "transcript_count": p["transcript_count"],
        }
        for name, p in payloads.items()
    ]

    browser_js = """
    const GENE_INDEX = """ + json.dumps(index_entries) + """;
    const topSearch = document.getElementById("topGeneSearch");
    const acDropdown = document.getElementById("searchDropdown");
    const countBadge = document.getElementById("geneCountBadge");
    let acMatches = [];
    let acCursor = -1;

    countBadge.textContent = `${GENE_INDEX.length.toLocaleString("en-US")} genes`;

    function matchScore(entry, q) {
      const ql = q.toLowerCase();
      const nameL = entry.gene_name.toLowerCase();
      const idL = entry.gene_id.toLowerCase();
      const aliasesL = (entry.aliases || []).map(a => a.toLowerCase());
      if (nameL === ql || aliasesL.includes(ql)) return 0;
      if (nameL.startsWith(ql) || aliasesL.some(a => a.startsWith(ql))) return 1;
      if (idL === ql || idL.startsWith(ql)) return 2;
      if (nameL.includes(ql) || aliasesL.some(a => a.includes(ql)) || idL.includes(ql)) return 3;
      return 99;
    }

    function filterIndex(q, limit = 12) {
      if (!q) return GENE_INDEX.slice(0, limit);
      const scored = [];
      for (const entry of GENE_INDEX) {
        const sc = matchScore(entry, q);
        if (sc < 99) scored.push([sc, entry]);
      }
      scored.sort((a, b) => a[0] - b[0] || a[1].gene_name.localeCompare(b[1].gene_name));
      return scored.slice(0, limit).map(x => x[1]);
    }

    function selectGene(name) {
      if (!GENE_MAP[name]) return;
      state.activeGene = name;
      renderActiveGene();
      if (window.location.hash !== "#gene=" + encodeURIComponent(name)) {
        history.replaceState(null, "", "#gene=" + encodeURIComponent(name));
      }
    }

    function renderAutocomplete(q) {
      if (!q.trim()) {
        acDropdown.classList.remove("open");
        acDropdown.innerHTML = "";
        acMatches = [];
        acCursor = -1;
        return;
      }
      acMatches = filterIndex(q.trim(), 12);
      acCursor = acMatches.length ? 0 : -1;
      if (!acMatches.length) {
        acDropdown.innerHTML = `<div class="ac-item"><span class="ac-meta">No matching genes for "${esc(q)}"</span></div>`;
        acDropdown.classList.add("open");
        return;
      }
      acDropdown.innerHTML = acMatches.map((e, i) => {
        const aliasHtml = (e.aliases && e.aliases.length)
          ? `<span class="ac-alias">aka ${e.aliases.slice(0, 3).map(esc).join(", ")}</span>`
          : "";
        return `
          <button type="button" class="ac-item${i === 0 ? " selected" : ""}" data-gene="${esc(e.gene_name)}">
            <div><span class="ac-main">${esc(e.gene_name)}</span>${aliasHtml}</div>
            <div class="ac-meta">${esc(e.gene_id)} · Chr ${esc(e.chrom)} (${esc(e.strand)}) · ${e.protein_count} prot</div>
          </button>
        `;
      }).join("");
      acDropdown.classList.add("open");
      acDropdown.querySelectorAll(".ac-item[data-gene]").forEach(btn => {
        btn.addEventListener("mousedown", ev => {
          ev.preventDefault();
          selectGene(btn.getAttribute("data-gene"));
          acDropdown.classList.remove("open");
        });
      });
    }

    topSearch.addEventListener("input", () => renderAutocomplete(topSearch.value));
    topSearch.addEventListener("focus", () => { if (topSearch.value.trim()) renderAutocomplete(topSearch.value); });
    topSearch.addEventListener("blur", () => setTimeout(() => acDropdown.classList.remove("open"), 150));
    topSearch.addEventListener("keydown", ev => {
      if (!acMatches.length) return;
      if (ev.key === "ArrowDown") {
        ev.preventDefault();
        acCursor = (acCursor + 1) % acMatches.length;
      } else if (ev.key === "ArrowUp") {
        ev.preventDefault();
        acCursor = (acCursor - 1 + acMatches.length) % acMatches.length;
      } else if (ev.key === "Enter") {
        ev.preventDefault();
        const pick = acMatches[Math.max(0, acCursor)];
        if (pick) {
          selectGene(pick.gene_name);
          acDropdown.classList.remove("open");
          topSearch.blur();
        }
        return;
      } else if (ev.key === "Escape") {
        acDropdown.classList.remove("open");
        return;
      }
      acDropdown.querySelectorAll(".ac-item[data-gene]").forEach((el, idx) => {
        el.classList.toggle("selected", idx === acCursor);
      });
    });

    if (window.location.hash.startsWith("#gene=")) {
      const requested = decodeURIComponent(window.location.hash.slice(6));
      if (GENE_MAP[requested]) {
        state.activeGene = requested;
      }
    }
    selectGene(state.activeGene);
    """

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>ProtUtil2027 — Gene Isoform Browser</title>
  <style>{_APP_CSS}</style>
</head>
<body>
  {_SHARED_SVG_DEFS}
  <header class="topbar">
    <div class="topbar-brand">
      <span>ProtUtil2027</span>
      <span id="geneCountBadge" class="topbar-count">{len(payloads)} genes</span>
    </div>
    <div class="top-search-wrap">
      <input id="topGeneSearch" class="top-search-input" type="search" autocomplete="off"
             placeholder="Search gene name, alias (e.g. cdH1), or ID..." />
      <div id="searchDropdown" class="search-dropdown"></div>
    </div>
  </header>
  <main class="main-area">
    <div id="geneMount" class="page"></div>
  </main>
  <div id="tooltip"></div>
  <script>
    const GENE_MAP = {json.dumps(payloads)};
    {_RENDERER_JS}
    state.activeGene = {json.dumps(active_name)};
    {browser_js}
  </script>
</body>
</html>
"""


def compute_auth_token(username: str, password: str) -> str:
    """Compute SHA-256 hex digest for client-side login gate."""
    return hashlib.sha256(f"{username}:{password}".encode("utf-8")).hexdigest()


def render_web_app_html(
    api_mode: str = "static",
    initial_gene: str = "Neos",
    auth_token_hash: str | None = None,
) -> str:
    """
    Render the full-dataset web application shell with a top live-search autocomplete bar
    and optional client-side username/password login gate.

    `api_mode`:
      - `"static"`: fetches `./index.json` and `./genes/<file_key>.json`
      - `"api"`: fetches `/api/index` and `/api/gene/<gene_name>`
    """
    loader_js = """
    const API_MODE = """ + json.dumps(api_mode) + """;
    const INITIAL_GENE = """ + json.dumps(initial_gene) + """;
    const AUTH_HASH = """ + json.dumps(auth_token_hash) + """;
    let GENE_INDEX = [];
    const GENE_MAP = {};

    const topSearch = document.getElementById("topGeneSearch");
    const acDropdown = document.getElementById("searchDropdown");
    const countBadge = document.getElementById("geneCountBadge");
    let acMatches = [];
    let acCursor = -1;

    function matchScore(entry, q) {
      const ql = q.toLowerCase();
      const nameL = entry.gene_name.toLowerCase();
      const idL = entry.gene_id.toLowerCase();
      const aliasesL = (entry.aliases || []).map(a => a.toLowerCase());
      if (nameL === ql || aliasesL.includes(ql)) return 0;
      if (nameL.startsWith(ql) || aliasesL.some(a => a.startsWith(ql))) return 1;
      if (idL === ql || idL.startsWith(ql)) return 2;
      if (nameL.includes(ql) || aliasesL.some(a => a.includes(ql)) || idL.includes(ql)) return 3;
      return 99;
    }

    function filterIndex(q, limit = 15) {
      if (!q) return GENE_INDEX.slice(0, limit);
      const scored = [];
      for (const entry of GENE_INDEX) {
        const sc = matchScore(entry, q);
        if (sc < 99) scored.push([sc, entry]);
      }
      scored.sort((a, b) => a[0] - b[0] || a[1].gene_name.localeCompare(b[1].gene_name));
      return scored.slice(0, limit).map(x => x[1]);
    }

    function renderAutocomplete(q) {
      if (!q.trim()) {
        acDropdown.classList.remove("open");
        acDropdown.innerHTML = "";
        acMatches = [];
        acCursor = -1;
        return;
      }
      acMatches = filterIndex(q.trim(), 12);
      acCursor = acMatches.length ? 0 : -1;
      if (!acMatches.length) {
        acDropdown.innerHTML = `<div class="ac-item"><span class="ac-meta">No matching genes for "${esc(q)}"</span></div>`;
        acDropdown.classList.add("open");
        return;
      }
      acDropdown.innerHTML = acMatches.map((e, i) => {
        const aliasHtml = (e.aliases && e.aliases.length)
          ? `<span class="ac-alias">aka ${e.aliases.slice(0, 3).map(esc).join(", ")}</span>`
          : "";
        return `
          <button type="button" class="ac-item${i === 0 ? " selected" : ""}" data-gene="${esc(e.gene_name)}">
            <div><span class="ac-main">${esc(e.gene_name)}</span>${aliasHtml}</div>
            <div class="ac-meta">${esc(e.gene_id)} · Chr ${esc(e.chrom)} (${esc(e.strand)}) · ${e.protein_count} prot</div>
          </button>
        `;
      }).join("");
      acDropdown.classList.add("open");
      acDropdown.querySelectorAll(".ac-item[data-gene]").forEach(btn => {
        btn.addEventListener("mousedown", ev => {
          ev.preventDefault();
          loadAndSelectGene(btn.getAttribute("data-gene"));
          acDropdown.classList.remove("open");
        });
      });
    }

    async function loadAndSelectGene(name) {
      if (!GENE_MAP[name]) {
        const entry = GENE_INDEX.find(e => e.gene_name === name);
        const url = API_MODE === "api"
          ? `/api/gene/${encodeURIComponent(name)}`
          : `./genes/${encodeURIComponent(entry ? entry.file_key : name.replace(/\\//g, "_"))}.json`;
        const resp = await fetch(url);
        if (!resp.ok) {
          document.getElementById("geneMount").innerHTML = `<div class="card">Failed to load gene ${esc(name)}.</div>`;
          return;
        }
        GENE_MAP[name] = await resp.json();
      }
      state.activeGene = name;
      renderActiveGene();
      if (window.location.hash !== "#gene=" + encodeURIComponent(name)) {
        history.replaceState(null, "", "#gene=" + encodeURIComponent(name));
      }
    }

    topSearch.addEventListener("input", () => renderAutocomplete(topSearch.value));
    topSearch.addEventListener("focus", () => { if (topSearch.value.trim()) renderAutocomplete(topSearch.value); });
    topSearch.addEventListener("blur", () => setTimeout(() => acDropdown.classList.remove("open"), 150));
    topSearch.addEventListener("keydown", ev => {
      if (!acMatches.length) return;
      if (ev.key === "ArrowDown") {
        ev.preventDefault();
        acCursor = (acCursor + 1) % acMatches.length;
      } else if (ev.key === "ArrowUp") {
        ev.preventDefault();
        acCursor = (acCursor - 1 + acMatches.length) % acMatches.length;
      } else if (ev.key === "Enter") {
        ev.preventDefault();
        const pick = acMatches[Math.max(0, acCursor)];
        if (pick) {
          loadAndSelectGene(pick.gene_name);
          acDropdown.classList.remove("open");
          topSearch.blur();
        }
        return;
      } else if (ev.key === "Escape") {
        acDropdown.classList.remove("open");
        return;
      }
      acDropdown.querySelectorAll(".ac-item[data-gene]").forEach((el, idx) => {
        el.classList.toggle("selected", idx === acCursor);
      });
    });

    async function sha256Hex(text) {
      if (window.crypto && window.crypto.subtle) {
        const bytes = new TextEncoder().encode(text);
        const buf = await window.crypto.subtle.digest("SHA-256", bytes);
        return Array.from(new Uint8Array(buf)).map(b => b.toString(16).padStart(2, "0")).join("");
      }
      function rotr(n, x) { return (x >>> n) | (x << (32 - n)); }
      const K = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2
      ];
      let H = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];
      const msg = unescape(encodeURIComponent(text));
      const l = msg.length;
      const words = [];
      for (let i = 0; i < l; i++) words[i >> 2] |= msg.charCodeAt(i) << (24 - (i % 4) * 8);
      words[l >> 2] |= 0x80 << (24 - (l % 4) * 8);
      words[(((l + 8) >> 6) << 4) + 15] = l * 8;
      const W = new Array(64);
      for (let i = 0; i < words.length; i += 16) {
        let [a, b, c, d, e, f, g, h] = H;
        for (let t = 0; t < 64; t++) {
          if (t < 16) W[t] = words[i + t] | 0;
          else {
            const s0 = rotr(7, W[t - 15]) ^ rotr(18, W[t - 15]) ^ (W[t - 15] >>> 3);
            const s1 = rotr(17, W[t - 2]) ^ rotr(19, W[t - 2]) ^ (W[t - 2] >>> 10);
            W[t] = (W[t - 16] + s0 + W[t - 7] + s1) | 0;
          }
          const S1 = rotr(6, e) ^ rotr(11, e) ^ rotr(25, e);
          const ch = (e & f) ^ (~e & g);
          const temp1 = (h + S1 + ch + K[t] + W[t]) | 0;
          const S0 = rotr(2, a) ^ rotr(13, a) ^ rotr(22, a);
          const maj = (a & b) ^ (a & c) ^ (b & c);
          const temp2 = (S0 + maj) | 0;
          h = g; g = f; f = e; e = (d + temp1) | 0;
          d = c; c = b; b = a; a = (temp1 + temp2) | 0;
        }
        H = [H[0]+a, H[1]+b, H[2]+c, H[3]+d, H[4]+e, H[5]+f, H[6]+g, H[7]+h].map(x => x | 0);
      }
      return H.map(x => (x >>> 0).toString(16).padStart(8, "0")).join("");
    }

    async function boot() {
      const idxUrl = API_MODE === "api" ? "/api/index" : "./index.json";
      const resp = await fetch(idxUrl);
      GENE_INDEX = await resp.json();
      countBadge.textContent = `${GENE_INDEX.length.toLocaleString("en-US")} genes`;

      let startGene = INITIAL_GENE;
      if (window.location.hash.startsWith("#gene=")) {
        const req = decodeURIComponent(window.location.hash.slice(6));
        const hit = filterIndex(req, 1)[0];
        if (hit) startGene = hit.gene_name;
      }
      if (!GENE_INDEX.some(e => e.gene_name === startGene) && GENE_INDEX.length) {
        startGene = GENE_INDEX[0].gene_name;
      }
      if (startGene) await loadAndSelectGene(startGene);
    }

    const AUTH_KEY = "protiso_auth_v1";
    const authOverlay = document.getElementById("authOverlay");
    const logoutBtn = document.getElementById("topLogoutBtn");
    if (logoutBtn) {
      logoutBtn.addEventListener("click", () => {
        sessionStorage.removeItem(AUTH_KEY);
        window.location.reload();
      });
    }

    if (AUTH_HASH) {
      const saved = sessionStorage.getItem(AUTH_KEY);
      if (saved === AUTH_HASH) {
        if (authOverlay) authOverlay.style.display = "none";
        if (logoutBtn) logoutBtn.style.display = "inline-block";
        boot();
      } else {
        const form = document.getElementById("authForm");
        const errEl = document.getElementById("authErr");
        const userEl = document.getElementById("authUser");
        const passEl = document.getElementById("authPass");
        if (form) {
          form.addEventListener("submit", async e => {
            e.preventDefault();
            errEl.textContent = "";
            const digest = await sha256Hex(`${userEl.value}:${passEl.value}`);
            if (digest === AUTH_HASH) {
              sessionStorage.setItem(AUTH_KEY, AUTH_HASH);
              if (authOverlay) authOverlay.style.display = "none";
              if (logoutBtn) logoutBtn.style.display = "inline-block";
              boot();
            } else {
              errEl.textContent = "Invalid username or password.";
              passEl.value = "";
              passEl.focus();
            }
          });
        }
      }
    } else {
      boot();
    }
    """

    auth_overlay_html = (
        """  <div id="authOverlay" class="auth-overlay">
    <form id="authForm" class="auth-card" autocomplete="on">
      <h2 class="auth-title">ProteinIsoform2027</h2>
      <p class="auth-sub">Sign in to view the transcript &amp; protein isoform browser.</p>
      <label class="auth-field">
        <span>Username</span>
        <input id="authUser" type="text" required autocomplete="username" />
      </label>
      <label class="auth-field">
        <span>Password</span>
        <input id="authPass" type="password" required autocomplete="current-password" />
      </label>
      <button type="submit" class="auth-btn">Sign In</button>
      <div id="authErr" class="auth-err"></div>
    </form>
  </div>
"""
        if auth_token_hash
        else ""
    )
    logout_btn_html = (
        '    <button id="topLogoutBtn" type="button" class="topbar-logout" style="display:none;">Log out</button>\n'
        if auth_token_hash
        else ""
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>ProtUtil2027 — Transcript &amp; Domain Browser</title>
  <style>{_APP_CSS}</style>
</head>
<body>
  {_SHARED_SVG_DEFS}
{auth_overlay_html}  <header class="topbar">
    <div class="topbar-brand">
      <span>ProtUtil2027</span>
      <span id="geneCountBadge" class="topbar-count">Loading...</span>
    </div>
    <div class="top-search-wrap">
      <input id="topGeneSearch" class="top-search-input" type="search" autocomplete="off"
             placeholder="Search gene name, alias (e.g. cdH1), or ID (e.g. G5386)..." />
      <div id="searchDropdown" class="search-dropdown"></div>
    </div>
{logout_btn_html}  </header>
  <main class="main-area">
    <div id="geneMount" class="page">
      <div class="card">Loading gene browser...</div>
    </div>
  </main>
  <div id="tooltip"></div>
  <script>
{_RENDERER_JS}
{loader_js}
  </script>
</body>
</html>
"""


def write_gene_html(
    gene: Gene,
    output_path: str | Path,
    mode: BoundaryMode = BoundaryMode.CDS,
) -> Path:
    """Render and save a standalone HTML gene visualizer page to disk."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render_gene_html(gene, mode=mode), encoding="utf-8")
    return out


def write_gene_browser_html(
    genes: Mapping[str, Gene],
    output_path: str | Path,
    mode: BoundaryMode = BoundaryMode.CDS,
    initial_gene: str | None = None,
    aliases: Mapping[str, tuple[str, ...]] | None = None,
) -> Path:
    """Render and save a multi-gene HTML browser with a left Gene Lookup sidebar."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        render_gene_browser_html(genes, mode=mode, initial_gene=initial_gene, aliases=aliases),
        encoding="utf-8",
    )
    return out
