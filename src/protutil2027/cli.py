"""Unified command-line interface for ProtUtil2027."""

from __future__ import annotations

import argparse
from pathlib import Path

from .config import PipelineConfig
from .io import build_genes_from_inputs, export_json_bundle, export_sqlite
from .models import BoundaryMode
from .scoring import build_pst_table
from .splicing import compute_as_breakdown_table, extract_as_events, write_as_event_tsvs
from .viz import plot_as_event_comparison, plot_as_heatmap, plot_gene_overview, plot_pst_heatmap
from .web import DEFAULT_GENE_ALIASES, create_app, write_gene_browser_html, write_gene_html


def _add_input_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-t", "--transcriptome", required=True, help="Path to tappAS GFF3 file.")
    parser.add_argument("-e", "--expression", required=True, help="Path to DEA transcript TSV.")
    parser.add_argument("-g", "--gene-names", required=True, help="Path to target gene whitelist.")
    parser.add_argument("-c", "--cage", required=True, help="Path to CAGE / 3P-seq cluster table.")
    parser.add_argument(
        "-s",
        "--stringent-cutoff",
        type=float,
        default=0.0,
        help="Minimum weight proportion (0-1) required for a transcript (default: 0.0).",
    )


def _load_genes(args: argparse.Namespace):
    cfg = PipelineConfig(stringent_cutoff=args.stringent_cutoff)
    genes, summary = build_genes_from_inputs(
        transcriptome_path=args.transcriptome,
        expression_path=args.expression,
        gene_names_path=args.gene_names,
        cage_path=args.cage,
        config=cfg,
    )
    print(
        f"Loaded {summary.genes_built}/{summary.genes_requested} genes "
        f"(skipped missing={summary.genes_skipped_missing}, "
        f"low_weight={summary.genes_skipped_low_weight}, "
        f"noncoding_tx={summary.transcripts_skipped_noncoding}, "
        f"cutoff_tx={summary.transcripts_skipped_cutoff})."
    )
    return genes, cfg


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="protiso", description="ProtUtil2027 isoform-switching CLI.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # export-db
    p_db = subparsers.add_parser("export-db", help="Export SQLite database and optional JSON web bundle.")
    _add_input_args(p_db)
    p_db.add_argument("-o", "--db-path", required=True, help="Output SQLite .db path.")
    p_db.add_argument("--json-dir", default=None, help="Optional directory for web JSON bundle.")
    p_db.add_argument("--dataset-name", default="protiso", help="Dataset name metadata.")
    p_db.add_argument("--control-label", default="Control", help="Control condition label.")
    p_db.add_argument("--test-label", default="Test", help="Test condition label.")
    p_db.add_argument("--auth-user", default=None, help="Optional login gate username for static index.html.")
    p_db.add_argument("--auth-password", default=None, help="Optional login gate password for static index.html.")

    # pst
    p_pst = subparsers.add_parser("pst", help="Compute PST score table and heatmap.")
    _add_input_args(p_pst)
    p_pst.add_argument("-o", "--output", required=True, help="Output directory.")
    p_pst.add_argument("--mode", choices=["cds", "transcript"], default="cds")
    p_pst.add_argument("--img-format", choices=["png", "svg", "tiff"], default="png")

    # as-heatmap
    p_as = subparsers.add_parser("as-heatmap", help="Compute AS subtype breakdown table and heatmap.")
    _add_input_args(p_as)
    p_as.add_argument("-o", "--output", required=True, help="Output directory.")
    p_as.add_argument("--cutoff", type=float, default=0.5, help="Minimum normalized AS score (default: 0.5).")
    p_as.add_argument("--img-format", choices=["png", "svg", "tiff"], default="png")

    # extract-events
    p_ext = subparsers.add_parser("extract-events", help="Extract pairwise AS events into TSVs.")
    _add_input_args(p_ext)
    p_ext.add_argument("-o", "--output", required=True, help="Output directory.")
    p_ext.add_argument("--header", action="store_true", help="Include column headers in TSV outputs.")

    # plot-genes
    p_pg = subparsers.add_parser("plot-genes", help="Render transcript overview plots for genes.")
    _add_input_args(p_pg)
    p_pg.add_argument("-o", "--output", required=True, help="Output directory.")
    p_pg.add_argument("--mode", choices=["cds", "transcript"], default="cds")
    p_pg.add_argument("--img-format", choices=["png", "svg", "tiff"], default="png")
    p_pg.add_argument("--genes", nargs="*", default=None, help="Optional subset of gene names to plot.")

    # plot-events
    p_pe = subparsers.add_parser("plot-events", help="Render top pairwise AS event comparison plots.")
    _add_input_args(p_pe)
    p_pe.add_argument("-o", "--output", required=True, help="Output directory.")
    p_pe.add_argument("--img-format", choices=["png", "svg", "tiff"], default="png")
    p_pe.add_argument("--top-events", type=int, default=5, help="Top events per type to plot (default: 5).")
    p_pe.add_argument(
        "--sort-by-weight",
        action="store_true",
        help="Sort events by descending switch weight before taking top N.",
    )

    # render-html
    p_html = subparsers.add_parser("render-html", help="Render interactive HTML gene visualizer page(s).")
    _add_input_args(p_html)
    p_html.add_argument("-o", "--output", required=True, help="Output HTML file (single gene) or directory.")
    p_html.add_argument("--mode", choices=["cds", "transcript"], default="cds")
    p_html.add_argument("--genes", nargs="+", required=True, help="One or more gene names to render.")

    # serve
    p_srv = subparsers.add_parser("serve", help="Start the local Flask web visualizer backed by protiso.db.")
    p_srv.add_argument("--db", required=True, help="Path to protiso.db SQLite database.")
    p_srv.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1).")
    p_srv.add_argument("--port", type=int, default=5050, help="Port number (default: 5050).")

    # run-all
    p_all = subparsers.add_parser("run-all", help="Run PST, AS breakdown, AS extraction, plots, and DB export.")
    _add_input_args(p_all)
    p_all.add_argument("-o", "--output", required=True, help="Root output directory.")
    p_all.add_argument("--mode", choices=["cds", "transcript"], default="cds")
    p_all.add_argument("--img-format", choices=["png", "svg", "tiff"], default="png")
    p_all.add_argument("--top-events", type=int, default=5, help="Top AS events per type to plot.")

    args = parser.parse_args(argv)
    if args.command == "serve":
        app = create_app(args.db)
        print(f"Serving ProtUtil2027_Web at http://{args.host}:{args.port} (db={args.db})")
        app.run(host=args.host, port=args.port, debug=False)
        return 0

    genes, cfg = _load_genes(args)

    if args.command == "export-db":
        events = extract_as_events(genes, config=cfg)
        db_out = export_sqlite(
            genes,
            db_path=args.db_path,
            dataset_name=args.dataset_name,
            control_label=args.control_label,
            test_label=args.test_label,
            config=cfg,
            events_by_type=events,
        )
        print(f"Wrote SQLite database: {db_out}")
        if args.json_dir:
            j_out = export_json_bundle(
                genes,
                args.json_dir,
                events_by_type=events,
                auth_user=args.auth_user,
                auth_password=args.auth_password,
            )
            print(f"Wrote web JSON bundle: {j_out}")
        return 0

    if args.command == "pst":
        out = Path(args.output)
        out.mkdir(parents=True, exist_ok=True)
        mode = BoundaryMode(args.mode)
        df = build_pst_table(genes, mode=mode)
        df.to_csv(out / "AltPSTTable.csv")
        if not df.empty:
            plot_pst_heatmap(df, save_path=out / f"AltPSTHeatmap.{args.img_format}")
        print(f"Saved PST outputs for {len(df)} genes to {out}")
        return 0

    if args.command == "as-heatmap":
        out = Path(args.output)
        out.mkdir(parents=True, exist_ok=True)
        df = compute_as_breakdown_table(genes, as_dominance_cutoff=args.cutoff)
        df.to_csv(out / "AltSpliceHeatmap.csv")
        if not df.empty:
            plot_as_heatmap(df, save_path=out / f"AltSpliceHeatmap.{args.img_format}")
        print(f"Saved AS heatmap outputs for {len(df)} genes to {out}")
        return 0

    if args.command == "extract-events":
        events = extract_as_events(genes, config=cfg)
        written = write_as_event_tsvs(events, args.output, include_header=args.header)
        print(f"Wrote {len(written)} AS event TSVs to {args.output}")
        return 0

    if args.command == "plot-genes":
        out = Path(args.output)
        out.mkdir(parents=True, exist_ok=True)
        mode = BoundaryMode(args.mode)
        targets = args.genes if args.genes else list(genes.keys())
        plotted = 0
        for name in targets:
            gene = genes.get(name)
            if gene is None or not gene.transcripts:
                continue
            safe_name = name.replace("/", "_")
            plot_gene_overview(
                gene,
                save_path=out / f"{safe_name}.{args.img_format}",
                mode=mode,
                stringent_cutoff=cfg.stringent_cutoff,
            )
            plotted += 1
        print(f"Saved {plotted} gene plots to {out}")
        return 0

    if args.command == "plot-events":
        out = Path(args.output)
        out.mkdir(parents=True, exist_ok=True)
        events = extract_as_events(genes, config=cfg)
        plotted = 0
        for etype, ev_list in events.items():
            ordered = sorted(ev_list, key=lambda e: e.weight, reverse=True) if args.sort_by_weight else ev_list
            for idx, ev in enumerate(ordered[: args.top_events]):
                gene = genes.get(ev.gene_name)
                if gene is None:
                    continue
                safe_name = ev.gene_name.replace("/", "_")
                plot_as_event_comparison(
                    gene,
                    ev,
                    save_path=out / f"{etype}_{safe_name}_{idx}.{args.img_format}",
                    config=cfg,
                )
                plotted += 1
        print(f"Saved {plotted} AS event plots to {out}")
        return 0

    if args.command == "render-html":
        mode = BoundaryMode(args.mode)
        out = Path(args.output)
        alias_lookup: dict[str, str] = {}
        for canonical, aliases in DEFAULT_GENE_ALIASES.items():
            for al in aliases:
                alias_lookup[al.lower()] = canonical

        resolved_genes = {}
        for name in args.genes:
            target_name = name if name in genes else alias_lookup.get(name.lower(), name)
            gene = genes.get(target_name)
            if gene is not None and len(gene.transcripts) >= 2:
                resolved_genes[target_name] = gene

        if not resolved_genes:
            raise ValueError(f"None of the requested genes ({args.genes}) had >=2 transcripts.")

        if out.suffix.lower() in {".html", ".htm"}:
            if len(resolved_genes) == 1:
                only_gene = next(iter(resolved_genes.values()))
                write_gene_html(only_gene, out, mode=mode)
            else:
                write_gene_browser_html(resolved_genes, out, mode=mode)
            print(f"Wrote HTML visualizer ({len(resolved_genes)} gene(s)): {out}")
            return 0

        out.mkdir(parents=True, exist_ok=True)
        for name, gene in resolved_genes.items():
            safe_name = name.replace("/", "_")
            write_gene_html(gene, out / f"{safe_name}.html", mode=mode)
        print(f"Wrote {len(resolved_genes)} HTML visualizer page(s) to {out}")
        return 0

    if args.command == "run-all":
        out = Path(args.output)
        mode = BoundaryMode(args.mode)

        pst_dir = out / "PST_Heatmap"
        pst_dir.mkdir(parents=True, exist_ok=True)
        pst_df = build_pst_table(genes, mode=mode)
        pst_df.to_csv(pst_dir / "AltPSTTable.csv")
        if not pst_df.empty:
            plot_pst_heatmap(pst_df, save_path=pst_dir / f"AltPSTHeatmap.{args.img_format}")

        as_dir = out / "AS_Heatmap"
        as_dir.mkdir(parents=True, exist_ok=True)
        as_df = compute_as_breakdown_table(genes, as_dominance_cutoff=cfg.as_dominance_cutoff)
        as_df.to_csv(as_dir / "AltSpliceHeatmap.csv")
        if not as_df.empty:
            plot_as_heatmap(as_df, save_path=as_dir / f"AltSpliceHeatmap.{args.img_format}")

        events = extract_as_events(genes, config=cfg)
        write_as_event_tsvs(events, out / "AS_Events", include_header=True)

        tx_img_dir = out / "TranscriptImages"
        for name, gene in genes.items():
            safe_name = name.replace("/", "_")
            plot_gene_overview(
                gene,
                save_path=tx_img_dir / f"{safe_name}.{args.img_format}",
                mode=mode,
                stringent_cutoff=cfg.stringent_cutoff,
            )

        ev_img_dir = out / "AS_Events_Plots"
        for etype, ev_list in events.items():
            for idx, ev in enumerate(ev_list[: args.top_events]):
                gene = genes.get(ev.gene_name)
                if gene is not None:
                    safe_name = ev.gene_name.replace("/", "_")
                    plot_as_event_comparison(
                        gene,
                        ev,
                        save_path=ev_img_dir / f"{etype}_{safe_name}_{idx}.{args.img_format}",
                        config=cfg,
                    )

        export_sqlite(genes, out / "protiso.db", config=cfg, events_by_type=events)
        export_json_bundle(genes, out / "web_json", events_by_type=events)
        print(f"Completed full pipeline run in {out}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
