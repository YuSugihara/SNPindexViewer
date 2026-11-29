"""CLI entry point for launching SNPindexViewer locally."""

import argparse
import errno
import os
import sys
import webbrowser

from snpindex_viewer import __version__
from snpindex_viewer.report import build_offline_html
from snpindex_viewer.server import create_server


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog="snpindex-viewer",
        description="Launch SNPindexViewer locally to explore MutMap and QTL-seq output directories.",
    )
    parser.add_argument(
        "out_dir",
        nargs="?",
        default=None,
        help="Path to MutMap or QTL-seq output directory (omit to start in drag-and-drop mode).",
    )
    parser.add_argument(
        "--gff",
        default=None,
        help="Optional GFF3/GTF (.gz supported) path for aligned gene track (auto-detected from summary.json if omitted).",
    )
    parser.add_argument(
        "--export-html",
        default=None,
        metavar="PATH",
        help="Generate a standalone offline HTML report for OUT_DIR at PATH and exit (no web server).",
    )
    parser.add_argument(
        "--host",
        default="127.0.0.1",
        help="Bind host address [127.0.0.1].",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8765,
        help="Preferred TCP port (auto-increments if busy) [8765].",
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="Do not automatically open a web browser.",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.out_dir is not None and not os.path.isdir(args.out_dir):
        sys.stderr.write(f"Error: Directory not found: {args.out_dir}\n")
        sys.exit(1)
    if args.gff is not None and not os.path.isfile(args.gff):
        sys.stderr.write(f"Error: GFF3/GTF file not found: {args.gff}\n")
        sys.exit(1)

    if args.export_html is not None:
        if args.out_dir is None:
            sys.stderr.write("Error: OUT_DIR is required when using --export-html.\n")
            sys.exit(1)
        out_html = build_offline_html(
            out_dir=args.out_dir,
            output_html=args.export_html,
            gff_path=args.gff,
        )
        size_kb = os.path.getsize(out_html) / 1024.0
        print(f"Wrote standalone offline HTML report: {os.path.abspath(out_html)} ({size_kb:.1f} KB)", flush=True)
        return

    if args.host not in ("127.0.0.1", "localhost", "::1"):
        sys.stderr.write(
            f"Warning: Binding to '{args.host}' exposes local result files and assets to the network.\n"
        )

    server = None
    chosen_port = args.port
    for offset in range(25):
        try:
            server = create_server(
                out_dir=args.out_dir,
                gff_path=args.gff,
                host=args.host,
                port=args.port + offset,
            )
            chosen_port = args.port + offset
            break
        except OSError as exc:
            if exc.errno == errno.EADDRINUSE:
                continue
            raise

    if server is None:
        sys.stderr.write(f"Error: Could not bind any port starting at {args.port}.\n")
        sys.exit(1)

    url = f"http://{args.host}:{chosen_port}/"
    print(f"SNPindexViewer v{__version__} serving at {url}", flush=True)
    if args.out_dir:
        print(f"Output directory: {os.path.abspath(args.out_dir)}", flush=True)
    print("Press Ctrl+C to stop.", flush=True)

    if not args.no_browser:
        webbrowser.open(url)

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down SNPindexViewer.", flush=True)
    finally:
        server.server_close()
