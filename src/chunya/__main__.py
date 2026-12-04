"""chunya FILE [FILE ...] [-o page.html | --serve] | --app | --build-app DIR: structures in the browser, or the app."""
import argparse


def main(argv=None):
    from . import view

    p = argparse.ArgumentParser(prog="chunya", description="View crystal structures in the browser.")
    p.add_argument("files", nargs="*", help="structure file (CIF, POSCAR, XDATCAR, extxyz, cube, CHGCAR, ...); "
                                           "more files are added as volumes; none: an empty page to drop files on")
    p.add_argument("-o", "--output", help="write the page to this .html file instead of opening it")
    p.add_argument("--serve", action="store_true", help="one tab per file, served on http://localhost:PORT (for preview "
                                                         "panes and remote machines); Ctrl-C stops")
    p.add_argument("--port", type=int, default=8712, help="port for --serve (the next free one if taken; default 8712)")
    p.add_argument("--no-browser", action="store_true", help="with --serve or --app: do not open a browser")
    p.add_argument("--style", choices=["classic", "soft", "glossy", "outline"], help="lighting style")
    p.add_argument("--theme", choices=["dark", "light"], help="page theme")
    p.add_argument("--app", action="store_true", help="serve the installable app on http://localhost:8711 and open it")
    p.add_argument("--build-app", metavar="DIR", help="write the static app (index.html, manifest, service worker, icons) to DIR")
    a = p.parse_args(argv)
    if a.build_app or a.app:
        from ._app import build, serve

        if a.build_app:
            print(build(a.build_app))
        if a.app:
            serve(open_browser=not a.no_browser)
        return
    opts = {k: v for k, v in (("style", a.style), ("theme", a.theme)) if v}
    if a.serve:
        from ._app import serve_files

        serve_files(a.files, port=a.port, open_browser=not a.no_browser, **opts)
        return
    v = view(a.files[0] if a.files else None, volume=a.files[1:] or None, **opts)
    if a.output:
        print(v.save(a.output))
    else:
        print(v.open())


if __name__ == "__main__":
    main()
