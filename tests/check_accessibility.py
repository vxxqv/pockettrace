"""Check offline workbench views and example reports with a pinned axe-core release."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import tarfile
from urllib.request import urlopen

from playwright.sync_api import sync_playwright

from browser_workbench import ATLAS, COMPARE, ROOT, ROUTES, SITE, select_upload_test_pair


VERSION = "4.10.3"
DIGEST = "880970c081707360e64f34cea25ff91892f5bc95675b0776925b9709dd8a68bb"
SOURCE = f"https://registry.npmjs.org/axe-core/-/axe-core-{VERSION}.tgz"
TAGS = ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa"]


def verified_script(path, fetch):
    if path.is_file():
        contents = path.read_bytes()
    elif fetch:
        with urlopen(SOURCE, timeout=45) as response:
            archive_bytes = response.read(3_000_001)
        if len(archive_bytes) > 3_000_000:
            raise ValueError("The axe-core archive exceeded the size limit.")
        with tarfile.open(fileobj=BytesIO(archive_bytes), mode="r:gz") as archive:
            member = archive.getmember("package/axe.min.js")
            if not member.isfile() or member.size > 1_000_000:
                raise ValueError("Unexpected audit script in the archive.")
            contents = archive.extractfile(member).read()
    else:
        raise ValueError("Supply --axe PATH or use --fetch-axe for the initial download.")
    if sha256(contents).hexdigest() != DIGEST:
        raise ValueError("The audit script does not match the pinned SHA-256.")
    return contents.decode("utf-8")


def audit(script, browser_path, widths):
    cases = [("web/" + route, SITE + "#" + route, heading) for route, heading in ROUTES.items()]
    cases.extend(("web/atlas-" + case, ATLAS + "#case=" + case, "Structure atlas")
                 for case in ("adk-ap5", "hemoglobin-oxygen", "ubiquitin-nmr"))
    cases.extend((name, COMPARE, "Compare structures")
                 for name in ("web/compare-empty", "web/compare-result"))
    cases.extend(("examples/" + p.parent.name, p.resolve().as_uri(), None)
                 for p in sorted((ROOT / "examples").glob("*/report.html")))
    records = []
    with sync_playwright() as system:
        browser = system.chromium.launch(executable_path=browser_path)
        for width in widths:
            context = browser.new_context(offline=True, viewport={"width": width, "height": 900},
                                          reduced_motion="reduce")
            page = context.new_page()
            for case, url, heading in cases:
                page.goto(url, wait_until="load")
                if heading:
                    page.get_by_role("heading", level=1, name=heading, exact=True).wait_for()
                if case == "web/compare-result":
                    select_upload_test_pair(page)
                    page.locator("#compare-structures").click()
                    page.locator("#atlas-case-title").wait_for()
                if not page.evaluate("Boolean(globalThis.axe)"):
                    page.evaluate(script)
                result = page.evaluate("""async tags => {
                    const result = await axe.run(document, {runOnly: {type: 'tag', values: tags}});
                    return { passed_rules: result.passes.length,
                        incomplete_rules: result.incomplete.map(r => r.id),
                        violations: result.violations.map(r => ({rule:r.id, impact:r.impact,
                            targets:r.nodes.map(n => n.target)})) };
                }""", TAGS)
                records.append({"page": case, "width": width, **result})
            context.close()
        browser.close()
    return {"axe_version": VERSION, "script_sha256": DIGEST, "ruleset_tags": TAGS, "pages": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axe", type=Path, default=Path("node_modules/axe-core/axe.min.js"))
    parser.add_argument("--fetch-axe", action="store_true", help="Fetch and verify the pinned script once in memory")
    parser.add_argument("--browser", help="Optional path to a Chromium executable")
    parser.add_argument("--width", action="append", type=int, help="Repeat to audit multiple widths (default 1366)")
    parser.add_argument("--out", type=Path, help="New JSON file for findings and cases requiring manual judgment")
    args = parser.parse_args()
    widths = args.width or [1366]
    if any(width < 320 or width > 4096 for width in widths):
        parser.error("Choose a width from 320 to 4096 pixels.")
    try:
        result = audit(verified_script(args.axe, args.fetch_axe), args.browser, widths)
        if args.out:
            with args.out.open("x", encoding="utf-8", newline="\n") as stream:
                json.dump(result, stream, indent=2)
                stream.write("\n")
    except (OSError, ValueError, tarfile.TarError, KeyError) as exc:
        parser.exit(2, f"Accessibility check could not run: {exc}\n")
    failed = [item for item in result["pages"] if item["violations"]]
    print(f"{len(result['pages'])} page and viewport checks; {len(failed)} with automated violations.")
    for item in failed:
        print(item["page"], item["width"], [v["rule"] for v in item["violations"]])
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
