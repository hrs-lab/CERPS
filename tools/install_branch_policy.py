#!/usr/bin/env python3
"""One-shot installation of the CERPS single-branch policy.

Applies, in order:

  1. the repository ruleset from docs/ci/main-only-branch-policy.json
     (blocks branch creation, deletion of main, and force-pushes);
  2. docs/ci/tests.yml                -> .github/workflows/tests.yml
  3. docs/ci/enforce-single-branch.yml ->
     .github/workflows/enforce-single-branch.yml (belt-and-braces: any newly
     created non-main branch is deleted by Actions);
  4. classic branch protection on main (optional, --with-protection).

The token MUST be a classic PAT with `repo` + `workflow` scopes, or a
fine-grained PAT with `Administration: read and write`, `Contents: read and
write` and `Workflows: read and write`. The automation token used on
2026-11-06 lacks those permissions; this script reports that clearly instead
of pretending to succeed.

Usage (from the repository root, or anywhere with --repo-root):

    export GITHUB_TOKEN=<token-with-the-permissions-above>
    python tools/install_branch_policy.py
    python tools/install_branch_policy.py --dry-run
    python tools/install_branch_policy.py --skip-protection

No credential is stored in this file, in the repository, or in any log.
Idempotent: re-running it does not duplicate rulesets or rewrite unchanged
workflow files. Standard library only.
"""
from __future__ import annotations

import argparse
import base64
import json
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path

OWNER, REPO = "hrs-lab", "CERPS"
AUTHOR = {"name": "hrs-lab", "email": "77771845+hrs-lab@users.noreply.github.com"}
BASE = f"https://api.github.com/repos/{OWNER}/{REPO}"


class Client:
    def __init__(self, token: str, dry_run: bool = False):
        self.token = token
        self.dry_run = dry_run
        self.headers = {
            "Authorization": "Bearer " + token,
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2022-11-28",
            "User-Agent": "cerps-branch-policy-installer",
            "Content-Type": "application/json",
        }

    def call(self, method: str, path: str, body=None):
        url = path if path.startswith("https://") else BASE + path
        data = json.dumps(body).encode("utf-8") if body is not None else None
        req = urllib.request.Request(url, data=data, method=method,
                                     headers=self.headers)
        if self.dry_run and method != "GET":
            return "DRY-RUN", {"skipped": True}
        try:
            with urllib.request.urlopen(req, timeout=45) as r:
                raw = r.read()
                return r.status, (json.loads(raw) if raw else {})
        except urllib.error.HTTPError as e:
            raw = e.read().decode("utf-8", "replace")
            try:
                return e.code, json.loads(raw)
            except json.JSONDecodeError:
                return e.code, {"raw": raw[:400]}
        except Exception as e:                        # network / proxy failure
            return -1, {"error": f"{type(e).__name__}: {e}"}


def status_line(label: str, code, data: dict) -> bool:
    ok = code in (200, 201, 204, "DRY-RUN")
    mark = "OK  " if ok else "FAIL"
    msg = data.get("message") or data.get("error") or ""
    if isinstance(msg, str) and msg:
        msg = " | " + msg[:160]
    print(f"  [{mark}] {label}: HTTP {code}{msg}")
    if not ok:
        if code == 403:
            print("         -> token lacks the required fine-grained permission")
            print("            (Administration: write / Workflows: read and write)")
        elif code == -1:
            print("         -> network/proxy problem; check HTTPS_PROXY settings")
    return ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--token", default=os.environ.get("GITHUB_TOKEN"),
                    help="GitHub token (default: $GITHUB_TOKEN)")
    ap.add_argument("--repo-root", default=None,
                    help="path to the CERPS checkout (default: parent of tools/)")
    ap.add_argument("--dry-run", action="store_true",
                    help="only inspect, do not write anything")
    ap.add_argument("--skip-protection", action="store_true",
                    help="skip classic branch protection on main")
    args = ap.parse_args()

    if not args.token:
        print("ERROR: no token. Set GITHUB_TOKEN or pass --token.", file=sys.stderr)
        return 2

    root = Path(args.repo_root) if args.repo_root else Path(__file__).resolve().parent.parent
    ci = root / "docs" / "ci"
    assets = {
        "ruleset": ci / "main-only-branch-policy.json",
        "tests": ci / "tests.yml",
        "enforce": ci / "enforce-single-branch.yml",
    }
    missing = [str(p) for p in assets.values() if not p.is_file()]
    if missing:
        print("ERROR: missing asset(s):", ", ".join(missing), file=sys.stderr)
        return 2

    c = Client(args.token, args.dry_run)
    print(f"CERPS single-branch policy installer  [{'DRY RUN' if args.dry_run else 'APPLY'}]")
    print(f"repository: {OWNER}/{REPO}\n")

    code, repo = c.call("GET", "")
    if not status_line("repository reachable", code, repo):
        return 1
    print(f"  default branch: {repo.get('default_branch')}, admin={repo.get('permissions', {}).get('admin')}")

    results = {}

    # --- 1. ruleset -------------------------------------------------------
    print("\n[1/4] Repository ruleset")
    spec = json.loads(assets["ruleset"].read_text(encoding="utf-8"))
    code, existing = c.call("GET", "/rulesets")
    names = [r.get("name") for r in existing] if isinstance(existing, list) else []
    if spec["name"] in names:
        print(f"  [SKIP] ruleset '{spec['name']}' already exists")
        results["ruleset"] = "already present"
    else:
        code, data = c.call("POST", "/rulesets", spec)
        results["ruleset"] = status_line("create ruleset", code, data)

    # --- 2/3. workflow files ---------------------------------------------
    for i, (key, dest, message) in enumerate([
        ("tests", ".github/workflows/tests.yml",
         "ci: install the pytest and standalone-harness workflow"),
        ("enforce", ".github/workflows/enforce-single-branch.yml",
         "ci: enforce the single-branch policy"),
    ], start=2):
        print(f"\n[{i}/4] {dest}")
        content = assets[key].read_text(encoding="utf-8")
        b64 = base64.b64encode(content.encode("utf-8")).decode("ascii")
        code, cur = c.call("GET", "/contents/" + dest)
        if code == 200 and isinstance(cur, dict):
            if cur.get("content", "").replace("\n", "") == b64:
                print("  [SKIP] already installed and byte-identical")
                results[key] = "already present"
                continue
            sha = cur.get("sha")
        else:
            sha = None
        body = {"message": message, "content": b64, "branch": "main",
                "author": AUTHOR, "committer": AUTHOR}
        if sha:
            body["sha"] = sha
        code, data = c.call("PUT", "/contents/" + dest, body)
        results[key] = status_line("install " + dest, code, data)

    # --- 4. classic protection -------------------------------------------
    print("\n[4/4] Classic branch protection on main")
    if args.skip_protection:
        print("  [SKIP] --skip-protection given")
        results["protection"] = "skipped"
    else:
        prot = {
            "required_status_checks": None,
            "enforce_admins": False,
            "required_pull_request_reviews": None,
            "restrictions": None,
            "allow_force_pushes": False,
            "allow_deletions": False,
        }
        code, data = c.call("PUT", "/branches/main/protection", prot)
        results["protection"] = status_line("protect main", code, data)

    # --- verification -----------------------------------------------------
    print("\nVerification")
    code, branches = c.call("GET", "/branches?per_page=100")
    if code == 200 and isinstance(branches, list):
        print("  branches:", [b["name"] for b in branches])
    code, rules = c.call("GET", "/rulesets")
    if code == 200 and isinstance(rules, list):
        print("  rulesets:", [(r.get("name"), r.get("enforcement")) for r in rules])

    print("\nSummary:", json.dumps(results, ensure_ascii=False))
    if args.dry_run:
        print("\nDRY RUN: nothing was written. The lines above show what WOULD")
        print("be attempted; re-run without --dry-run to apply for real.")
        return 0
    failed = [k for k, v in results.items() if v is False]
    if failed:
        print("NOT FULLY APPLIED:", ", ".join(failed))
        print("Use a token with Administration: write + Workflows: read and write,")
        print("or apply the ruleset JSON through Settings -> Rules -> Rulesets.")
        return 1
    print("Single-branch policy is now enforced server-side.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
