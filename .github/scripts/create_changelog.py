#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
create_changelog.py

Builds CHANGELOG.md from the bodies of the v* release-tag commits.

Usage:
    python create_changelog.py [output.md] [--from v4.0.0]
    python create_changelog.py --tag v4.7.0      (print one release's notes)
"""

import subprocess
import sys


# ==============================================================================
# Git access
# ==============================================================================
def git(*args):
    result = subprocess.run(
        ["git", *args],
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    return result.stdout


# ==============================================================================
# Entry collection
# ==============================================================================
def collect_releases(oldest):
    tags = git(
        "-c", "versionsort.suffix=-",
        "tag", "--list", "v*", "--sort=-v:refname",
    ).split()
    releases = []
    for tag in tags:
        ref = f"{tag}^{{commit}}"
        date = git("log", "-1", "--format=%ad", "--date=short", ref).strip()
        body = git("log", "-1", "--format=%b", ref).strip()
        if not body:
            body = "- " + git("log", "-1", "--format=%s", ref).strip()
        elif not any(
            line.lstrip().startswith(("- ", "* "))
            for line in body.splitlines()
        ):
            body = "- " + body
        releases.append((tag, date, body))
        if oldest and tag == oldest:
            break
    return releases


# ==============================================================================
# Rendering
# ==============================================================================
def render(releases):
    lines = [
        "# Changelog",
        "",
    ]
    for tag, date, body in releases:
        lines.append(f"## {tag} - {date}")
        lines.append("")
        lines.append(body)
        lines.append("")
    return "\n".join(lines)


# ==============================================================================
# Entry point
# ==============================================================================
def main(argv):
    args = list(argv[1:])
    only_tag = None
    if "--tag" in args:
        index = args.index("--tag")
        if index + 1 >= len(args):
            raise SystemExit("--tag requires a tag name (e.g. --tag v4.7.0)")
        only_tag = args[index + 1]
        del args[index:index + 2]
    oldest = None
    if "--from" in args:
        index = args.index("--from")
        if index + 1 >= len(args):
            raise SystemExit("--from requires a tag name (e.g. --from v4.0.0)")
        oldest = args[index + 1]
        del args[index:index + 2]
    output = args[0] if args else "CHANGELOG.md"

    releases = collect_releases(oldest)
    if only_tag:
        for tag, date, body in releases:
            if tag == only_tag:
                print(body)
                return
        raise SystemExit(f"tag not found: {only_tag}")
    with open(output, "w", encoding="utf-8", newline="\n") as file:
        file.write(render(releases))
    print(f"Wrote {output} ({len(releases)} releases)")


if __name__ == "__main__":
    main(sys.argv)
