#!/usr/bin/env python3
"""Build a separate BPP sensitivity binary; never edit the source installation."""

import argparse
import difflib
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

COMMIT = "4c48d9d96e9b64a6fb5755d57fe845832daf9853"
STREE_SHA = "a31fa82516f7c4c2b48aeac2af0a4712b9c2b24f9ebe1a0c8160a6f3a6303af2"
CODE_DIGEST = "fe598e7cf855d9c881590ba3f7658a9b799821abca13aaed2ccd203b47942104"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--upstream-source", type=Path, required=True)
    parser.add_argument("--build-dir", type=Path, required=True)
    parser.add_argument("--makefile", default="Makefile")
    args = parser.parse_args()
    source = args.upstream_source.resolve()
    upstream_stree = source / "src/stree.c"
    if sha(upstream_stree) != STREE_SHA:
        raise RuntimeError("Source stree.c does not match the supported upstream commit")
    code_hashes = {p.name: sha(p) for p in sorted((source / "src").iterdir())
                   if p.suffix in (".c", ".h")}
    code_digest = hashlib.sha256(json.dumps(code_hashes, sort_keys=True).encode()).hexdigest()
    if code_digest != CODE_DIGEST:
        raise RuntimeError("Source C/header files do not match the supported upstream commit")
    build = args.build_dir.resolve()
    build.mkdir(parents=True, exist_ok=False)
    src = build / "src"
    src.mkdir()
    source_hashes = {}
    for path in sorted((source / "src").iterdir()):
        if path.suffix not in (".c", ".h") and not path.name.startswith("Makefile"):
            continue
        shutil.copyfile(path, src / path.name)
        source_hashes[path.name] = sha(path)
    original = upstream_stree.read_bytes()
    newline = b"\r\n" if b"\r\n" in original else b"\n"
    include_anchor = b'void stree_init(stree_t * stree,'
    call_anchor = b'  /* assign the tau step lengths; requires the taus set above and the \'dem\''
    if original.count(include_anchor) != 1 or original.count(call_anchor) != 1:
        raise RuntimeError("Initializer anchors are not unique")
    patched = original.replace(include_anchor, b'#include "shape_initializer.h"' + newline * 2 + include_anchor)
    patched = patched.replace(call_anchor, b'  shape_test_init(stree, fp_out);' + newline * 2 + call_anchor)
    (src / "stree.c").write_bytes(patched)
    header = Path(__file__).with_name("shape_initializer.h")
    shutil.copyfile(header, src / header.name)
    diff = "".join(difflib.unified_diff(
        original.decode().splitlines(keepends=True),
        patched.decode().splitlines(keepends=True),
        fromfile="a/src/stree.c", tofile="b/src/stree.c",
    ))
    (build / "initializer.diff").write_text(diff)
    with (build / "build.log").open("x") as log:
        subprocess.run(["make", "-f", args.makefile, "-j", "4"], cwd=src,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    manifest = {
        "purpose": "isolated full-parameter initialization sensitivity tests",
        "upstream_commit": COMMIT,
        "source": str(source), "source_hashes": source_hashes,
        "header_sha256": sha(header), "patched_stree_sha256": sha(src / "stree.c"),
        "binary": str(src / "bpp"), "binary_sha256": sha(src / "bpp"),
        "activation": "BPP_SHAPE_INIT_FILE=/absolute/path/to/initialization.txt",
        "upstream_source_unchanged": True,
    }
    (build / "build_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
