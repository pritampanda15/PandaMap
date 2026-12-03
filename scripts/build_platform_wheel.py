#!/usr/bin/env python3
"""
Build a platform-specific PandaMap wheel bundling the compiled zero-dependency
Rust ``pandamap-engine`` executable under ``pandamap/bin/``.

Usage
-----
    python scripts/build_platform_wheel.py \
        --rust-target aarch64-apple-darwin \
        --platform-tag macosx_11_0_arm64 \
        --outdir dist
"""
import argparse
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUST_MANIFEST = os.path.join(REPO_ROOT, "rust", "pandamap-engine", "Cargo.toml")
STAGE_DIR = os.path.join(REPO_ROOT, "src", "pandamap", "bin")


def compile_rust_binary(rust_target):
    is_win = "windows" in rust_target
    exe_name = "pandamap-engine.exe" if is_win else "pandamap-engine"

    env = os.environ.copy()
    if "windows-msvc" in rust_target:
        existing = env.get("RUSTFLAGS", "").strip()
        env["RUSTFLAGS"] = (existing + " -C target-feature=+crt-static").strip()
    elif rust_target == "aarch64-apple-darwin":
        env.setdefault("MACOSX_DEPLOYMENT_TARGET", "11.0")
    elif rust_target == "x86_64-apple-darwin":
        env.setdefault("MACOSX_DEPLOYMENT_TARGET", "10.12")

    cmd = [
        "cargo", "build", "--release",
        "--manifest-path", RUST_MANIFEST,
        "--target", rust_target,
    ]
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, env=env)

    bin_path = os.path.join(
        REPO_ROOT, "rust", "pandamap-engine", "target", rust_target, "release", exe_name
    )
    if not os.path.isfile(bin_path):
        raise FileNotFoundError(f"Expected compiled binary not found: {bin_path}")
    return bin_path, exe_name


def build_raw_wheel(raw_outdir):
    """Build a wheel into raw_outdir using `build` if installed, else setuptools.build_meta."""
    try:
        import build  # noqa: F401
        cmd = [sys.executable, "-m", "build", "--wheel", "--outdir", raw_outdir, REPO_ROOT]
        print("+", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)
    except ImportError:
        from setuptools import build_meta
        prev = os.getcwd()
        os.chdir(REPO_ROOT)
        try:
            whl_name = build_meta.build_wheel(raw_outdir)
            print(f"+ built {whl_name} via setuptools.build_meta", flush=True)
        finally:
            os.chdir(prev)

    whls = [os.path.join(raw_outdir, f) for f in os.listdir(raw_outdir) if f.endswith(".whl")]
    if len(whls) != 1:
        raise RuntimeError(f"Expected exactly 1 wheel in {raw_outdir}, found: {whls}")
    return whls[0]


def retag_wheel(raw_whl, platform_tag, outdir):
    """Retag wheel to py3-none-<platform_tag> using `wheel tags` and move into outdir."""
    cmd = [
        sys.executable, "-m", "wheel", "tags",
        "--platform-tag", platform_tag,
        "--remove",
        raw_whl,
    ]
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)

    raw_dir = os.path.dirname(raw_whl)
    retagged = [os.path.join(raw_dir, f) for f in os.listdir(raw_dir) if f.endswith(".whl")]
    if len(retagged) != 1:
        raise RuntimeError(f"Expected 1 retagged wheel in {raw_dir}, found: {retagged}")

    os.makedirs(outdir, exist_ok=True)
    final_path = os.path.join(outdir, os.path.basename(retagged[0]))
    shutil.move(retagged[0], final_path)
    return final_path


def verify_wheel(whl_path, exe_name, platform_tag):
    expected_member = f"pandamap/bin/{exe_name}"
    with zipfile.ZipFile(whl_path, "r") as zf:
        names = zf.namelist()
        if expected_member not in names:
            raise AssertionError(
                f"Bundled binary '{expected_member}' missing from {whl_path}! Members: {names}"
            )
        info = zf.getinfo(expected_member)
        if info.file_size < 100_000:
            raise AssertionError(
                f"Bundled binary '{expected_member}' looks suspiciously small ({info.file_size} bytes)"
            )
        wheel_meta_name = next((n for n in names if n.endswith(".dist-info/WHEEL")), None)
        if not wheel_meta_name:
            raise AssertionError(f"WHEEL metadata missing from {whl_path}")
        meta_text = zf.read(wheel_meta_name).decode("utf-8")
        expected_tag = f"Tag: py3-none-{platform_tag}"
        if expected_tag not in meta_text:
            raise AssertionError(f"Expected '{expected_tag}' in {wheel_meta_name}, got:\n{meta_text}")
    print(
        f"Verified {os.path.basename(whl_path)}: contains {expected_member} "
        f"({info.file_size / 1024:.0f} KB), {expected_tag}",
        flush=True,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rust-target", required=True, help="Rust target triple, e.g. x86_64-unknown-linux-musl")
    ap.add_argument("--platform-tag", required=True, help="PEP 427 platform tag, e.g. manylinux_2_17_x86_64")
    ap.add_argument("--outdir", default=os.path.join(REPO_ROOT, "dist"), help="Output directory for the wheel")
    ap.add_argument("--binary", default=None, help="Pre-compiled pandamap-engine binary path (skips cargo build)")
    args = ap.parse_args()

    if args.binary:
        bin_path = os.path.abspath(args.binary)
        exe_name = os.path.basename(bin_path)
    else:
        bin_path, exe_name = compile_rust_binary(args.rust_target)

    os.makedirs(STAGE_DIR, exist_ok=True)
    staged_bin = os.path.join(STAGE_DIR, exe_name)
    try:
        shutil.copy2(bin_path, staged_bin)
        if not exe_name.endswith(".exe"):
            st = os.stat(staged_bin).st_mode
            os.chmod(staged_bin, st | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

        with tempfile.TemporaryDirectory() as tmp:
            raw_whl = build_raw_wheel(tmp)
            final_whl = retag_wheel(raw_whl, args.platform_tag, os.path.abspath(args.outdir))
        verify_wheel(final_whl, exe_name, args.platform_tag)
    finally:
        if os.path.isdir(STAGE_DIR):
            shutil.rmtree(STAGE_DIR)
        # Clean setuptools build/ cache so subsequent platform builds never reuse stale files
        build_dir = os.path.join(REPO_ROOT, "build")
        if os.path.isdir(build_dir):
            shutil.rmtree(build_dir)


if __name__ == "__main__":
    main()
