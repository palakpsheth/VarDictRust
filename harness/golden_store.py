#!/usr/bin/env python3
"""Pinned golden baseline store for java/cpp oracle outputs (AGENTS.md §14, issue #31).

Usage (always via the shim: bash harness/golden_store.sh <verb> ...):
  oracle LABEL REF BAM[|BAM] BED OUT [SAMPLE [FLAGS...]]   run_oracle.sh argv + LABEL
  cpp    LABEL REF BAM[|BAM] BED OUT [SAMPLE [FLAGS...]]   run_cpp.sh   argv + LABEL
  raw    --kind java|cpp --label L --out F [--err-out F] [--input P]... -- CMD...
  verify [--quiet]            re-hash every live artifact against its manifest
  stats  [--run ID] [--min-hit R] [--json]
  list                        one line per cell
  tombstone KEY REASON        retire a cell (append-only; the next run re-pins)

Hit = same oracle kind + pin + conda-env sha + wrapper sha + input sha256s + argv (+ AF_THR,
LC_ALL, LANG, CPP_CHUNK): the pinned output, its recorded stderr and its `time -v` file are
replayed and no engine runs. A `time -v` file is only replayed on the host that measured it
(AGENTS.md §14). Miss = run live, pin on exit 0 (never when the output is empty/implausible,
an input changed during the run, or the store cannot be written — the run result still stands).
Env: GOLDEN_STORE_DIR (default scratch/golden-store), GOLDEN_MODE=auto|regen|off,
GOLDEN_TIME_OUT=<file>, GOLDEN_RUN_ID, GOLDEN_REHASH=1, GOLDEN_ORACLE_CMD / GOLDEN_CPP_CMD
(test seams; folded into the key). Python stdlib only.
"""
import contextlib
import datetime
import gzip
import hashlib
import json
import os
import pathlib
import platform
import re
import shlex
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import time
import zlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCHEMA = 2
GZ_MIN_BYTES = 1_000_000
TIME_BIN = "/usr/bin/time"
LOCK_STALE_S = 600
TMP_GC_S = 86400
ENV_KEYS = {"java": ("AF_THR", "LC_ALL", "LANG"), "cpp": ("AF_THR", "CPP_CHUNK", "LC_ALL", "LANG")}
EVENTS_LIVE = ("MISS", "CORRUPT", "REGEN", "FAIL", "REFUSED", "UNSTABLE", "PINFAIL")
_LEAF_RE = re.compile(r"^[A-Za-z0-9._-]+$")
_SAFE_ABS_PATH_RE = re.compile(r"^(?:/|[A-Za-z]:[\\/])[^\x00-\x1f\x7f]+$")
_CONTAINER_IMAGE_RE = re.compile(
    r"^(?:[A-Za-z0-9](?:[A-Za-z0-9.-]{0,126}[A-Za-z0-9])?(?::[0-9]{1,5})?/)?"
    r"[A-Za-z0-9](?:[A-Za-z0-9._-]{0,127})?"
    r"(?:/[A-Za-z0-9](?:[A-Za-z0-9._-]{0,127})?)*"
    r"(?::[A-Za-z0-9_][A-Za-z0-9._-]{0,127})?"
    r"(?:@sha256:[0-9a-f]{64})?$"
)
_FORBIDDEN_ROOTS = ("/etc", "/proc", "/sys", "/boot", "/bin", "/sbin", "/usr/bin", "/usr/sbin")


def _validate_leaf(name, label="name"):
    if not isinstance(name, str) or not name or name in (".", "..") or "\x00" in name:
        raise ValueError(f"golden_store: invalid {label}: {name!r}")
    m = _LEAF_RE.fullmatch(name)
    if not m:
        raise ValueError(f"golden_store: invalid {label}: {name!r}")
    return m.group(0)


def _validate_container_image(raw):
    if not isinstance(raw, str) or not raw or len(raw) > 512 or ".." in raw or "\x00" in raw:
        raise ValueError(f"golden_store: invalid ORACLE_CONTAINER_IMAGE: {raw!r}")
    m = _CONTAINER_IMAGE_RE.fullmatch(raw)
    if not m:
        raise ValueError(f"golden_store: invalid ORACLE_CONTAINER_IMAGE: {raw!r}")
    return m.group(0)


def _is_forbidden_path(real_path):
    for forbidden in _FORBIDDEN_ROOTS:
        for root in (forbidden, os.path.realpath(forbidden)):
            root_clean = root.rstrip(os.path.sep)
            if root_clean and (
                real_path == root_clean
                or real_path.startswith(root_clean + os.path.sep)
            ):
                return True
    return False


def _sanitize_path(raw, label="path", allow_dir=True):
    raw_str = os.fspath(raw)
    if (
        not isinstance(raw_str, str)
        or not raw_str
        or any(ord(ch) < 32 or ord(ch) == 127 for ch in raw_str)
    ):
        raise ValueError(f"golden_store: invalid {label}: {raw!r}")
    real = os.path.realpath(raw_str)
    parent_real = os.path.realpath(os.path.dirname(real))
    if not parent_real or os.path.commonpath([parent_real, real]) != parent_real:
        raise ValueError(f"golden_store: invalid {label}: {raw!r}")
    if real == parent_real or ".." in pathlib.PurePath(real).parts:
        raise ValueError(f"golden_store: root or traversal path rejected for {label}: {real!r}")
    if _is_forbidden_path(real):
        raise ValueError(f"golden_store: forbidden system path for {label}: {real!r}")
    m = _SAFE_ABS_PATH_RE.fullmatch(real)
    if not m:
        raise ValueError(f"golden_store: unsafe characters in {label}: {real!r}")
    clean = m.group(0)
    if not allow_dir and os.path.isdir(clean):
        raise ValueError(f"golden_store: {label} must not be a directory: {clean!r}")
    return pathlib.Path(clean)


def _safe_child(base, *parts):
    base_real = os.path.realpath(os.fspath(base))
    cleaned = [_validate_leaf(str(p), "path component") for p in parts]
    lexical = os.path.normpath(os.path.join(base_real, *cleaned))
    candidate = os.path.realpath(lexical)
    try:
        in_base = (
            os.path.commonpath([base_real, lexical]) == base_real
            and os.path.commonpath([base_real, candidate]) == base_real
        )
    except ValueError:
        in_base = False
    if not in_base or lexical == base_real or candidate == base_real:
        raise ValueError(f"golden_store: path escapes base {base_real}: {parts!r}")
    m = _SAFE_ABS_PATH_RE.fullmatch(lexical)
    if not m:
        raise ValueError(f"golden_store: unsafe child path: {lexical!r}")
    return pathlib.Path(m.group(0))


def store_dir():
    env = os.environ.get("GOLDEN_STORE_DIR")
    if env:
        return _sanitize_path(env, "GOLDEN_STORE_DIR", allow_dir=True)
    local = ROOT / "scratch" / "golden-store"
    if local.is_dir():
        return local
    try:
        out = subprocess.check_output(
            ["git", "-C", str(ROOT), "rev-parse", "--path-format=absolute", "--git-common-dir"],
            stderr=subprocess.DEVNULL, text=True,
        ).strip()
        common_store = pathlib.Path(out).parent / "scratch" / "golden-store"
        if common_store.is_dir():
            return common_store
    except Exception:
        pass
    return local


def mode():
    m = os.environ.get("GOLDEN_MODE", "auto")
    if m not in ("auto", "regen", "off"):
        sys.exit(f"golden_store: GOLDEN_MODE must be auto|regen|off, got {m!r}")
    return m


def now_utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def atomic_write(path, data):
    target = _sanitize_path(path, "write target", allow_dir=False)
    target_real = os.fspath(target)
    parent_real = os.path.dirname(target_real)
    _validate_leaf(os.path.basename(target_real), "filename")
    if os.path.commonpath([parent_real, target_real]) != parent_real or target_real == parent_real:
        raise ValueError(f"golden_store: write target escapes parent: {path!r}")
    os.makedirs(parent_real, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=parent_real, prefix=".tmp-")
    tmp_real = os.path.realpath(tmp)
    if os.path.commonpath([parent_real, tmp_real]) != parent_real:
        os.close(fd)
        raise ValueError(f"golden_store: temp file escaped directory: {tmp_real!r}")
    with os.fdopen(fd, "wb") as f:
        f.write(data)
    os.replace(tmp_real, target_real)


# --- input identity -------------------------------------------------------------

def _hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@contextlib.contextmanager
def _store_lock():
    d = store_dir()
    d.mkdir(parents=True, exist_ok=True)
    lock = _safe_child(d, ".shacache.lock")
    deadline = time.time() + LOCK_STALE_S
    while True:
        try:
            os.mkdir(lock)
            break
        except FileExistsError:
            if lock.is_symlink():
                raise ValueError(f"golden_store: refusing symlink lock: {lock}")
            try:
                if time.time() - lock.stat().st_mtime > LOCK_STALE_S:
                    shutil.rmtree(lock, ignore_errors=True)
                    continue
            except OSError:
                continue
            if time.time() > deadline:
                break
            time.sleep(0.01)
    try:
        yield
    finally:
        shutil.rmtree(lock, ignore_errors=True)


def sha256_file(path):
    """sha256 of a file, cached by (resolved path, size, mtime_ns, ctime_ns); GOLDEN_REHASH=1 skips the cache."""
    p = pathlib.Path(path)
    if not p.is_file():
        sys.exit(f"golden_store: input not found: {path}")
    p = p.resolve()
    if p.name.startswith("tmp.") and str(p).startswith("/tmp/"):
        return _hash(p)
    st = p.stat()
    cache = _safe_child(store_dir(), ".shacache.json")
    k = f"{p}|{st.st_size}|{st.st_mtime_ns}|{st.st_ctime_ns}"
    if os.environ.get("GOLDEN_REHASH") != "1":
        try:
            data = json.loads(cache.read_text())
            if k in data:
                return data[k]
        except (OSError, ValueError):
            pass
    digest = _hash(p)
    with _store_lock():
        try:
            data = json.loads(cache.read_text())
        except (OSError, ValueError):
            data = {}
        data[k] = digest
        if len(data) > 5000:  # temp BEDs add an entry per run: drop entries whose file is gone
            data = {kk: v for kk, v in data.items() if os.path.exists(kk.split("|")[0])}
        atomic_write(cache, json.dumps(data, sort_keys=True).encode())
    return digest


def oracle_pin(kind):
    name = {"java": "vardict-java", "cpp": "vardictcpp"}[kind]
    for line in (ROOT / "benchmarks" / "env" / "vardict-oracle.yml").read_text().splitlines():
        s = line.strip()
        if s.startswith("- " + name + "="):
            return s[2:]
    sys.exit(f"golden_store: {name} pin not found in benchmarks/env/vardict-oracle.yml")


def normalise_argv(args, inputs):
    """Replace every input path inside argv with @IN<i> so checkouts/worktrees share cells."""
    order = sorted(enumerate(map(str, inputs)), key=lambda t: -len(t[1]))
    out = []
    for a in args:
        for i, p in order:
            a = a.replace(p, f"@IN{i}")
        out.append(a)
    return out


def _host_platform(host_platform=None):
    if host_platform is not None:
        return host_platform
    u = os.uname()
    return f"{u.sysname}-{u.machine}"


def cell_key(kind, inputs, args, wrapper="-", literal=(), host_platform=None):
    """Key = sha256 of everything that can change the oracle's output.

    `literal` inputs are hashed but their path string stays in argv: VarDict embeds the -G path
    verbatim in `##reference=` and compare_vcf.py does not exempt it, so a different spelling of
    the same FASTA must be a different cell. The thread count (-th) is deliberately kept: a time
    file measured at one -th must not be replayed into a run at another.
    On Linux-x86_64, `platform` is omitted from `ident` so existing 16-hex SHA-256 cell IDs stay
    unchanged; non-Linux-x86_64 hosts append `platform` so they never collide with or poison
    Linux-x86_64 cells."""
    lit = {str(p) for p in literal}
    subst = [p for p in inputs if str(p) not in lit]
    ident = {
        "schema": SCHEMA,
        "kind": kind,
        "pin": oracle_pin(kind),
        "env_pin": sha256_file(ROOT / "benchmarks" / "env" / "vardict-oracle.yml"),
        "wrapper": wrapper,
        "inputs": [sha256_file(p) for p in inputs],
        "argv": normalise_argv(list(args), subst),
        "env": {k: os.environ.get(k, "") for k in ENV_KEYS[kind]},
    }
    plat = _host_platform(host_platform)
    if plat != "Linux-x86_64":
        ident["platform"] = plat
        if kind == "java" and os.environ.get("ORACLE_CONTAINER") == "1":
            ident["container_image"] = _validate_container_image(
                os.environ.get("ORACLE_CONTAINER_IMAGE", "vardict-oracle:linux-amd64")
            )
    blob = json.dumps(ident, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(blob).hexdigest()[:16], ident


compute_cell_id = cell_key


def _sigs(inputs):
    out = []
    for p in inputs:
        st = os.stat(p)
        out.append((st.st_size, st.st_mtime_ns, st.st_ctime_ns))
    return out


# --- manifest + artifacts ---------------------------------------------------------

def cell_dir(key):
    safe_key = _validate_leaf(str(key), "cell key")
    return _safe_child(store_dir(), "cells", safe_key)


@contextlib.contextmanager
def _cell_lock(key):
    """mkdir-based lock (atomic, stdlib, portable); a lock older than LOCK_STALE_S is a dead holder."""
    d = cell_dir(key)
    d.mkdir(parents=True, exist_ok=True)
    lock = _safe_child(d, ".lock")
    deadline = time.time() + LOCK_STALE_S
    while True:
        try:
            os.mkdir(lock)
            break
        except FileExistsError:
            if lock.is_symlink():
                raise ValueError(f"golden_store: refusing symlink lock: {lock}")
            try:
                if time.time() - lock.stat().st_mtime > LOCK_STALE_S:
                    shutil.rmtree(lock, ignore_errors=True)
                    continue
            except OSError:
                continue
            if time.time() > deadline:
                sys.exit(f"golden_store: timed out waiting for the lock on cell {key}")
            time.sleep(0.05)
    try:
        yield
    finally:
        shutil.rmtree(lock, ignore_errors=True)


def load_manifest(key):
    p = _safe_child(cell_dir(key), "manifest.json")
    if not p.exists():
        return {"key": key, "entries": []}
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        sys.exit(f"golden_store: manifest of cell {key} is corrupt ({p}); inspect it, then tombstone or delete the cell")


def live_entry(key):
    """(index, entry) of the newest entry, or None when absent or tombstoned (append-only log)."""
    entries = load_manifest(key)["entries"]
    if not entries or entries[-1].get("tombstone"):
        return None
    return len(entries) - 1, entries[-1]


_REAL_UNAME = (os.uname().sysname, os.uname().machine)
_R_LONGDOUBLE_CACHE = {}


def _r_sizeof_longdouble(sysname, machine):
    is_real_host = (sysname, machine) == _REAL_UNAME
    has_test_seam = bool(os.environ.get("GOLDEN_ORACLE_CMD") or os.environ.get("GOLDEN_CPP_CMD"))
    conda = shutil.which("conda") if (is_real_host and not has_test_seam) else None
    rscript = shutil.which("Rscript") if is_real_host else None
    container = os.environ.get("ORACLE_CONTAINER") == "1"
    image = (
        _validate_container_image(
            os.environ.get("ORACLE_CONTAINER_IMAGE", "vardict-oracle:linux-amd64")
        )
        if container
        else ""
    )
    key = (sysname, machine, conda, rscript, container, image)
    if key in _R_LONGDOUBLE_CACHE:
        return _R_LONGDOUBLE_CACHE[key]
    val = None
    if is_real_host:
        cmds = []
        if container and (sysname, machine) != ("Linux", "x86_64") and shutil.which("docker"):
            m_img = _CONTAINER_IMAGE_RE.fullmatch(image)
            if m_img and ".." not in image:
                cmds.append([
                    "docker", "run", "--rm", "--platform", "linux/amd64",
                    m_img.group(0), "Rscript", "-e", "cat(.Machine$sizeof.longdouble)",
                ])
        if conda and os.environ.get("CONDA_DEFAULT_ENV") != "vardict-oracle":
            cmds.append([conda, "run", "--no-capture-output", "-n", "vardict-oracle", "Rscript", "-e", "cat(.Machine$sizeof.longdouble)"])
        if rscript:
            cmds.append([rscript, "-e", "cat(.Machine$sizeof.longdouble)"])
        for cmd in cmds:
            try:
                out = subprocess.check_output(
                    cmd, stderr=subprocess.DEVNULL, text=True, timeout=5, shell=False
                ).strip()
                val = int(out.splitlines()[-1].strip())
                break
            except Exception:
                val = None
    if val is None:
        if sysname == "Linux" and machine == "x86_64":
            val = 16
        elif machine in ("arm64", "aarch64"):
            val = 8
        else:
            val = "unknown"
    _R_LONGDOUBLE_CACHE[key] = val
    return val


def host_info(include_r=True):
    cpu = "unknown"
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    cpu = line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    uname = os.uname()
    info = {
        "cpu": cpu,
        "nproc": os.cpu_count(),
        "kernel": platform.release(),
        "os": uname.sysname,
        "machine": uname.machine,
    }
    if include_r:
        info["r_sizeof_longdouble"] = _r_sizeof_longdouble(uname.sysname, uname.machine)
    return info


def _host_matches(recorded):
    cur = host_info(include_r=False)
    return recorded.get("cpu") == cur["cpu"] and recorded.get("nproc") == cur["nproc"]


def _store_file(src, dest_dir, name):
    raw = pathlib.Path(src).stat().st_size
    sha = _hash(src)
    gz = raw >= GZ_MIN_BYTES
    fname = _validate_leaf(name + (".gz" if gz else ""), "artifact filename")
    dest_path = _safe_child(dest_dir, fname)
    with open(src, "rb") as fi, open(dest_path, "wb") as fo:
        if gz:
            with gzip.GzipFile(filename="", mode="wb", fileobj=fo, mtime=0) as z:
                shutil.copyfileobj(fi, z, 1 << 20)
        else:
            shutil.copyfileobj(fi, fo, 1 << 20)
    return {"file": fname, "sha256": sha, "bytes": raw, "gz": gz}


def _restore_file(entry_dir, rec, dest=None):
    """Stream an artifact (decompressing), optionally writing it to dest; True iff sha256 matches."""
    h = hashlib.sha256()
    opener = gzip.open if rec["gz"] else open
    fo = None
    try:
        art_path = _safe_child(entry_dir, _validate_leaf(rec["file"], "artifact filename"))
        if dest is not None:
            dest = pathlib.Path(dest)
            dest.parent.mkdir(parents=True, exist_ok=True)
            fo = open(dest, "wb")
        with opener(art_path, "rb") as fi:
            for chunk in iter(lambda: fi.read(1 << 20), b""):
                h.update(chunk)
                if fo:
                    fo.write(chunk)
    except (OSError, EOFError, zlib.error, ValueError):
        return False
    finally:
        if fo:
            fo.close()
    return h.hexdigest() == rec["sha256"]


def put(key, ident, label, kind, files, time_file, rc=0):
    with _cell_lock(key):
        d = cell_dir(key)
        m = load_manifest(key)
        n = len(m["entries"])
        tmp = _safe_child(d, f".tmp-{os.getpid()}")
        entry_dst = _safe_child(d, str(n))
        if tmp.is_symlink() or entry_dst.is_symlink():
            raise ValueError(f"golden_store: refusing symlink destination in cell {key}")
        shutil.rmtree(tmp, ignore_errors=True)
        tmp.mkdir(parents=True)
        try:
            arts = {role: _store_file(path, tmp, role) for role, path in files.items()}
            if time_file and pathlib.Path(time_file).is_file() and os.path.getsize(time_file) > 0:
                arts["time"] = _store_file(time_file, tmp, "time")
            shutil.rmtree(entry_dst, ignore_errors=True)
            os.replace(tmp, entry_dst)
        except BaseException:
            shutil.rmtree(tmp, ignore_errors=True)
            raise
        entry = {
            "schema": SCHEMA, "label": label, "kind": kind,
            "pin": ident["pin"], "env_pin": ident["env_pin"], "wrapper": ident["wrapper"],
            "inputs": ident["inputs"], "argv": ident["argv"], "env": ident["env"],
            "artifacts": arts, "host": host_info(), "date_utc": now_utc(),
        }
        if rc != 0:
            entry["rc"] = rc
        m["entries"].append(entry)
        m["key"] = key
        atomic_write(_safe_child(d, "manifest.json"), json.dumps(m, indent=1, sort_keys=True).encode())
        d_real = os.path.realpath(os.fspath(d))
        for t in d.glob(".tmp-*"):  # leftovers of killed runs
            try:
                if t.is_symlink():
                    continue
                t_leaf = _validate_leaf(t.name, "temp dir")
                t_lex = os.path.normpath(os.path.join(d_real, t_leaf))
                t_real = os.path.realpath(t_lex)
                if (
                    os.path.commonpath([d_real, t_lex]) != d_real
                    or os.path.commonpath([d_real, t_real]) != d_real
                    or t_lex == d_real
                    or t_real == d_real
                ):
                    continue
                m_t = _SAFE_ABS_PATH_RE.fullmatch(t_lex)
                if not m_t:
                    continue
                t_clean = m_t.group(0)
                st = os.lstat(t_clean)
                if not stat.S_ISDIR(st.st_mode):
                    continue
                if time.time() - st.st_mtime > TMP_GC_S:
                    shutil.rmtree(t_clean, ignore_errors=True)
            except (OSError, ValueError):
                pass


def log_event(event, kind, key, label):
    sd = store_dir()
    sd.mkdir(parents=True, exist_ok=True)
    fields = [now_utc(), os.environ.get("GOLDEN_RUN_ID", "-"), event, kind, key, label or "-"]
    log_path = _safe_child(sd, "stats.log")
    with open(log_path, "a") as f:
        f.write("\t".join(fields) + "\n")


# --- run-or-replay core -------------------------------------------------------------

def _tmp(prefix):
    f = tempfile.NamedTemporaryFile(delete=False, prefix=prefix)
    f.close()
    return f.name


def _stream(path, dest):
    with open(path, "rb") as f:
        shutil.copyfileobj(f, dest)


def _on_term(signum, frame):
    raise SystemExit(143)


def _kill_group(proc):
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(proc.pid, sig)
        except ProcessLookupError:
            return
        try:
            proc.wait(timeout=10)
            return
        except subprocess.TimeoutExpired:
            continue


def _run_live(cmd, stdout_path, err_path, time_path):
    full = ([TIME_BIN, "-v", "-o", time_path] if os.path.exists(TIME_BIN) else []) + list(cmd)
    so = open(stdout_path, "wb") if stdout_path else None
    try:
        with open(err_path, "wb") as err:
            proc = subprocess.Popen(full, stdout=so, stderr=err, start_new_session=True)
            try:
                return proc.wait()
            except BaseException:  # SIGTERM (from `timeout`) / Ctrl-C: take the whole command group down
                _kill_group(proc)
                raise
    finally:
        if so:
            so.close()


def _replay(key, got, out, err_out, time_out):
    """'hit' | 'corrupt' | 'host' (a time file from another host is never replayed)."""
    idx, e = got
    ed = _safe_child(cell_dir(key), str(idx))
    arts = e["artifacts"]
    safe_time_out = _sanitize_path(time_out, "GOLDEN_TIME_OUT", allow_dir=False) if time_out else None
    if safe_time_out and "time" in arts and not _host_matches(e.get("host", {})):
        return "host"
    with tempfile.TemporaryDirectory() as td:
        td = pathlib.Path(td)
        if not _restore_file(ed, arts["out"], out):
            return "corrupt"
        if not _restore_file(ed, arts["err"], td / "err"):
            return "corrupt"
        if "time" in arts and not _restore_file(ed, arts["time"], td / "time"):
            return "corrupt"
        if err_out:
            shutil.copyfile(td / "err", err_out)
        else:
            _stream(td / "err", sys.stderr.buffer)
            sys.stderr.flush()
        if safe_time_out:
            if "time" in arts:
                shutil.copyfile(td / "time", safe_time_out)
            else:
                safe_time_out.unlink(missing_ok=True)
    return "hit"


def _plausible(kind, out, err_path, pin_cpp_exit=False):
    if os.path.getsize(out) == 0 and os.path.getsize(err_path) == 0:
        if kind == "cpp" and pin_cpp_exit and not str(out).endswith(".vcf"):
            return True, ""
        return False, "empty output and empty stderr"
    if kind == "java" and str(out).endswith(".vcf"):
        with open(out, "rb") as f:
            if b"#CHROM" not in f.read(1 << 22):
                return False, "java VCF without a #CHROM header line"
    return True, ""


def _is_deterministic_cpp_skip(err_path):
    try:
        txt = pathlib.Path(err_path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False
    markers = (
        "vardictcpp: unknown option",
        "vardictcpp: unrecognized option",
        "vardictcpp: unsupported",
        "vardictcpp: none of the requested chromosomes were found in the reference",
    )
    return any(m in txt for m in markers)


def _pin(m, kind, label, key, ident, out, ef, tf, rc, corrupt, sigs, inputs, pin_cpp_exit=False):
    if m == "off":
        return "OFF"
    if rc != 0:
        if not (kind == "cpp" and pin_cpp_exit and rc == 1 and _is_deterministic_cpp_skip(ef)):
            return "FAIL"
    if not pathlib.Path(out).is_file():
        print(f"golden_store: {label}: command exited {rc} but {out} is missing; not pinned", file=sys.stderr)
        return "FAIL"
    ok, why = _plausible(kind, out, ef, pin_cpp_exit=pin_cpp_exit)
    if not ok:
        print(f"golden_store: {label}: not pinned ({why})", file=sys.stderr)
        return "REFUSED"
    if _sigs(inputs) != sigs:
        print(f"golden_store: {label}: an input changed during the run; not pinned", file=sys.stderr)
        return "UNSTABLE"
    try:
        put(key, ident, label, kind, {"out": out, "err": ef}, tf, rc=rc)
    except OSError as e:
        print(f"golden_store: {label}: pin failed ({e}); the result of this run is NOT stored", file=sys.stderr)
        return "PINFAIL"
    return "REGEN" if m == "regen" else ("CORRUPT" if corrupt else "MISS")


def run_cached(kind, label, inputs, key_args, cmd, out, err_out=None, capture_stdout=False,
               wrapper="-", literal=(), pin_cpp_exit=False):
    m = mode()
    raw_time_out = os.environ.get("GOLDEN_TIME_OUT")
    time_out = _sanitize_path(raw_time_out, "GOLDEN_TIME_OUT", allow_dir=False) if raw_time_out else None
    if time_out and not os.path.exists(TIME_BIN):
        sys.exit(f"golden_store: GOLDEN_TIME_OUT needs {TIME_BIN}")
    key = ident = None
    corrupt = False
    if m != "off":
        key, ident = cell_key(kind, inputs, key_args, wrapper, literal)
    if m == "auto":
        got = live_entry(key)
        if got is not None:
            r = _replay(key, got, out, err_out, time_out)
            if r == "hit":
                log_event("HIT", kind, key, label)
                return got[1].get("rc", 0)
            corrupt = r == "corrupt"
    sigs = _sigs(inputs)
    ef, tf = _tmp("gs-err-"), _tmp("gs-time-")
    prev = signal.signal(signal.SIGTERM, _on_term)
    try:
        rc = _run_live(cmd, out if capture_stdout else None, ef, tf)
        if err_out:
            shutil.copyfile(ef, err_out)
        else:
            _stream(ef, sys.stderr.buffer)
            sys.stderr.flush()
        event = _pin(m, kind, label, key, ident, out, ef, tf, rc, corrupt, sigs, inputs, pin_cpp_exit=pin_cpp_exit)
        log_event(event, kind, key or "-", label)
    finally:
        signal.signal(signal.SIGTERM, prev)
        if time_out and os.path.exists(tf) and os.path.getsize(tf) > 0:
            shutil.copyfile(tf, time_out)  # also after a kill: the partial `time -v` is a diagnostic
        for p in (ef, tf):
            try:
                os.unlink(p)
            except OSError:
                pass
    return rc


def _split_dashdash(args):
    if "--" not in args:
        sys.exit("golden_store: missing '--' before the command")
    i = args.index("--")
    return args[:i], args[i + 1:]


def cmd_raw(args):
    opts, cmd = _split_dashdash(args)
    kind = label = out = err_out = None
    pin_cpp_exit = False
    inputs = []
    it = iter(opts)
    for o in it:
        if o == "--pin-cpp-exit":
            pin_cpp_exit = True
            continue
        v = next(it, None)
        if v is None:
            sys.exit(f"golden_store: {o} needs a value")
        if o == "--kind":
            kind = v
        elif o == "--label":
            label = v
        elif o == "--out":
            out = v
        elif o == "--err-out":
            err_out = v
        elif o == "--input":
            inputs.append(v)
        else:
            sys.exit(f"golden_store: unknown option {o}")
    if kind not in ("java", "cpp") or not out or not cmd:
        sys.exit("golden_store: raw needs --kind java|cpp, --out, and a command after --")
    return run_cached(kind, label, inputs, cmd, cmd, out, err_out, capture_stdout=True, pin_cpp_exit=pin_cpp_exit)


def cmd_verify(args):
    quiet = "--quiet" in args
    bad, n = [], 0
    cells_dir = _safe_child(store_dir(), "cells")
    for mf in sorted(cells_dir.glob("*/manifest.json")):
        key = mf.parent.name
        try:
            got = live_entry(key)
        except SystemExit as e:
            bad.append(str(e))
            continue
        if got is None:
            continue
        idx, e = got
        n += 1
        for role, rec in e["artifacts"].items():
            if not _restore_file(_safe_child(mf.parent, str(idx)), rec):
                bad.append(f"{key} ({e.get('label')}): artifact '{role}' fails its sha256")
    for line in bad:
        print(f"golden_store: CORRUPT {line}", file=sys.stderr)
    if not quiet or bad:
        print(f"golden-store verify: {n} cell(s) checked, {len(bad)} corrupt")
    return 1 if bad else 0


def cmd_stats(args):
    run = min_hit = None
    as_json = False
    it = iter(args)
    for o in it:
        if o == "--json":
            as_json = True
            continue
        v = next(it, None)
        if o == "--run" and v:
            run = v
        elif o == "--min-hit" and v:
            min_hit = float(v)
        else:
            sys.exit("golden_store: stats [--run ID] [--min-hit RATIO] [--json]")
    hit = live = 0
    events = []
    log = _safe_child(store_dir(), "stats.log")
    for line in (log.read_text().splitlines() if log.exists() else []):
        f = line.split("\t")
        if len(f) != 6 or (run and f[1] != run):
            continue
        if f[2] == "HIT":
            hit += 1
        elif f[2] in EVENTS_LIVE:
            live += 1
        else:
            continue
        events.append({"event": f[2], "kind": f[3], "key": f[4], "label": f[5]})
    total = hit + live
    ratio = hit / total if total else 0.0
    if as_json:
        print(json.dumps({"run": run, "hit": hit, "live": live, "events": events}, sort_keys=True))
    else:
        print(f"golden-store: {hit} hit / {live} live ({ratio:.1%} served from store)")
    return 1 if min_hit is not None and (total == 0 or ratio < min_hit) else 0


def cmd_list(args):
    cells_dir = _safe_child(store_dir(), "cells")
    for mf in sorted(cells_dir.glob("*/manifest.json")):
        m = load_manifest(mf.parent.name)
        last = m["entries"][-1] if m["entries"] else {}
        label = next((e.get("label") for e in reversed(m["entries"]) if e.get("label")), "-")
        kind = next((e.get("kind") for e in reversed(m["entries"]) if e.get("kind")), "-")
        status = "tombstoned" if last.get("tombstone") else "live"
        print(f"{m['key']}\t{kind}\t{label}\t{status}\t{len(m['entries'])}")
    return 0


def cmd_tombstone(args):
    if len(args) < 2:
        sys.exit("golden_store: tombstone KEY REASON")
    key, reason = _validate_leaf(args[0], "cell key"), " ".join(args[1:])
    mf = _safe_child(cell_dir(key), "manifest.json")
    if not mf.exists():
        print(f"golden_store: unknown cell key {key}", file=sys.stderr)
        return 1
    with _cell_lock(key):
        m = load_manifest(key)
        m["entries"].append({"tombstone": True, "reason": reason, "date_utc": now_utc()})
        atomic_write(mf, json.dumps(m, indent=1, sort_keys=True).encode())
    return 0


def _cmd_wrapper(kind, env_name, script, args):
    if len(args) < 5:
        sys.exit(f"golden_store: {kind} needs LABEL REF BAM BED OUT [SAMPLE [FLAGS...]]")
    label, ref, bam, bed, out, *rest = args
    fai = ref + ".fai"
    inputs = [ref] + ([fai] if os.path.isfile(fai) else []) + bam.split("|") + [bed]
    override = os.environ.get(env_name)
    base = shlex.split(override) if override else ["bash", str(ROOT / "harness" / script)]
    wrapper = "override:" + override if override else sha256_file(ROOT / "harness" / script)
    return run_cached(kind, label, inputs, [ref] + rest, base + [ref, bam, bed, out] + rest, out,
                      wrapper=wrapper, literal=[ref])


def cmd_oracle(args):
    return _cmd_wrapper("java", "GOLDEN_ORACLE_CMD", "run_oracle.sh", args)


def cmd_cpp(args):
    return _cmd_wrapper("cpp", "GOLDEN_CPP_CMD", "run_cpp.sh", args)


VERBS = {"raw": cmd_raw, "oracle": cmd_oracle, "cpp": cmd_cpp, "verify": cmd_verify,
         "stats": cmd_stats, "list": cmd_list, "tombstone": cmd_tombstone}


def main(argv):
    if len(argv) < 2 or argv[1] not in VERBS:
        sys.exit(__doc__)
    return VERBS[argv[1]](argv[2:])


if __name__ == "__main__":
    sys.exit(main(sys.argv))
