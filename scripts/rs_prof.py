#!/usr/bin/env python3
"""Per-function sample counts from a SCANTK_RS_PROF file (rust/hc/src/prof.rs): rs_prof.py FILE [N]
[--callers REGEX]: with --callers, for the samples whose function matches REGEX (e.g. 'malloc|free'),
the first caller in this executable (stack scan; allocator and collection internals skipped).
Each sample is one millisecond of process CPU time on whichever thread ran. Addresses in mapped files are
resolved with addr2line -f (symbols, no debug info needed); anonymous memory (JIT-compiled Java, stubs)
is grouped as [anon]."""
import bisect, collections, re, subprocess, sys

SKIP = re.compile(r"alloc..raw_vec|RawVec|hashbrown|__rust_|__rdl_|alloc..alloc|drop_in_place|core..ptr|"
                  r"alloc..vec..Vec|spec_from|to_vec|clone|Clone|extend|Extend|reserve|finish_grow|grow_one|"
                  r"alloc..slice|IntoIter|from_iter|FromIterator|collect|core..iter")

def file_to_vaddr(name):
    """A function mapping a file offset to the ELF virtual address (LOAD segments; PIE text often has
    p_vaddr != p_offset)."""
    segs = []
    out = subprocess.run(["readelf", "-lW", name], capture_output=True, text=True).stdout
    for line in out.split("\n"):
        f = line.split()
        if f and f[0] == "LOAD":
            segs.append((int(f[1], 16), int(f[2], 16), int(f[4], 16)))
    def conv(off):
        for o, v, sz in segs:
            if o <= off < o + sz:
                return v + off - o
        return off
    return conv

def main():
    args = sys.argv[1:]
    callers_re = None
    if "--callers" in args:
        i = args.index("--callers")
        callers_re = re.compile(args[i + 1])
        del args[i:i + 2]
    path = args[0]
    top = int(args[1]) if len(args) > 1 else 60
    maps, ips, mode = [], [], None
    for line in open(path):
        line = line.rstrip("\n")
        if line in ("maps", "samples"):
            mode = line
            continue
        if mode == "maps":
            f = line.split(None, 5)
            lo, hi = (int(x, 16) for x in f[0].split("-"))
            if "x" not in f[1]:
                continue
            maps.append((lo, hi, int(f[2], 16), f[5] if len(f) > 5 else "[anon]"))
        elif mode == "samples" and line:
            ips.append([int(x, 16) for x in line.split()])
    maps.sort()
    starts = [m[0] for m in maps]
    def locate(ip):
        i = bisect.bisect_right(starts, ip) - 1
        if i >= 0 and maps[i][0] <= ip < maps[i][1]:
            lo, hi, off, name = maps[i]
            return (name if name.startswith("/") else "[anon]", ip - lo + off)
        return ("[unmapped]", 0)
    per_file = collections.defaultdict(collections.Counter)
    for st in ips:
        name, a = locate(st[0])
        per_file[name][a] += 1
        for c in st[1:]:
            name2, a2 = locate(c)
            per_file[name2][a2] += 0
    n = len(ips)
    funcs = collections.Counter()
    files = collections.Counter()
    sym = {}
    for name, c in per_file.items():
        files[name] += sum(c.values())
        if not name.startswith("/"):
            funcs[name] += sum(c.values())
            for a in c:
                sym[(name, a)] = name
            continue
        addrs = sorted(c)
        conv = file_to_vaddr(name)
        out = subprocess.run(["addr2line", "-f", "-C", "-e", name] + ["%x" % conv(a) for a in addrs],
                             capture_output=True, text=True).stdout.split("\n")
        short = name.rsplit("/", 1)[-1]
        for j, a in enumerate(addrs):
            fn = out[2 * j] if 2 * j < len(out) else "??"
            sym[(name, a)] = "%s %s" % (short, fn)
            if c[a]:
                funcs["%s %s" % (short, fn)] += c[a]
    if callers_re:
        by = collections.Counter()
        tot = 0
        for st in ips:
            if not callers_re.search(sym.get(locate(st[0]), "")):
                continue
            tot += 1
            who = "(none found)"
            for c in st[1:]:
                f = sym.get(locate(c), "??")
                if not SKIP.search(f):
                    who = f
                    break
            by[who] += 1
        print("== first callers of", callers_re.pattern, "(%d samples)" % tot)
        for k, v in by.most_common(top):
            print("%6.1f%% %8d  %s" % (100 * v / max(tot, 1), v, k[:160]))
        return
    print("samples (ms CPU)", n)
    print("== by file")
    for k, v in files.most_common(15):
        print("%6.1f%% %8d  %s" % (100 * v / n, v, k))
    print("== by function")
    for k, v in funcs.most_common(top):
        print("%6.1f%% %8d  %s" % (100 * v / n, v, k[:160]))

main()
