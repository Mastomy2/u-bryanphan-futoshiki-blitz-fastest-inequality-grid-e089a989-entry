import os
import sys

# Futoshiki solver: bitmask domains, queue-driven propagation of
# row/column singletons and inequality bounds, MRV branching.
# Bit v (value v+1) set in dom[i] means value v+1 is still possible.

PEERS = {}
UNITS = {}


def layout(n):
    got = PEERS.get(n)
    if got is not None:
        return got
    peers = []
    for r in range(n):
        for c in range(n):
            p = [r * n + cc for cc in range(n) if cc != c]
            p += [rr * n + c for rr in range(n) if rr != r]
            peers.append(p)
    units = []
    for r in range(n):
        units.append([r * n + c for c in range(n)])
    for c in range(n):
        units.append([r * n + c for r in range(n)])
    got = (peers, units)
    PEERS[n] = got
    return got


# BELOW[v]: values < v+1 ; ABOVE[v]: values > v+1  (v is 0-based value index)
BELOW = [(1 << v) - 1 for v in range(9)]
ABOVE = [0x1FF ^ ((1 << (v + 1)) - 1) for v in range(9)]


def propagate(dom, stack, peers, gt, lt):
    """Shrink domains to a fixed point. stack holds (cell, old_mask).
    Returns False on contradiction."""
    while stack:
        i, old = stack.pop()
        m = dom[i]
        if m == 0:
            return False
        if m & (m - 1) == 0 and old != m:
            # singleton: remove its value from row/column peers
            notm = ~m
            for j in peers[i]:
                mj = dom[j]
                if mj & m:
                    nj = mj & notm
                    if nj == 0:
                        return False
                    dom[j] = nj
                    stack.append((j, mj))
        # inequality bounds, only when the relevant end moved
        lo_old = (old & -old).bit_length() - 1
        lo_new = (m & -m).bit_length() - 1
        if lo_new != lo_old:
            keep = ABOVE[lo_new]
            for j in gt[i]:
                mj = dom[j]
                nj = mj & keep
                if nj != mj:
                    if nj == 0:
                        return False
                    dom[j] = nj
                    stack.append((j, mj))
        hi_old = old.bit_length() - 1
        hi_new = m.bit_length() - 1
        if hi_new != hi_old:
            keep = BELOW[hi_new]
            for j in lt[i]:
                mj = dom[j]
                nj = mj & keep
                if nj != mj:
                    if nj == 0:
                        return False
                    dom[j] = nj
                    stack.append((j, mj))
    return True


def solve(n, givens, ineqs):
    peers, units = layout(n)
    nn = n * n
    full = (1 << n) - 1
    gt = [[] for _ in range(nn)]   # gt[i]: cells that must exceed i
    lt = [[] for _ in range(nn)]   # lt[i]: cells that must be below i
    for a, b in ineqs:
        gt[a].append(b)
        lt[b].append(a)
    dom = [full] * nn
    stack = []
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
            stack.append((i, full))
    # seed inequality bounds from the full range ends via every cell
    for i in range(nn):
        if gt[i] or lt[i]:
            stack.append((i, full | (1 << n)))  # old wider than any real mask
    if not propagate(dom, stack, peers, gt, lt):
        return dom
    deg = [len(gt[i]) + len(lt[i]) for i in range(nn)]
    return search(dom, peers, units, gt, lt, full, deg)


def hidden_singles(dom, units, full):
    """Assign values that fit in only one cell of a row/column.
    Returns list of (cell, old_mask) changed, [] if none, None if a
    value has no home or two forced values collide in one cell."""
    changed = []
    for unit in units:
        once = 0
        twice = 0
        for i in unit:
            m = dom[i]
            twice |= once & m
            once |= m
        if once != full:
            return None
        singles = once & ~twice
        if singles:
            for i in unit:
                m = dom[i]
                hit = m & singles
                if hit and m != hit:
                    if hit & (hit - 1):
                        return None
                    changed.append((i, m))
                    dom[i] = hit
    return changed


def settle(dom, peers, units, gt, lt, full):
    """Hidden singles to a fixed point, propagating after each batch.
    False on contradiction. (Naked pairs were measured too: they cut
    search nodes but cost more time than they saved, so they stay out.)"""
    while True:
        changed = hidden_singles(dom, units, full)
        if changed is None:
            return False
        if not changed:
            return True
        if not propagate(dom, changed, peers, gt, lt):
            return False


def search(dom, peers, units, gt, lt, full, deg, settled=False):
    if not settled and not settle(dom, peers, units, gt, lt, full):
        return None
    # pick undecided cell with fewest candidates (MRV); ties go to the
    # cell touching the most inequalities, which prunes the subtree most
    best = -1
    best_m = 0
    best_c = 99
    best_d = -1
    for i, m in enumerate(dom):
        c = m.bit_count()
        if c > 1 and (c < best_c or (c == best_c and deg[i] > best_d)):
            best_c = c
            best = i
            best_m = m
            best_d = deg[i]
    if best < 0:
        return dom
    # Lookahead: settle every value's child first (a value whose child
    # contradicts is eliminated for free), then try the most
    # constrained surviving child first.
    children = []
    m = best_m
    while m:
        bit = m & -m
        m ^= bit
        child = dom[:]
        child[best] = bit
        if propagate(child, [(best, best_m)], peers, gt, lt) and \
                settle(child, peers, units, gt, lt, full):
            children.append((sum(x.bit_count() for x in child), child))
    children.sort(key=lambda pair: pair[0])
    for _, child in children:
        got = search(child, peers, units, gt, lt, full, deg, settled=True)
        if got is not None:
            return got
    return None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        dom = solve(n, givens, ineqs)
        vals = [str(m.bit_length()) for m in dom]
        for r in range(n):
            out_lines.append(" ".join(vals[r * n:(r + 1) * n]))
    text = "\n".join(out_lines) + "\n"
    if name is not None:
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
