"""0/1 Knapsack Blitz solver (r6).

Exact solver built for CPU-time racing:
- one C-speed integer parse of the whole input file,
- an all-fit slice-sum probe before any real work,
- a lean list DP for tiny capacity tables,
- packed big-integer DP over capacities (bit-parallel SWAR fields) with
  batch transitions for repeated weights,
- the symmetric packed DP over values with batch transitions for
  repeated values,
- an exact branch-and-bound (integer LP bound, exact density order) for
  small n, with a meet-in-the-middle fallback,
- method choice per case from a bit-work cost model.

Reads the single .in file in /input, writes answers to /output/<id>.out.
Python standard library only.
"""

import os
import sys
from bisect import bisect_right
from functools import cmp_to_key

sys.setrecursionlimit(100000)


class _Bail(Exception):
    """Raised when branch-and-bound exhausts its node budget."""


def _list_dp(ws, vs, cap):
    dp = [0] * (cap + 1)
    for w, v in zip(ws, vs):
        for c in range(cap, w - 1, -1):
            nv = dp[c - w] + v
            if nv > dp[c]:
                dp[c] = nv
    return dp[cap]


def _dp_cap(ws, vs, cap):
    """Packed big-int DP over capacities. Field c holds the best value
    achievable with total weight exactly c (0 when unreachable, which is
    safe because values are non-negative and dp is monotone after max)."""
    groups = {}
    for w, v in zip(ws, vs):
        g = groups.get(w)
        if g is None:
            groups[w] = [v]
        else:
            g.append(v)
    total_v = sum(vs)
    f = total_v.bit_length() + 1
    nf = cap + 1
    fb = f * nf
    rep = ((1 << fb) - 1) // ((1 << f) - 1)
    full = (1 << fb) - 1
    guard = rep << (f - 1)
    fones = (1 << f) - 1
    dp = 0
    for w, gvs in groups.items():
        k = len(gvs)
        if k == 1:
            v = gvs[0]
            cand = ((dp + v * rep) << (w * f)) & full
            s = (dp | guard) - cand
            m = ((s & guard) >> (f - 1)) * fones
            dp = (dp & m) | (cand & (full ^ m))
            continue
        limit = cap // w
        if limit >= k:
            for v in gvs:
                cand = ((dp + v * rep) << (w * f)) & full
                s = (dp | guard) - cand
                m = ((s & guard) >> (f - 1)) * fones
                dp = (dp & m) | (cand & (full ^ m))
        else:
            gvs.sort(reverse=True)
            snap = dp
            pref = 0
            for j in range(limit):
                pref += gvs[j]
                cand = ((snap + pref * rep) << ((j + 1) * w * f)) & full
                s = (dp | guard) - cand
                m = ((s & guard) >> (f - 1)) * fones
                dp = (dp & m) | (cand & (full ^ m))
    return (dp >> (cap * f)) & fones


def _dp_val(ws, vs, cap):
    """Packed big-int DP over values. Field v holds the minimum weight
    achieving value exactly v (INF when unreachable)."""
    groups = {}
    for w, v in zip(ws, vs):
        g = groups.get(v)
        if g is None:
            groups[v] = [w]
        else:
            g.append(w)
    total_v = sum(vs)
    total_w = sum(ws)
    max_w = max(ws)
    f = (total_w + max_w + 1).bit_length() + 1
    nv = total_v + 1
    fb = f * nv
    rep = ((1 << fb) - 1) // ((1 << f) - 1)
    full = (1 << fb) - 1
    guard = rep << (f - 1)
    fones = (1 << f) - 1
    inf = (1 << (f - 1)) - 1 - max_w
    inf_full = inf * rep
    dp = inf_full - inf
    for v, gws in groups.items():
        k = len(gws)
        limit = total_v // v
        if k == 1 or limit >= k:
            for w in gws:
                cand = ((dp + w * rep) << (v * f)) & full
                cand |= inf_full >> (f * (nv - v))
                s = (dp | guard) - cand
                m = ((s & guard) >> (f - 1)) * fones
                dp = (cand & m) | (dp & (full ^ m))
        else:
            gws.sort()
            snap = dp
            pref = 0
            for j in range(limit):
                pref += gws[j]
                vv = (j + 1) * v
                cand = ((snap + pref * rep) << (vv * f)) & full
                cand |= inf_full >> (f * (nv - vv))
                s = (dp | guard) - cand
                m = ((s & guard) >> (f - 1)) * fones
                dp = (cand & m) | (dp & (full ^ m))
    # Highest field whose stored weight fits the capacity: set a guard
    # bit per field where (cap - weight) does not borrow.
    z = ((cap * rep) | guard) - dp
    g = z & guard
    if g == 0:
        return 0
    return (g.bit_length() - 1) // f


def _bb(ws, vs, cap, budget):
    """Exact branch-and-bound. Items are sorted by decreasing density
    with exact integer cross-multiplication, so the LP relaxation bound
    computed from prefix sums is a valid upper bound."""

    def cmp(a, b):
        lhs = a[1] * b[0]
        rhs = b[1] * a[0]
        if lhs > rhs:
            return -1
        if lhs < rhs:
            return 1
        return 0

    items = sorted(zip(ws, vs), key=cmp_to_key(cmp))
    n = len(items)
    sw = [0] * n
    sv = [0] * n
    for i in range(n):
        sw[i] = items[i][0]
        sv[i] = items[i][1]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + sw[i]
        pv[i + 1] = pv[i] + sv[i]
    best = [0]
    nodes = [0]

    def rec(i, rc, cv):
        nodes[0] += 1
        if nodes[0] > budget:
            raise _Bail()
        if cv > best[0]:
            best[0] = cv
        if i >= n:
            return
        k = bisect_right(pw, pw[i] + rc, i, n + 1) - 1
        bound = cv + (pv[k] - pv[i])
        if k < n:
            rem = rc - (pw[k] - pw[i])
            if rem > 0:
                bound += (rem * sv[k] + sw[k] - 1) // sw[k]
            if bound <= best[0]:
                return
        else:
            if bound > best[0]:
                best[0] = bound
            return
        w = sw[i]
        v = sv[i]
        if w <= rc:
            rec(i + 1, rc - w, cv + v)
        rec(i + 1, rc, cv)

    rec(0, cap, 0)
    return best[0]


def _mitm(ws, vs, cap):
    """Meet-in-the-middle with dominance pruning on both halves."""
    n = len(ws)
    half = n // 2

    def subs(lo, hi):
        s = [(0, 0)]
        for i in range(lo, hi):
            w = ws[i]
            v = vs[i]
            s += [(a + w, b + v) for a, b in s]
        s.sort()
        pw = []
        pv = []
        mx = -1
        for w, v in s:
            if v > mx:
                mx = v
                pw.append(w)
                pv.append(v)
        return pw, pv

    w1, v1 = subs(0, half)
    w2, v2 = subs(half, n)
    if len(w1) > len(w2):
        w1, v1, w2, v2 = w2, v2, w1, v1
    best = 0
    for a, b in zip(w1, v1):
        if a > cap:
            break
        j = bisect_right(w2, cap - a) - 1
        if j >= 0:
            cand = b + v2[j]
            if cand > best:
                best = cand
    return best


def _solve_case(ws, vs, cap):
    if not ws:
        return 0
    if sum(ws) <= cap:
        return sum(vs)
    free = 0
    if min(ws) == 0:
        free = sum(v for w, v in zip(ws, vs) if w == 0)
    pairs = [(w, v) for w, v in zip(ws, vs) if v and 0 < w <= cap]
    if not pairs:
        return free
    nws = [w for w, v in pairs]
    nvs = [v for w, v in pairs]
    if sum(nws) <= cap:
        return free + sum(nvs)
    n = len(nws)
    if n == 1:
        return free + nvs[0]
    total_v = sum(nvs)
    if n * (cap + 1) <= 4096:
        return free + _list_dp(nws, nvs, cap)
    fcap = (cap + 1) * (total_v.bit_length() + 1)
    total_w = sum(nws)
    max_w = max(nws)
    fval = (total_v + 1) * ((total_w + max_w + 1).bit_length() + 1)
    est = n * (fcap if fcap < fval else fval)
    if n <= 40 and est > 3000000:
        try:
            return free + _bb(nws, nvs, cap, 50000)
        except _Bail:
            pass
        if n <= 34:
            return free + _mitm(nws, nvs, cap)
    if est > 400000000000:
        # Outside every promised problem class; stay exact via B&B with
        # a large budget rather than building an astronomical table.
        try:
            return free + _bb(nws, nvs, cap, 2000000)
        except _Bail:
            pass
    if fcap <= fval:
        return free + _dp_cap(nws, nvs, cap)
    return free + _dp_val(nws, nvs, cap)


def main():
    names = os.listdir("/input")
    name = None
    for nm in names:
        if nm.endswith(".in"):
            name = nm
            break
    if name is None:
        name = names[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    a = list(map(int, data.split()))
    if not a:
        raise ValueError("empty input")
    t = a[0]
    pos = 1
    out = []
    for _ in range(t):
        n = a[pos]
        cap = a[pos + 1]
        pos += 2
        seg = a[pos:pos + 2 * n]
        if len(seg) != 2 * n:
            raise ValueError("truncated case segment")
        pos += 2 * n
        out.append(str(_solve_case(seg[0::2], seg[1::2], cap)))
    if pos != len(a):
        raise ValueError("trailing data after last case")
    if name.endswith(".in"):
        out_name = name[:-3] + ".out"
    else:
        out_name = name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write(chr(10).join(out) + chr(10))


main()
