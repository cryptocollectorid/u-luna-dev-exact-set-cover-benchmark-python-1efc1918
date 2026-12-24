import math
import os
import sys


def solve_one(U, masks):
    if U == 0:
        return 0
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # Deduplicate, drop empty and dominated subsets, largest first.
    masks = sorted(set(masks) - {0},
                   key=lambda m: (m.bit_count(), m), reverse=True)
    kept = []
    for m in masks:
        for k in kept:
            if m | k == k:
                break
        else:
            kept.append(m)
    masks = kept
    if masks[0] == full:
        return 1
    max_size = masks[0].bit_count()

    elem_setmask = [0] * U   # per element: bitmask of subsets containing it
    conflict = [0] * U       # per element: union of subsets containing it
    sets = []                # per subset: tuple of its elements
    elem = [[] for _ in range(U)]
    for i, m in enumerate(masks):
        s = []
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            elem_setmask[e] |= 1 << i
            conflict[e] |= m
            s.append(e)
            elem[e].append(i)
            x ^= b
        sets.append(tuple(s))
    elem = [tuple(x) for x in elem]
    order_e = sorted(range(U), key=lambda e: conflict[e].bit_count())

    # Greedy upper bound.
    unc = full
    ub = 0
    while unc:
        bg = -1
        bm = 0
        for m in masks:
            g = (m & unc).bit_count()
            if g > bg:
                bg = g
                bm = m
        unc &= ~bm
        ub += 1

    # Packing lower bound: greedily pick the element whose conflict
    # set removes the fewest uncovered elements.
    unc2 = full
    lb = 0
    while unc2:
        lb += 1
        best_c = 0
        best_v = 1000
        x = unc2
        while x:
            b = x & -x
            e = b.bit_length() - 1
            c = conflict[e] & unc2
            v = c.bit_count()
            if v < best_v:
                best_v = v
                best_c = c
            x ^= b
        unc2 &= ~best_c
    if lb >= ub:
        return ub

    # Fractional packing weights by multiplicative weights: element
    # weights w with every subset's weight sum at most 1, so the
    # weight of the uncovered elements bounds the subsets still
    # needed.  Eight smoothed iterations get close to the LP bound.
    a = [1.0 / U] * U
    best_a = a
    best_v = 0.0
    exp = math.exp
    for _ in range(8):
        loads = [sum(map(a.__getitem__, s)) for s in sets]
        mx = max(loads)
        if 1.0 / mx > best_v:
            best_v = 1.0 / mx
            best_a = a[:]
        tau = 0.05 * mx
        p = [exp((l - mx) / tau) for l in loads]
        sp = sum(p)
        p = [x / sp for x in p]
        q = [sum(map(p.__getitem__, elem[e])) for e in range(U)]
        aq = sum(a[e] * q[e] for e in range(U))
        amax = max(a)
        a = [a[e] * exp((-a[e] * q[e] + a[e] * aq) / amax)
             for e in range(U)]
        sa = sum(a)
        a = [x / sa for x in a]
    loads = [sum(map(a.__getitem__, s)) for s in sets]
    if 1.0 / max(loads) > best_v:
        best_a = a
    a = best_a
    mx = max(sum(map(a.__getitem__, s)) for s in sets)
    w = [x / mx for x in a]
    wsum = sum(w)
    lb = max(lb, math.ceil(wsum - 1e-9))
    if lb >= ub:
        return ub

    # Decision search: can k subsets cover?  Branch on the uncovered
    # element with the fewest allowed subsets; branches take one of
    # them and forbid the ones tried before it, so no cover is
    # explored twice.  Elements left with a single allowed subset
    # force it.  Prune by uncovered weight and by two packing bounds.
    def dfs(unc, rem, ws, forbidden):
        while True:
            if not unc:
                return True
            if rem <= 0 or ws > rem + 1e-9:
                return False
            if unc.bit_count() > rem * max_size:
                return False
            cnt = 0
            u2 = unc
            while u2:
                cnt += 1
                if cnt > rem:
                    return False
                e = (u2 & -u2).bit_length() - 1
                u2 &= ~conflict[e]
            cnt = 0
            u2 = unc
            for e in order_e:
                if u2 >> e & 1:
                    cnt += 1
                    if cnt > rem:
                        return False
                    u2 &= ~conflict[e]
                    if not u2:
                        break
            best_d = 1000
            best_am = 0
            forced = -1
            x = unc
            allowed = ~forbidden
            while x:
                b = x & -x
                e = b.bit_length() - 1
                am = elem_setmask[e] & allowed
                d = am.bit_count()
                if d == 0:
                    return False
                if d == 1:
                    forced = am.bit_length() - 1
                    break
                if d < best_d:
                    best_d = d
                    best_am = am
                x ^= b
            if forced < 0:
                break
            m = masks[forced]
            g = m & unc
            gw = 0.0
            y = g
            while y:
                b = y & -y
                gw += w[b.bit_length() - 1]
                y ^= b
            unc &= ~m
            rem -= 1
            ws -= gw
            forbidden |= 1 << forced
        cands = []
        am = best_am
        while am:
            b = am & -am
            i = b.bit_length() - 1
            am ^= b
            g = masks[i] & unc
            gw = 0.0
            y = g
            while y:
                bb = y & -y
                gw += w[bb.bit_length() - 1]
                y ^= bb
            if ws - gw <= rem - 1 + 1e-9:
                cands.append((gw, g, i))
        cands.sort(reverse=True)
        kept_g = []
        forb = forbidden
        for gw, g, i in cands:
            dominated = False
            for kg in kept_g:
                if g | kg == kg:
                    dominated = True
                    break
            if not dominated:
                kept_g.append(g)
                if dfs(unc & ~masks[i], rem - 1, ws - gw,
                       forb | (1 << i)):
                    return True
            forb |= 1 << i
        return False

    k = lb
    while k < ub:
        # A k-cover can only use subsets of weight at least
        # wsum - k + 1 (the other k-1 subsets weigh at most 1 each).
        forb0 = 0
        thr = wsum - k + 1 - 1e-9
        if thr > 0:
            for i, st in enumerate(sets):
                if sum(map(w.__getitem__, st)) < thr:
                    forb0 |= 1 << i
        if dfs(full, k, wsum, forb0):
            return k
        k += 1
    return ub


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            mask = 0
            for j in range(pos, pos + k):
                mask |= 1 << nums[j]
            pos += k
            masks.append(mask)
        out.append(str(solve_one(U, masks)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
