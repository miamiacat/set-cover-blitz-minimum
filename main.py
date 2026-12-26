import os
import sys


BITS = [1 << i for i in range(64)]


def improve_ub(full, masks_bc, chosen):
    bit_count = int.bit_count
    # Remove redundant subsets
    i = 0
    while i < len(chosen):
        other = 0
        for j, m in enumerate(chosen):
            if j != i:
                other |= m
        if other == full:
            chosen.pop(i)
        else:
            i += 1
    # Fast 2-to-1 replacement with size early-exit
    improved = True
    while improved:
        improved = False
        n = len(chosen)
        for i in range(n):
            for j in range(i + 1, n):
                other = 0
                for k, m in enumerate(chosen):
                    if k != i and k != j:
                        other |= m
                need = full & ~other
                need_bc = bit_count(need)
                for m, mbc in masks_bc:
                    if mbc < need_bc:
                        break
                    if not (need & ~m):
                        chosen[i] = m
                        chosen.pop(j)
                        improved = True
                        break
                if improved:
                    break
            if improved:
                break
    return len(chosen)


def solve_component(u_cnt, masks):
    if u_cnt == 0:
        return 0
    full = (1 << u_cnt) - 1
    bit_count = int.bit_count
    masks.sort(key=bit_count, reverse=True)
    if masks[0] == full:
        return 1

    bits = BITS
    masks_bc = [(m, bit_count(m)) for m in masks]
    top_sum = [0]
    s = 0
    for _, mbc in masks_bc:
        s += mbc
        top_sum.append(s)

    elem_sets = [[] for _ in range(u_cnt)]
    adj = [0] * u_cnt
    for m in masks:
        x = m
        while x:
            lsb = x & -x
            e = lsb.bit_length() - 1
            elem_sets[e].append(m)
            adj[e] |= m
            x ^= lsb

    not_adj = [~a for a in adj]
    elem_not_m = [[~m for m in es] for es in elem_sets]

    # Root lower bounds: size bound + packing bounds
    lb = 1
    while lb < len(top_sum) and top_sum[lb] < u_cnt:
        lb += 1

    # Static packing (ascending covering-set degree)
    c = full
    p = 0
    while c:
        e = (c & -c).bit_length() - 1
        p += 1
        c &= not_adj[e]
    if p > lb:
        lb = p

    # Dynamic min-degree packing
    c = full
    p = 0
    while c:
        best_e = -1
        best_d = 999
        x = c
        while x:
            lsb = x & -x
            e = lsb.bit_length() - 1
            d = bit_count(adj[e] & c)
            if d < best_d:
                best_d = d
                best_e = e
                if d <= 1:
                    break
            x ^= lsb
        p += 1
        c &= not_adj[best_e]
    if p > lb:
        lb = p

    # Greedy upper bound 1: max-gain
    rem = full
    chosen = []
    while rem:
        best_m = 0
        best_c = 0
        for m, mbc in masks_bc:
            if mbc <= best_c:
                break
            c = bit_count(m & rem)
            if c > best_c:
                best_c = c
                best_m = m
        rem &= ~best_m
        chosen.append(best_m)
    ub = len(chosen)
    if ub > lb:
        ub = improve_ub(full, masks_bc, chosen)

    # Greedy upper bound 2: min-degree element + max-gain
    if ub > lb:
        rem = full
        chosen2 = []
        while rem:
            e = (rem & -rem).bit_length() - 1
            best_m = 0
            best_c = 0
            for m in elem_sets[e]:
                c = bit_count(m & rem)
                if c > best_c:
                    best_c = c
                    best_m = m
            rem &= ~best_m
            chosen2.append(best_m)
        ub2 = len(chosen2)
        if ub2 > lb and ub2 <= ub + 1:
            ub2 = improve_ub(full, masks_bc, chosen2)
        if ub2 < ub:
            ub = ub2

    if lb >= ub:
        return ub

    memo = {}
    memo_get = memo.get

    def dfs(rem, rem_cnt, slots):
        if memo_get(rem, -1) >= slots:
            return False

        e = (rem & -rem).bit_length() - 1

        if slots == 1:
            for nm in elem_not_m[e]:
                if not (rem & nm):
                    return True
            memo[rem] = 1
            return False

        if slots == 2:
            c1 = rem & not_adj[e]
            if c1:
                e2 = (c1 & -c1).bit_length() - 1
                if c1 & not_adj[e2]:
                    memo[rem] = 2
                    return False
                must_m1 = rem & not_adj[e2]
                enm2 = elem_not_m[e2]
                na2 = not_adj[e2]
                for nm in elem_not_m[e]:
                    if must_m1 & nm:
                        continue
                    rem2 = rem & nm
                    if not rem2:
                        return True
                    if rem2 & na2:
                        continue
                    for nm2 in enm2:
                        if not (rem2 & nm2):
                            return True
            else:
                for nm in elem_not_m[e]:
                    rem2 = rem & nm
                    if not rem2:
                        return True
                    e2 = (rem2 & -rem2).bit_length() - 1
                    if rem2 & not_adj[e2]:
                        continue
                    for nm2 in elem_not_m[e2]:
                        if not (rem2 & nm2):
                            return True
            memo[rem] = 2
            return False

        # Packing lower bound (O(p) loop)
        c = rem
        p = 0
        while c:
            ep = (c & -c).bit_length() - 1
            p += 1
            if p > slots:
                memo[rem] = slots
                return False
            c &= not_adj[ep]

        ns = slots - 1
        min_g = rem_cnt - top_sum[ns]
        sets_e = elem_sets[e]

        if len(sets_e) == 2:
            g0 = sets_e[0] & rem
            g1 = sets_e[1] & rem
            c0 = bit_count(g0)
            c1_g = bit_count(g1)
            if c0 >= min_g and c1_g >= min_g:
                if g0 == rem or g1 == rem:
                    return True
                if not (g0 & ~g1):
                    if dfs(rem ^ g1, rem_cnt - c1_g, ns):
                        return True
                elif not (g1 & ~g0):
                    if dfs(rem ^ g0, rem_cnt - c0, ns):
                        return True
                elif c0 >= c1_g:
                    if dfs(rem ^ g0, rem_cnt - c0, ns) or dfs(rem ^ g1, rem_cnt - c1_g, ns):
                        return True
                else:
                    if dfs(rem ^ g1, rem_cnt - c1_g, ns) or dfs(rem ^ g0, rem_cnt - c0, ns):
                        return True
            elif c0 >= min_g:
                if g0 == rem or dfs(rem ^ g0, rem_cnt - c0, ns):
                    return True
            elif c1_g >= min_g:
                if g1 == rem or dfs(rem ^ g1, rem_cnt - c1_g, ns):
                    return True
            memo[rem] = slots
            return False

        cands = [g for m in sets_e if bit_count(g := m & rem) >= min_g]
        if not cands:
            memo[rem] = slots
            return False
        if len(cands) > 1:
            cands.sort(key=bit_count, reverse=True)
            if cands[0] == rem:
                return True
            tried = []
            for g in cands:
                dom = False
                for t in tried:
                    if not (g & ~t):
                        dom = True
                        break
                if dom:
                    continue
                tried.append(g)
                if dfs(rem ^ g, rem_cnt - bit_count(g), ns):
                    return True
        else:
            g = cands[0]
            if g == rem or dfs(rem ^ g, rem_cnt - bit_count(g), ns):
                return True

        memo[rem] = slots
        return False

    for k in range(lb, ub):
        if dfs(full, u_cnt, k):
            return k
    return ub


def solve_instance(u, raw_masks):
    if u == 0:
        return 0
    full = (1 << u) - 1
    union_mask = 0
    masks = []
    for m in raw_masks:
        if m:
            if m == full:
                return 1
            union_mask |= m
            masks.append(m)
    if union_mask != full:
        return -1

    bit_count = int.bit_count
    bits = BITS
    uncovered = full
    forced_count = 0

    # Fixpoint reduction: unique covers, subset dominance, element dominance
    while True:
        once = 0
        twice = 0
        for m in masks:
            twice |= once & m
            once |= m
        if (once & uncovered) != uncovered:
            return -1
        unique_elems = (once & ~twice) & uncovered
        if unique_elems:
            forced_cover = 0
            rem_masks = []
            for m in masks:
                if m & unique_elems:
                    forced_count += 1
                    forced_cover |= m
                else:
                    rem_masks.append(m)
            uncovered &= ~forced_cover
            if not uncovered:
                return forced_count
            masks = []
            for m in rem_masks:
                nm = m & uncovered
                if nm:
                    if nm == uncovered:
                        return forced_count + 1
                    masks.append(nm)
            continue

        masks.sort(key=bit_count, reverse=True)
        kept = []
        for m in masks:
            for k in kept:
                if not (m & ~k):
                    break
            else:
                kept.append(m)
        if len(kept) < len(masks):
            masks = kept
            continue

        break

    # Build element->set-index mapping and adjacency for connected components
    elem_set_idxs = [[] for _ in range(u)]
    adj = [0] * u
    for j, m in enumerate(masks):
        x = m
        while x:
            lsb = x & -x
            e = lsb.bit_length() - 1
            elem_set_idxs[e].append(j)
            adj[e] |= m
            x ^= lsb

    total = forced_count
    unvisited = uncovered
    while unvisited:
        seed = unvisited & -unvisited
        comp = 0
        frontier = seed
        while frontier:
            comp |= frontier
            nxt = 0
            x = frontier
            while x:
                lsb = x & -x
                nxt |= adj[lsb.bit_length() - 1]
                x ^= lsb
            frontier = nxt & ~comp & unvisited
        unvisited ^= comp

        comp_elems = []
        x = comp
        while x:
            lsb = x & -x
            comp_elems.append(lsb.bit_length() - 1)
            x ^= lsb

        comp_elems.sort(key=lambda e: (len(elem_set_idxs[e]), bit_count(adj[e])))

        set_map = {}
        comp_masks = []
        for i, e in enumerate(comp_elems):
            bi = bits[i]
            for j in elem_set_idxs[e]:
                idx = set_map.get(j)
                if idx is None:
                    idx = len(comp_masks)
                    set_map[j] = idx
                    comp_masks.append(bi)
                else:
                    comp_masks[idx] |= bi

        total += solve_component(len(comp_elems), comp_masks)

    return total


def main():
    in_path = None
    out_path = None
    if os.path.isdir('/input'):
        for name in os.listdir('/input'):
            if name.endswith('.in'):
                in_path = '/input/' + name
                out_path = '/output/' + name[:-3] + '.out'
                break

    if in_path is not None:
        with open(in_path, 'rb') as f:
            raw = f.read()
    else:
        raw = sys.stdin.buffer.read()

    nums = list(map(int, raw.split()))
    if not nums:
        return

    t = nums[0]
    idx = 1
    bits = BITS
    out = []

    for _ in range(t):
        u = nums[idx]
        m_cnt = nums[idx + 1]
        idx += 2
        raw_masks = []
        for _ in range(m_cnt):
            k = nums[idx]
            idx += 1
            mask = 0
            end = idx + k
            while idx < end:
                mask |= bits[nums[idx]]
                idx += 1
            raw_masks.append(mask)
        out.append(str(solve_instance(u, raw_masks)))

    res = ('\n'.join(out) + '\n').encode()
    if out_path is not None:
        os.makedirs('/output', exist_ok=True)
        with open(out_path, 'wb') as f:
            f.write(res)
    else:
        sys.stdout.buffer.write(res)


if __name__ == '__main__':
    main()
