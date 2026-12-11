"""Exact 0/1 knapsack solver.

Reads one batch file from /input/<id>.in and writes one answer per case
to /output/<id>.out.  Per case it picks the cheapest exact method for the
shape it sees: an all-fit fast exit, a reduced-cost core branch-and-bound,
a SWAR packed-field DP over capacities, a SWAR packed-field DP over
values, or a Pareto meet-in-the-middle.  Standard library only.
"""

from bisect import bisect_right
from operator import itemgetter
from os import environ, listdir, makedirs

_W = itemgetter(0)
_V = itemgetter(1)

_PATTERNS = {}


def _patterns(lanes, field):
    """Lane constants for packed-field arithmetic: ones, guard bits, mask."""
    key = (lanes, field)
    got = _PATTERNS.get(key)
    if got is None:
        full = (1 << (lanes * field)) - 1
        ones = full // ((1 << field) - 1)
        got = (ones, ones << (field - 1), full)
        _PATTERNS[key] = got
    return got


def cap_dp(items, cap, upper):
    """DP over capacities, one packed lane per capacity.

    Lane c holds the best value using weight at most c, so every lane
    starts at 0.  Adding v to all lanes then shifting by w lanes gives
    the take-item candidate; lanes below w shift in as 0.  ``upper``
    bounds every lane (an LP bound when known), sizing the field.
    """
    field = upper.bit_length() + 1
    ones, guard, mask = _patterns(cap + 1, field)
    dp = 0
    for w, v in items:
        cand = ((dp + v * ones) << (w * field)) & mask
        d = ((dp | guard) - cand) & guard
        m = (d - (d >> (field - 1))) | d
        dp = (dp & m) | (cand & ~m)
    return (dp >> (cap * field)) & ((1 << field) - 1)


def val_dp(items, cap, total_v, max_w):
    """DP over values, one packed lane per total value.

    Lane x holds C + remaining capacity + 1 for the lightest way to
    reach value x, or C when no fitting way is known; C exceeds every
    item weight, so subtracting an item weight never borrows across
    lanes.  A reachable-values bitset tells true lanes from markers.
    """
    big = 1 << max_w.bit_length()
    field = ((big + cap + 1).bit_length() + 8) // 8 * 8
    ones, guard, mask = _patterns(total_v + 1, field)
    dp = big * ones + cap + 1
    reach = 1
    reach_mask = (1 << (total_v + 1)) - 1
    for w, v in items:
        cand = ((dp - w * ones) << (v * field)) & mask
        d = ((dp | guard) - cand) & guard
        m = (d - (d >> (field - 1))) | d
        dp = (dp & m) | (cand & ~m)
        reach = (reach | (reach << v)) & reach_mask
    step = field // 8
    raw = dp.to_bytes((total_v + 1) * step, "little")
    bits = reach.to_bytes((total_v + 8) // 8, "little")
    for x in range(total_v, -1, -1):
        if (bits[x >> 3] >> (x & 7)) & 1:
            lane = int.from_bytes(raw[x * step:(x + 1) * step], "little")
            if lane > big:
                return x
    return 0


def _bnb(items, cap, node_cap, incumbent=0):
    """Branch-and-bound in value-per-weight order, Dantzig bound.

    Returns the optimum, or None when the node budget runs out.
    """
    items.sort(key=lambda t: t[1] / t[0], reverse=True)
    n = len(items)
    pref_w = [0] * (n + 1)
    pref_v = [0] * (n + 1)
    for i, (w, v) in enumerate(items):
        pref_w[i + 1] = pref_w[i] + w
        pref_v[i + 1] = pref_v[i] + v
    best = max((v for w, v in items if w <= cap), default=0)
    greedy = 0
    room = cap
    for w, v in items:
        if w <= room:
            room -= w
            greedy += v
    if greedy > best:
        best = greedy
    if incumbent > best:
        best = incumbent
    stack = [(0, cap, 0)]
    nodes = 0
    while stack:
        i, room, val = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        j = bisect_right(pref_w, pref_w[i] + room, i, n + 1) - 1
        bound = val + pref_v[j] - pref_v[i]
        if j >= n:
            if bound > best:
                best = bound
            continue
        wb, vb = items[j]
        rem = room - (pref_w[j] - pref_w[i])
        # Exact rational bound; float ratio ordering of near-equal
        # ratios shifts it by far less than one value unit.
        if (bound - best) * wb + vb * rem <= 0:
            continue
        if i >= n:
            if val > best:
                best = val
            continue
        w, v = items[i]
        stack.append((i + 1, room, val))
        if w <= room:
            stack.append((i + 1, room - w, val + v))
    return best


def _core_bnb(items, cap, node_cap):
    """Reduced-cost fixing around the LP break item, then core BnB.

    Items whose reduced cost beats the LP gap are fixed in or out;
    only the remaining core is searched.  Returns (answer, lp_upper);
    answer is None when the core stays large or the budget runs out.
    """
    items.sort(key=lambda t: t[1] / t[0], reverse=True)
    n = len(items)
    pref_w = [0] * (n + 1)
    pref_v = [0] * (n + 1)
    for i, (w, v) in enumerate(items):
        pref_w[i + 1] = pref_w[i] + w
        pref_v[i + 1] = pref_v[i] + v
    brk = bisect_right(pref_w, cap, 0, n + 1) - 1
    if brk >= n:
        return pref_v[n], pref_v[n]
    wb, vb = items[brk]
    room = cap
    best = 0
    for w, v in items:
        if w <= room:
            room -= w
            best += v
    room = cap
    alt = 0
    for i, (w, v) in enumerate(items):
        if i != brk and w <= room:
            room -= w
            alt += v
    if alt > best:
        best = alt
    single = max(v for w, v in items)
    if single > best:
        best = single
    lp_num = pref_v[brk] * wb + vb * (cap - pref_w[brk])
    lp_upper = lp_num // wb
    if lp_upper <= best:
        return best, lp_upper
    threshold = lp_num - best * wb
    core = []
    fixed_w = 0
    fixed_v = 0
    for i, (w, v) in enumerate(items):
        if i < brk:
            if v * wb - vb * w > threshold:
                fixed_w += w
                fixed_v += v
            else:
                core.append((w, v))
        elif i > brk:
            if vb * w - v * wb <= threshold:
                core.append((w, v))
        else:
            core.append((w, v))
    if len(core) > 700:
        return None, lp_upper
    got = _bnb(core, cap - fixed_w, node_cap, best - fixed_v)
    if got is None:
        return None, lp_upper
    total = fixed_v + got
    return (total if total > best else best), lp_upper


def mitm(items, cap):
    """Pareto meet-in-the-middle; subsets packed as (weight, value) ints."""
    total_v = 0
    for w, v in items:
        total_v += v
    shift = total_v.bit_length()
    vmask = (1 << shift) - 1
    limit = (cap << shift) | vmask

    def expand(part):
        lst = [0]
        if sum(w for w, v in part) <= cap:
            for w, v in part:
                lst += list(map(((w << shift) | v).__add__, lst))
        else:
            for w, v in part:
                delta = (w << shift) | v
                lst += [y for x in lst if (y := x + delta) <= limit]
        return lst

    half = len(items) // 2
    left = expand(items[:half])
    right = expand(items[half:])
    right.sort()
    front_w = []
    front_v = []
    top = -1
    for x in right:
        v = x & vmask
        if v > top:
            top = v
            front_w.append(x >> shift)
            front_v.append(v)
    left.sort(reverse=True)
    ans = 0
    p = -1
    nf = len(front_w)
    for x in left:
        allow = cap - (x >> shift)
        while p + 1 < nf and front_w[p + 1] <= allow:
            p += 1
        if p >= 0:
            cand = (x & vmask) + front_v[p]
            if cand > ans:
                ans = cand
    return ans


def _group_small(weights, values, cap):
    """Keep only the best cap//w values of each weight (small cap)."""
    buckets = [[] for _ in range(cap + 1)]
    appends = [bucket.append for bucket in buckets]
    if max(weights) <= cap:
        for w, v in zip(weights, values):
            appends[w](v)
    else:
        for w, v in zip(weights, values):
            if v and w <= cap:
                appends[w](v)
    items = []
    for w in range(1, cap + 1):
        vals = buckets[w]
        if vals:
            vals.sort(reverse=True)
            items.extend((w, v) for v in vals[:cap // w])
    return items


def solve_case(weights, values, cap):
    if cap <= 0 or not weights:
        return 0
    total_w = sum(weights)
    if total_w <= cap:
        return sum(values)
    if cap <= 256 and len(weights) > 3000:
        items = _group_small(weights, values, cap)
        upper = sum(v for w, v in items)
        eff = min(cap, sum(w for w, v in items))
        return cap_dp(items, eff, upper)
    items = [(w, v) for w, v in zip(weights, values) if w <= cap and v]
    if not items:
        return 0
    if sum(map(_W, items)) <= cap:
        return sum(map(_V, items))
    n = len(items)
    if n <= 14:
        if cap <= 4000:
            return cap_dp(items, min(cap, total_w), sum(values))
        return mitm(items, cap)
    # Core branch-and-bound first when a fallback exists; the node
    # budget grows when the fallback would be expensive.
    if cap <= 12000:
        got, upper = _core_bnb(list(items), cap, 2500)
        if got is not None:
            return got
        return cap_dp(items, min(cap, total_w), upper)
    total_v = sum(map(_V, items))
    if total_v <= 4000:
        got, upper = _core_bnb(list(items), cap, 1500)
        if got is not None:
            return got
        return val_dp(items, cap, total_v, max(w for w, v in items))
    if n <= 36:
        got, upper = _core_bnb(list(items), cap, 4000)
        if got is not None:
            return got
        return mitm(items, cap)
    if total_v <= 30000:
        got, upper = _core_bnb(list(items), cap, 6000)
        if got is not None:
            return got
        return val_dp(items, cap, total_v, max(w for w, v in items))
    got, upper = _core_bnb(list(items), cap, 60000)
    if got is not None:
        return got
    if cap <= 60000:
        return cap_dp(items, min(cap, total_w), upper)
    if total_v <= 80000:
        return val_dp(items, cap, total_v, max(w for w, v in items))
    return _bnb(items, cap, 1 << 62)


def main():
    try:
        name = listdir("/input")[0]
        in_path = "/input/" + name
        out_path = "/output/" + name.rsplit(".", 1)[0] + ".out"
    except OSError:
        in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
        out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        name = listdir(in_dir)[0]
        in_path = in_dir + "/" + name
        makedirs(out_dir, exist_ok=True)
        out_path = out_dir + "/" + name.rsplit(".", 1)[0] + ".out"
    with open(in_path, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    if not nums:
        with open(out_path, "w") as fh:
            fh.write("")
        return
    out = []
    pos = 1
    for _ in range(nums[0]):
        count = nums[pos]
        cap = nums[pos + 1]
        pos += 2
        end = pos + 2 * count
        out.append(str(solve_case(nums[pos:end:2], nums[pos + 1:end:2], cap)))
        pos = end
    with open(out_path, "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
