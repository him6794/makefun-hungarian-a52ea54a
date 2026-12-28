import os
import sys

sys.setrecursionlimit(10000)

INF = 10 ** 18


def _is_row_col(a, n):
    a0 = a[0]
    base = a0[0]
    # need[j] = a0[j] - base ; row must satisfy row[j] == row[0] + need[j]
    need = [a0[j] - base for j in range(1, n)]
    for i in range(1, n):
        row = a[i]
        r0 = row[0]
        for j in range(1, n):
            if row[j] != r0 + need[j - 1]:
                return False
    return True


def _row_col_total(a, n):
    # a[i][j] = a[i][0] + (a[0][j] - a[0][0])
    total = 0
    for i in range(n):
        total += a[i][0]
    row0 = a[0]
    base = row0[0]
    for j in range(1, n):
        total += row0[j] - base
    return total


def _find_product_pivot(a, n):
    for i in range(n):
        row = a[i]
        for j in range(n):
            if row[j] != 0:
                return i, j
    return -1, -1


def _is_product(a, n, p, q):
    apq = a[p][q]
    row_p = a[p]
    for i in range(n):
        aiq = a[i][q]
        row = a[i]
        # a[i][j] * apq == aiq * a[p][j]
        for j in range(n):
            if row[j] * apq != aiq * row_p[j]:
                return False
    return True


def _product_total(a, n, p, q):
    apq = a[p][q]
    # Order rows by a[i][q] ascending, columns by a[p][j] descending.
    # a[i][q] is monotone in row weight (sign of c_q), a[p][j] monotone in
    # column weight (sign of r_p); since apq > 0 the signs agree, so this
    # pairing is smallest row weight with largest column weight.
    rows = sorted(range(n), key=lambda i: a[i][q])
    cols = sorted(range(n), key=lambda j: a[p][j], reverse=True)
    total = 0
    row_p = a[p]
    for k in range(n):
        total += a[rows[k]][q] * row_p[cols[k]] // apq
    return total


def _try_zero_perfect(red, n):
    """Kuhn maximum matching on zero cells; True iff a perfect one exists."""
    match_row = [-1] * n  # column -> row
    match_col = [-1] * n  # row -> column
    # Greedy pass: first free zero column for each row.
    for i in range(n):
        row = red[i]
        for j in range(n):
            if row[j] == 0 and match_row[j] == -1:
                match_row[j] = i
                match_col[i] = j
                break
    matched = sum(1 for x in match_col if x != -1)
    if matched == n:
        return True

    # Augmenting-path DFS for the rows greedy left unmatched.
    def dfs(i, seen, _mr=match_row, _mc=match_col):
        row = red[i]
        for j in range(n):
            if row[j] == 0 and not seen[j]:
                seen[j] = True
                if _mr[j] == -1 or dfs(_mr[j], seen):
                    _mr[j] = i
                    _mc[i] = j
                    return True
        return False

    for i in range(n):
        if match_col[i] == -1:
            if dfs(i, [False] * n):
                matched += 1
                if matched == n:
                    return True
    return matched == n


def _hungarian(a, n, row_min, col_min):
    # 1-indexed successive shortest augmenting path / Hungarian method.
    # Potentials are initialised from the row minima and the column minima
    # of the row-reduced matrix, so a[i][j] - u[i] - v[j] >= 0 throughout
    # and many first steps have delta == 0.
    u = [0] * (n + 1)
    u[1:] = row_min
    v = [0] * (n + 1)
    v[1:] = col_min
    p = [0] * (n + 1)   # p[j] = row assigned to column j (0 = free)
    way = [0] * (n + 1)

    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [INF] * (n + 1)
        used = bytearray(n + 1)
        used_list = []
        unused_list = list(range(1, n + 1))
        while p[j0] != 0:
            used[j0] = 1
            used_list.append(j0)
            i0 = p[j0]
            ai = a[i0 - 1]
            ui0 = u[i0]
            delta = INF
            j1 = -1
            for j in unused_list:
                cur = ai[j - 1] - ui0 - v[j]
                if cur < minv[j]:
                    minv[j] = cur
                    way[j] = j0
                    if cur < delta:
                        delta = cur
                        j1 = j
                elif minv[j] < delta:
                    delta = minv[j]
                    j1 = j
            if delta != 0:
                _mv = minv; _vv = v; _uu = u; _pp = p
                for j in used_list:
                    _uu[_pp[j]] += delta
                    _vv[j] -= delta
                for j in unused_list:
                    _mv[j] -= delta
            unused_list.remove(j1)
            j0 = j1
        # Augment along the path recorded in `way`.
        while j0:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1

    total = 0
    for j in range(1, n + 1):
        total += a[p[j] - 1][j - 1]
    return total


def solve_one(a, n):
    if n == 1:
        return a[0][0]
    # Constant matrix (C-level min/max over each row).
    lo = min(min(row) for row in a)
    hi = max(max(row) for row in a)
    if lo == hi:
        return lo * n
    # Row + column structure: every assignment has the same total.
    if _is_row_col(a, n):
        return _row_col_total(a, n)
    # Rank-one product structure: rearrangement inequality.
    p, q = _find_product_pivot(a, n)
    if p != -1 and _is_product(a, n, p, q):
        return _product_total(a, n, p, q)

    row_min = list(map(min, a))
    col_min = [INF] * n
    for i, row in enumerate(a):
        rm = row_min[i]
        cm = col_min
        for j, val in enumerate(row):
            d = val - rm
            if d < cm[j]:
                cm[j] = d

    # Doubly reduced matrix; a perfect zero matching gives the optimum.
    red = []
    zero_count = 0
    for i, row in enumerate(a):
        rm = row_min[i]
        r = [val - rm - col_min[j] for j, val in enumerate(row)]
        zero_count += r.count(0)
        red.append(r)
    if zero_count >= n and zero_count < n * n and _try_zero_perfect(red, n):
        return sum(row_min) + sum(col_min)

    return _hungarian(a, n, row_min, col_min)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(os.listdir(in_dir))
    name = None
    for nm in names:
        if nm.endswith(".in"):
            name = nm
            break
    if name is None and names:
        name = names[0]
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        if pos >= len(nums):
            break
        n = nums[pos]
        pos += 1
        a = []
        for _r in range(n):
            a.append(nums[pos:pos + n])
            pos += n
        out_lines.append(str(solve_one(a, n)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out_lines))
        if out_lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
