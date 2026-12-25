import os
import sys


def solve_one(a, n):
    if n == 1:
        return a[0][0]

    # Row minima.
    row_min = [min(row) for row in a]

    # Column minima of the row-reduced matrix.
    col_min = [1 << 62] * n
    for i in range(n):
        rm = row_min[i]
        row = a[i]
        for j in range(n):
            d = row[j] - rm
            if d < col_min[j]:
                col_min[j] = d

    # Adjacency of zero cells in the doubly-reduced matrix.
    adj = []
    for i in range(n):
        rm = row_min[i]
        row = a[i]
        lst = []
        for j in range(n):
            if row[j] - rm - col_min[j] == 0:
                lst.append(j)
        adj.append(lst)

    lower_bound = sum(row_min) + sum(col_min)

    # p[j] = row matched to column j in the zero graph, or -1.
    p = [-1] * (n + 1)

    # Greedy zero matching, rows with fewest zero edges first.
    order = sorted(range(n), key=lambda i: len(adj[i]))
    for i in order:
        if not adj[i]:
            continue
        for j in adj[i]:
            if p[j] == -1:
                p[j] = i
                break

    matched_rows = 0
    for j in range(n):
        if p[j] != -1:
            matched_rows += 1

    if matched_rows < n:
        # Improve the zero matching with Kuhn augmenting paths.
        # Only worth it when the zero graph is sparse enough to matter
        # or when greedy left holes in a tie-heavy graph.
        sys.setrecursionlimit(max(1000, n + 100))

        def dfs(u, seen):
            for j in adj[u]:
                if seen[j]:
                    continue
                seen[j] = 1
                v = p[j]
                if v == -1 or dfs(v, seen):
                    p[j] = u
                    return True
            return False

        # Rebuild the set of free rows.
        row_used = [False] * n
        for j in range(n):
            if p[j] != -1:
                row_used[p[j]] = True
        for i in range(n):
            if not row_used[i] and adj[i]:
                if dfs(i, bytearray(n)):
                    matched_rows += 1
                    if matched_rows == n:
                        break

    if matched_rows == n:
        return lower_bound

    # Exact row-plus-column structure: a[i][j] = a[i][0] + col_diff[j].
    # Early exit makes this negligible on unstructured matrices.
    col_diff = [a[0][j] - a[0][0] for j in range(n)]
    is_row_col = True
    for i in range(1, n):
        row = a[i]
        base = row[0]
        for j in range(1, n):
            if row[j] - base != col_diff[j]:
                is_row_col = False
                break
        if not is_row_col:
            break
    if is_row_col:
        return sum(row[0] for row in a) + sum(col_diff)

    # Exact product structure: a[i][j] * pivot == a[i][j0] * a[i0][j].
    pivot_i = -1
    pivot_j = -1
    for i in range(n):
        row = a[i]
        for j in range(n):
            if row[j]:
                pivot_i = i
                pivot_j = j
                break
        if pivot_i != -1:
            break
    if pivot_i != -1:
        pivot_val = a[pivot_i][pivot_j]
        pivot_row = a[pivot_i]
        is_product = True
        for i in range(n):
            if i == pivot_i:
                continue
            row = a[i]
            rij = row[pivot_j]
            for j in range(n):
                if j == pivot_j:
                    continue
                if row[j] * pivot_val != rij * pivot_row[j]:
                    is_product = False
                    break
            if not is_product:
                break
        if is_product:
            rows_sorted = sorted(range(n), key=lambda i: a[i][pivot_j])
            cols_sorted = sorted(range(n), key=lambda j: a[pivot_i][j], reverse=True)
            return sum(a[r][c] for r, c in zip(rows_sorted, cols_sorted))

    # Hungarian augmentations for the still-free rows, starting from
    # the doubly-reduced potentials and the seeded zero matching.
    u = row_min[:]      # row potentials
    v = col_min[:] + [0]  # column potentials, extra dummy slot
    way = [-1] * (n + 1)
    INF = 1 << 62

    row_used = [False] * n
    for j in range(n):
        if p[j] != -1:
            row_used[p[j]] = True
    free_rows = [i for i in range(n) if not row_used[i]]

    for free_row in free_rows:
        p[n] = free_row
        j0 = n
        minv = [INF] * (n + 1)
        used = bytearray(n + 1)
        while p[j0] != -1:
            used[j0] = 1
            i0 = p[j0]
            delta = INF
            j1 = -1
            row = a[i0]
            ui0 = u[i0]
            # Dense Dijkstra scan over all unvisited columns.
            for j in range(n):
                if not used[j]:
                    cur = row[j] - ui0 - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j
            for j in range(n + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
        # Augment along the found path.
        while j0 != n:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1

    return sum(a[p[j]][j] for j in range(n))


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = sorted(os.listdir(input_dir))
    except OSError:
        names = []
    in_name = None
    for name in names:
        if name.endswith(".in"):
            in_name = name
            break
    if in_name is None and names:
        in_name = names[0]
    if in_name is None:
        return
    if in_name.endswith(".in"):
        out_name = in_name[:-3] + ".out"
    else:
        out_name = in_name + ".out"

    with open(os.path.join(input_dir, in_name), "rb") as fh:
        data = fh.read()
    ints = list(map(int, data.split()))
    if not ints:
        answers = []
    else:
        idx = 0
        t = ints[idx]
        idx += 1
        answers = []
        for _ in range(t):
            if idx >= len(ints):
                break
            n = ints[idx]
            idx += 1
            flat = ints[idx:idx + n * n]
            idx += n * n
            a = [flat[k * n:(k + 1) * n] for k in range(n)]
            answers.append(solve_one(a, n))

    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, out_name), "w", encoding="utf-8", newline="\n") as fh:
        if answers:
            fh.write("\n".join(map(str, answers)))
            fh.write("\n")


if __name__ == "__main__":
    main()
