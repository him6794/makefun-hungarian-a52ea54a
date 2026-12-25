import os, sys

def hungarian_min_cost(a, n):
    # O(n^3) Hungarian algorithm, 1-indexed potentials (emaxx style).
    INF = float('inf')
    u = [0] * (n + 1)
    v = [0] * (n + 1)
    p = [0] * (n + 1)      # p[j] = row assigned to column j
    way = [0] * (n + 1)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [INF] * (n + 1)
        used = [False] * (n + 1)
        unused = list(range(1, n + 1))
        used_cols = []
        while True:
            used[j0] = True
            used_cols.append(j0)
            if j0:
                unused.remove(j0)
            i0 = p[j0]
            row = a[i0 - 1]
            delta = INF
            j1 = 0
            ui0 = u[i0]
            _v = v; _way = way; _minv = minv
            for j in unused:
                cur = row[j - 1] - ui0 - _v[j]
                if cur < _minv[j]:
                    _minv[j] = cur
                    _way[j] = j0
                if _minv[j] < delta:
                    delta = _minv[j]
                    j1 = j
            for j in used_cols:
                u[p[j]] += delta
                _v[j] -= delta
            for j in unused:
                _minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break
    total = 0
    for j in range(1, n + 1):
        total += a[p[j] - 1][j - 1]
    return total

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next((fn for fn in sorted(os.listdir(in_dir)) if fn.endswith(".in")), None)
    if name is None: return
    data = list(map(int, open(os.path.join(in_dir, name), "rb").read().split()))
    if not data:
        return
    t = data[0]
    idx = 1
    out = []
    for _ in range(t):
        if idx >= len(data):
            break
        n = data[idx]; idx += 1
        if n <= 0:
            out.append('0'); continue
        a = []
        for _ in range(n):
            a.append(data[idx:idx + n]); idx += n
        out.append(str(hungarian_min_cost(a, n)))
    os.makedirs(out_dir, exist_ok=True)
    open(os.path.join(out_dir, name[:-3] + ".out"), "w").write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()
