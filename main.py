import sys

def hungarian_min_cost(a, n):
    # O(n^3) Hungarian algorithm, 1-indexed potentials (emaxx style).
    # a is a list of n rows, each a list of n ints (0-indexed rows/cols).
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
        while True:
            used[j0] = True
            i0 = p[j0]
            row = a[i0 - 1]
            delta = INF
            j1 = 0
            ui0 = u[i0]
            for j in range(1, n + 1):
                if not used[j]:
                    cur = row[j - 1] - ui0 - v[j]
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
    data = list(map(int, sys.stdin.buffer.read().split()))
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
    sys.stdout.write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()
