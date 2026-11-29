"""Exact lower-bound certificates for the number of hidden linear states."""
from color_order import ledger

PRIME = 65521


def product(rows, matrix):
    columns = list(zip(*matrix))
    return [[sum(x*y for x,y in zip(row,col)) % PRIME for col in columns]
            for row in rows]


def add_rows(pivots, rows):
    for row in rows:
        row = list(row)
        for index in sorted(pivots):
            if row[index]:
                multiplier = row[index]
                row = [(x - multiplier*y) % PRIME for x,y in zip(row,pivots[index])]
        first = next((i for i,x in enumerate(row) if x), None)
        if first is not None:
            inv = pow(row[first], -1, PRIME)
            pivots[first] = [inv*x % PRIME for x in row]


def main():
    assert all(PRIME % d for d in range(2, 256))
    for n in range(4,8):
        mass, blue, black = ledger(n)
        visible = [u for u in mass if blue[u]]
        hidden = [u for u in mass if not blue[u]]
        v = [[black[u][w] for w in hidden] for u in visible]
        w = [[black[u][z] for z in hidden] for u in hidden]
        ranks, pivots = [], {}
        for _ in range(3):
            add_rows(pivots, v)
            ranks.append(len(pivots))
            if len(pivots) == len(hidden):
                break
            v = product(v,w)
        print(n, 'hidden',len(hidden),'modular ranks',ranks,'hidden transitions',any(map(any,w)))
        assert len(pivots) == len(hidden)


if __name__ == '__main__':
    main()
