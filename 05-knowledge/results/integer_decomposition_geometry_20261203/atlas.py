"""Draw exact integer partitions as Ferrers diagrams, or build a finite explorer."""
import argparse
from collections import Counter
from html import escape
import json
import signal
from math import comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOLIDS = {
    "Tetrahedron": (4, 1), "Octahedron": (6, 4), "Cube": (8, 6),
    "Icosahedron": (12, 15), "Dodecahedron": (20, 27),
}


def coins(limit, value):
    values = []
    index = 1
    while (weight := value(index)) <= limit:
        values.append(weight)
        index += 1
    return values


def polygon(k, sides):
    return k + (sides-2)*comb(k, 2)


def solid(k, vertices, third):
    return polygon(k, vertices) + third*comb(k, 3)


def simplex(k, dim):
    return comb(k+dim-1, k-1)


def decisions(limit, allowed):
    """Shortest lengths and largest possible first part of an optimum."""
    cost, first = [0]*(limit+1), [0]*(limit+1)
    for n in range(1, limit+1):
        best = n+1
        for a in allowed:
            if a > n:
                break
            candidate = cost[n-a]+1
            if candidate <= best:
                best, first[n] = candidate, a
        cost[n] = best
    return first


def witness(n, allowed):
    if not n:
        return []
    if allowed[-1] == n:
        return [n]
    if len(allowed) == 1:
        return [1]*n
    first = decisions(n, allowed)
    parts = []
    while n:
        parts.append(first[n])
        n -= first[n]
    return parts


def zeckendorf(n):
    fib = [1,2]
    while fib[-1] <= n:
        fib.append(fib[-1]+fib[-2])
    parts = []
    for a in reversed(fib):
        if a <= n:
            parts.append(a)
            n -= a
    return parts


def primes_to(n):
    bits = bytearray([1])*(n+1)
    bits[:min(2,n+1)] = bytes(min(2,n+1))
    for a in range(2,isqrt(n)+1):
        if bits[a]:
            bits[a*a::a] = bytes((n-a*a)//a+1)
    return bits


def two_primes(n, primes, smallest=2):
    for a in range(n//2,smallest-1,-1):
        if primes[a] and primes[n-a]:
            return [n-a,a]
    return None


def three_primes(n, primes):
    if n % 2 == 0:
        pair = two_primes(n-2,primes)
        return sorted([*pair,2],reverse=True) if pair else None
    for a in range(n//3,1,-1):
        if primes[a]:
            pair = two_primes(n-a,primes,a)
            if pair:
                return [*pair,a]
    return None


def factor_pairs(n):
    return [(n//a,a) for a in range(1,isqrt(n)+1) if n%a == 0]


def families(n, sides, dim):
    yield f"{sides}-gonal", coins(n,lambda k: polygon(k,sides))
    for name, params in SOLIDS.items():
        yield name, coins(n,lambda k: solid(k,*params))
    yield f"{dim}-simplex", coins(n,lambda k: simplex(k,dim))


def atlas(n, sides, dim, all_shapes=False):
    primes = primes_to(n)
    factors = factor_pairs(n)
    rows = {"Zeckendorf":zeckendorf(n),
            "Two primes":two_primes(n,primes), "Three primes":three_primes(n,primes)}
    if n >= 10 and n%2 == 0 and rows["Two primes"] is None:
        rows["Four primes"] = sorted([3,*three_primes(n-3,primes)],reverse=True)
    for name, allowed in families(n,sides,dim):
        rows[name] = witness(n,allowed)
    if all_shapes:
        for s in range(3,n+1):
            rows[f"{s}-gonal"] = witness(n,coins(n,lambda k: polygon(k,s)))
        for d in range(1,n):
            rows[f"{d}-simplex"] = witness(n,coins(n,lambda k: simplex(k,d)))
        rows[f"All polygonal sides > {max(2,n)}"] = [1]*n
        rows[f"All simplex dimensions ≥ {max(1,n)}"] = [1]*n
    if factors:
        width,height = factors[-1]
        rows["Factor rectangle"] = [width]*height
    return rows,factors


def all_decompositions(n, family, sides, dim, terms=None):
    """Generate each admissible diagram once, including equal rows."""
    if family == "zeckendorf":
        parts = zeckendorf(n)
        if terms is None or len(parts) == terms:
            yield parts
        return
    if family == "factors":
        for width,height in factor_pairs(n):
            if terms is None or height == terms:
                yield [width]*height
        return
    if family in ("two-primes","three-primes"):
        if terms is not None and terms != (2 if family == "two-primes" else 3):
            return
        prime = primes_to(n)
        if family == "two-primes":
            for b in range(2,n//2+1):
                if prime[b] and prime[n-b]:
                    yield [n-b,b]
        else:
            for c in range(2,n//3+1):
                if not prime[c]:
                    continue
                for b in range(c,(n-c)//2+1):
                    if prime[b] and prime[n-c-b]:
                        yield [n-c-b,b,c]
        return
    if family == "polygonal":
        allowed = coins(n,lambda k: polygon(k,sides))
    elif family == "simplex":
        allowed = coins(n,lambda k: simplex(k,dim))
    else:
        allowed = coins(n,lambda k: solid(k,*SOLIDS[family.capitalize()]))
    # The stack holds the multiplicity choices still to visit. Coins decrease
    # along each branch, and the final ones fill the remainder uniquely.
    stack = [(len(allowed)-1,n,terms,())]
    while stack:
        i,rem,slots,prefix = stack.pop()
        if i <= 0 or rem == 0:
            if slots is None or rem == slots:
                yield [value for value,count in prefix for _ in range(count)] + [1]*rem
            continue
        a = allowed[i]
        if slots is not None and not slots <= rem <= slots*a:
            continue
        max_count = rem//a if slots is None else min(rem//a,slots)
        for k in range(max_count+1):
            run = ((a,k),) if k else ()
            remaining = None if slots is None else slots-k
            stack.append((i-1,rem-k*a,remaining,prefix+run))


def expression(parts):
    if parts is None:
        return "no representation of this arity"
    if not parts:
        return "empty"
    return " + ".join(str(a) if k==1 else f"{k}×{a}" for a,k in Counter(parts).items())


def svg(n, rows):
    """Compress repeated runs as rectangles, so the vector artwork scales by corners."""
    panels = []
    nonempty = [row for row in rows.values() if row]
    scale = min(212/max((r[0] for r in nonempty),default=1),
                132/max(map(len,nonempty),default=1),22)
    y, caption_offset = 68, 0
    items = list(rows.items())
    for i,(name,parts) in enumerate(items):
        if i%3 == 0:
            if i:
                y += caption_offset + 38
            tallest = max((len(row or []) for _,row in items[i:i+3]),default=0)
            caption_offset = 31+tallest*scale
        x = 20+(i%3)*260
        title = f"{name} · {len(parts)} rows" if parts is not None else name
        panels.append(f'<g transform="translate({x} {y})"><title>{escape(name)}: {escape(expression(parts))}</title>'
                      f'<text y="0" font-weight="bold">{escape(title)}</text>')
        if parts:
            top = 13
            for part,repeat in Counter(parts).items():
                panels.append(f'<rect x="0" y="{top}" width="{scale*part}" height="{scale*repeat}" fill="#327d82"/>')
                if n <= 300:
                    for col in range(1,part):
                        panels.append(f'<path d="M{col*scale},{top}v{scale*repeat}" stroke="white" stroke-width=".6"/>')
                    for row in range(repeat):
                        panels.append(f'<path d="M0,{top+row*scale}h{scale*part}" stroke="white" stroke-width=".6"/>')
                top += repeat*scale
        caption = expression(parts)
        if len(caption) > 32:
            caption = caption[:31]+'…'
        panels.append(f'<text y="{caption_offset}" font-size="13">{escape(caption)}</text></g>')
    h = y+caption_offset+24
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="800" height="{h}" viewBox="0 0 800 {h}">'
            f'<title>Ferrers diagrams of {n}</title><rect width="100%" height="100%" fill="#fff"/>'
            f'<g font-family="sans-serif" fill="#223638"><text x="20" y="32" font-size="22">Decompositions of {n}</text>'
            +''.join(panels)+'</g></svg>')


def explorer(cap):
    """Populate the presentation with the very same integer solvers used by the CLI."""
    primes = primes_to(cap)
    entries = []
    for n in range(cap+1):
        fac = factor_pairs(n)
        entries.append([zeckendorf(n),two_primes(n,primes),three_primes(n,primes),fac[-1] if fac else None])
    tables,cache = {},{}
    def encode(name, allowed):
        key = tuple(allowed)
        if key not in cache:
            cache[key] = len(tables)
            tables[str(len(tables))] = decisions(cap,allowed)
        return cache[key]
    catalog = {name:encode(name,coins(cap,lambda k: solid(k,*params))) for name,params in SOLIDS.items()}
    polygons = [encode(str(s),coins(cap,lambda k: polygon(k,s))) for s in range(3,max(3,cap+1)+1)]
    simplices = [encode(str(d),coins(cap,lambda k: simplex(k,d))) for d in range(1,max(1,cap)+1)]
    data = dict(cap=cap,entries=entries,tables=tables,solids=catalog,polygons=polygons,simplices=simplices)
    return (HERE/'explorer.fragment.html').read_text().replace('<!--ATLAS_DATA-->',json.dumps(data,separators=(',',':')))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int,nargs='?')
    p.add_argument('--sides',type=int,default=5)
    p.add_argument('--dimension',type=int,default=4)
    p.add_argument('--all-shapes',action='store_true',help='all nontrivial polygonal and simplex rows, plus their tails')
    p.add_argument('--terms',type=int,help='exact number of rows for --list')
    p.add_argument('--list',choices=['zeckendorf','two-primes','three-primes','polygonal','simplex','factors',*[s.lower() for s in SOLIDS]],help='enumerate all diagrams of one family')
    p.add_argument('--svg',type=Path,help='draw the selected integer and families')
    p.add_argument('--explorer',metavar='MAX',type=int,help='build an interactive fragment for 0 through MAX')
    p.add_argument('--output',type=Path,help='destination for --explorer')
    args=p.parse_args()
    if args.explorer is not None:
        if args.explorer < 1 or args.output is None:
            p.error('--explorer needs MAX ≥ 1 and --output FILE')
        args.output.write_text(explorer(args.explorer))
        return
    if args.n is None or args.n < 0 or args.sides < 3 or args.dimension < 1:
        p.error('supply N ≥ 0, sides ≥ 3 and dimension ≥ 1')
    if args.terms is not None and (not args.list or args.terms < 0):
        p.error('--terms requires --list and a nonnegative row count')
    if args.list:
        if args.svg or args.all_shapes:
            p.error('--list selects one family for enumeration')
        found = False
        for parts in all_decompositions(args.n,args.list,args.sides,args.dimension,args.terms):
            print(expression(parts))
            found = True
        if not found:
            print('no representation')
        return
    rows,pairs=atlas(args.n,args.sides,args.dimension,args.all_shapes)
    for name,parts in rows.items():
        print(f'{name:23} {expression(parts)}')
    print('Factor pairs:',', '.join(f'{a}×{b}' for a,b in pairs) or 'none in positive factors')
    if args.svg:
        args.svg.write_text(svg(args.n,rows))


if __name__ == '__main__':
    if hasattr(signal,'SIGPIPE'):
        signal.signal(signal.SIGPIPE,signal.SIG_DFL)
    main()
