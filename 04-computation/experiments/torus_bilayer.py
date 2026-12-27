"""Reproduce the ABBJJ bilayer and three decimal residue readings."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import gcd, isqrt
from torus_return_digits import TRIPLES, BOARDS, apply, brute, flip, loop, strong, check


WORDS = sorted(set(map("".join, permutations("ABBJJ"))))
R = 999 * 1000 * 1001


def normal(w):
    return w[0:2] != "BB" and w[-2:] != "BB"


def bilayer(s):
    """Maximum for 2*s tails, from the supplied manuscript."""
    return 5*s - 2*(isqrt(4*s-1)+1)


def edits(w):
    for i in range(4):
        if w[i] != w[i+1]:
            yield w[:i]+w[i:i+2][::-1]+w[i+2:]


def local():
    for u in range(3):
        W = [w for w in WORDS if w.replace("B","") == "J"*u+"A"+"J"*(2-u)]
        positions = {w:(w.index("B"), w.rindex("B")-1) for w in W}
        check(set(positions.values()) == {(a,b) for b in range(4) for a in range(b+1)})
        adj = {w:set(edits(w)) & set(W) for w in W}
        for w,(a,b) in positions.items():
            check(adj[w] == {v for v,(i,j) in positions.items() if abs(a-i)+abs(b-j)==1})
        results = []
        for k in (8,9,10):
            scores = {s:k+sum(len(adj[w]&set(s)) for w in s) for s in combinations(W,k)}
            best = max(scores.values())
            if k==8:
                check([s for s in scores if scores[s]==best] == [tuple(filter(normal,W))])
            results.append((k,best,bilayer(k)))
        check(results == [(8,28,28),(9,31,33),(10,34,36)])
    print("Addresses, contacts, bound at each digit",results)


def tables():
    seed = [366,252,504,432,481,448,392,257,2]
    for i,W in enumerate((seed,flip(seed,(0,3)))):
        check(strong(W))
        h,e,u,g = apply(brute(W,1),"MK")
        check(h==4535+2*i and 3*h-g==12556 and (h,e)==(u,g))
    result = {}
    for name,letters in zip("SL",TRIPLES):
        alpha = dict(zip("ABJ",letters))
        swaps = [abs(loop(alpha[a]+alpha[b])[1]-loop(alpha[b]+alpha[a])[1])//2
                 for a,b in ("AB","BJ","AJ")]
        check(swaps==([21,12159,45458] if name=="S" else
                       [75972003549,68597638107,2317992052544]))
        table = {}
        for w in WORDS:
            word = "".join(alpha[c] for c in w)
            check(sum(len(BOARDS[c][0]) for c in word)==(50 if name=="S" else 136))
            sign,b,m = loop(word)
            check(sign==1 and 0<b//2<m and b%2==0 and m%3==0 and m%9!=0)
            check((b//2)%3==(2+w[:w.index("A")].count("J"))%3)
            if name=="L":
                check(b//2%4==(2 if w.startswith("B") else 3))
            table[w]=(b//2,m)
        check(len(set(m for a,m in table.values()))==1)
        result[name]=table
        print(name,"normalized swap magnitudes AB, BJ, AJ",swaps)
    return result


def addresses(schedule,tables):
    X,Y,Z = (tables[key] for key in schedule)
    return {(u,v,w):4535+25112*(x+m*(y+n*z))
            for u,(x,m) in X.items() for v,(y,n) in Y.items() for w,(z,q) in Z.items()}


def residue_test(tables):
    check(gcd(R,25112)==8)
    deficits=[]
    for schedule in map("".join,product("SL",repeat=3)):
        A = addresses(schedule,tables)
        deficits.append(len(A)-len({h%R for h in A.values()}))
        if schedule=="LSL":
            target = A
    check(deficits==[73,4,7,2,1,0,5,3])
    print("Deficits in SSS SSL SLS SLL LSS LSL LLS LLL",deficits)
    check(len({(h+t)%R for h in target.values() for t in (0,2)})==54000)
    xvals = [(h-4535)//25112 for h in target.values()]
    check(all((h-4535)%25112==0 for h in target.values()))
    check([len({8*p*x%R for x in xvals}) for p in (3,13,37)]==[26993,26952,26913])
    checks = {3:(2,1),13:(12,6),37:(36,28)}
    for p,(period,bad) in checks.items():
        check(pow(2,period,p)==1)
        check([r for r in range(period) if (3344*2**r-205)%p==0]==[bad])
    good = [r for r in range(36) if gcd(3344*2**r-205,R//8)==1]
    check(len(good)==14 and good==[r for r in range(0,36,2) if r%12!=6 and r!=28])
    print("Good preparation classes modulo 36",good)
    for M,result in [(1,[999,125,1001]),(-1,[24039,26658,24127])]:
        counts = [len({h%(m if M>0 else R//m) for h in target.values()})
                  for m in (999,1000,1001)]
        check(counts==result)
        print("Single" if M>0 else "Dropping","999,1000,1001",counts)
    for core in (False,True):
        values = [h for w,h in target.items() if not core or all(map(normal,w))]
        check(Counter(h%27 for h in values)=={i:8**3 if core else 1000 for i in range(27)})
        counts = Counter(h%864 for h in values)
        check(len(counts)==54)
        for a in range(864):
            if a%32==31:
                check(counts[a]==(320 if core else 600))
            if a%32==7:
                check(counts[a]==(192 if core else 400))
    for a,(b,c) in zip((383,479,863),((319,143),(324,167),(309,152))):
        values = [h for h in target.values() if h%864==a]
        check(sum(gcd(h,R)==1 for h in values)==b)
        check(sum(gcd(h*(h+2),R)==1 for h in values)==c)
        print("Start mod 864, count, lower unit, both units",a,len(values),b,c)
    return target


def components(target):
    groups=defaultdict(set)
    for w,h in target.items():
        groups[h%27].add(w)
    check(len(groups)==27)
    for words in groups.values():
        adj=defaultdict(set)
        for w in words:
            for i in range(3):
                for v in edits(w[i]):
                    x=w[:i]+(v,)+w[i+1:]
                    if x in words:
                        adj[w].add(x)
        remaining=set(words)
        scores=[]
        while remaining:
            stack=[remaining.pop()]
            k=edges=0
            while stack:
                w=stack.pop()
                k+=1
                edges+=len(adj[w])
                for v in adj[w]&remaining:
                    remaining.remove(v)
                    stack.append(v)
            # Stack both orientations. Each word contributes one vertical edge.
            scores.append((k,k+edges))
        check(len(scores)==30 and sum(E for k,E in scores)==5000)
        check(set(scores)<={(10,34),(30,142),(40,216),(60,324)})
        check(sum(max(0,E-bilayer(k)) for k,E in scores)==700)
    print("All 27 groups: starts, components, contacts, global and component losses",
          1000,30,5000,5000-bilayer(1000),700)


if __name__=="__main__":
    local()
    components(residue_test(tables()))
