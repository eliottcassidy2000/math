"""Reproduce the level-11 modular-symbol digit table and its exact rotation polygon."""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from heapq import heappop, heappush
from subprocess import run
import sys

INFINITY = -1
STATES = tuple(range(-1, 11))

# Each row gives a coset, its LR period and drift, and its R increment.
GP = r"""
E=ellinit([0,-1,1,-10,-20]); [M,z]=msfromell(E);
cusp(B)=if(B[2,1]==0,oo,B[1,1]/B[2,1]);
A=[2,1;1,1]; R=[1,0;1,1];
{for(t=-1,10,g=if(t<0,matid(2),[0,-1;1,t]); l=1;
while((g*A^l*g^-1)[2,1]%11,l++);
d=[cusp(g),cusp(g*A^l)]; h=[cusp(g),cusp(g*R)];
print(t," ",l," ",mseval(M,z[1],d)," ",mseval(M,z[2],d)," ",mseval(M,z[1],h)," ",mseval(M,z[2],h)))}
p=2^61-1; a=ellap(E,p); print(p," ",a," ",-2^30*a," ",2^60*p);
{for(n=1,64,aggregate=[0,0];mult=0;fordiv(n,d,if(gcd(n/d,11)==1,
for(b=0,d-1,h=[oo,((n/d)*(89/55)+b)/d];aggregate+=vector(2,k,mseval(M,z[k],h));mult++)));
if(aggregate!=[0,-ellan(E,n)[n]],error("Hecke trace at ",n));
u=n/11^valuation(n,11);if(mult!=(n/u)*sigma(u),error("arity at ",n)))}
"""

def left(state):
    return INFINITY if state == INFINITY else (state + 1) % 11

def right(state):
    if state == INFINITY:
        return 1
    if state == 10:
        return INFINITY
    return (state * pow(1 + state, -1, 11)) % 11

@dataclass(frozen=True)
class Cycle:
    start: int
    word: str
    x: Q
    y: Q

    @property
    def rate(self):
        return self.x / len(self.word), self.y / len(self.word)

def simple_cycles(weights):
    """Start each elementary circuit at its least vertex, retaining parallel arcs."""
    for start in STATES:
        def visit(state, seen, word, x, y):
            for target, token, u, v in tokens(state, weights):
                extended = word + token
                if target == start:
                    yield Cycle(start, extended, x + u, y + v)
                elif target > start and target not in seen:
                    yield from visit(target, seen | {target}, extended, x + u, y + v)
        yield from visit(start, {start}, "", Q(0), Q(0))

def hull(points):
    ordered = sorted(set(points))
    def lower(iterator):
        stack = []
        for p in iterator:
            while len(stack) >= 2:
                a, b = stack[-2:]
                cross = (b[0]-a[0])*(p[1]-a[1]) - (b[1]-a[1])*(p[0]-a[0])
                if cross > 0:
                    break
                stack.pop()
            stack.append(p)
        return stack[:-1]
    return lower(ordered) + lower(reversed(ordered))

def require(condition, message):
    if not condition:
        raise ValueError(message)


def tokens(state, weights):
    dx, dy = weights[state]
    return ((left(state), "0", 0, 0), (left(right(state)), "10", dx, dy))

def parts(word):
    """Tokenize a legal word ending in zero, preserving its bit length."""
    pos = 0
    while pos < len(word):
        token = "10" if word[pos] == "1" else "0"
        require(word.startswith(token, pos), "broken Zeckendorf token")
        yield token
        pos += len(token)

def advance(state, token):
    return left(state) if token == "0" else left(right(state))

def rotations(cycle):
    pieces = list(parts(cycle.word))
    state = cycle.start
    result = {}
    for i, token in enumerate(pieces):
        result[state] = "".join(pieces[i:] + pieces[:i])
        state = advance(state, token)
    require(state == cycle.start, "broken cycle")
    return result

def cross(a,b):
    return a[0]*b[1] - a[1]*b[0]

def cone_coordinates(first, second, point):
    a = first.x, first.y
    b = second.x, second.y
    determinant = cross(a,b)
    return cross(point,b)/determinant, cross(a,point)/determinant

def cone_seeds(first, second, weights):
    """Find the seven-cone-residue types, with each large coefficient clipped to one."""
    index = 2*cross((first.x,first.y), (second.x,second.y))
    require(index in (1,2), "cone lattice index")
    targets = {}
    for h in ([Q(0), Q(1,2)] if index == 2 else [Q(0)]):
        for i in (0,1):
            for j in (0,1):
                x = (i+h)*first.x + (j+h)*second.x
                y = (i+h)*first.y + (j+h)*second.y
                targets[int(10*x),int(10*y),i+2*j] = i+h,j+h
    scaled = {k: tuple(int(10*u) for u in delta) for k,delta in weights.items()}
    sites = rotations(first), rotations(second)
    def flags(state):
        return int(state in sites[0]) + 2*int(state in sites[1])
    start = advance(INFINITY,"10")
    dx,dy = scaled[INFINITY]
    queue = [(2, "10", start, dx, dy, flags(start))]
    seen = set()
    found = {}
    while len(found) < len(targets):
        cost, word, state, x, y, mask = heappop(queue)
        key = (state,x,y,mask)
        if key in seen:
            continue
        seen.add(key)
        if state == INFINITY:
            for needed in range(4):
                target = x,y,needed
                if needed & mask == needed and target in targets:
                    found.setdefault(targets[target],word)
        for end, token, u, v in tokens(state, scaled):
            heappush(queue, (cost+len(token), word+token, end, x+u, y+v, mask|flags(end)))
    return found

def vertical_costs(weights):
    """Shortest costs length - 6*vertical period before and after a positive edge."""
    distance = {(s,t): (0 if s == t else 1000) for s in STATES for t in STATES}
    for s in STATES:
        for t,token,_,dy in tokens(s,weights):
            distance[s,t] = min(distance[s,t], len(token)-6*dy)
    for k in STATES:
        for i in STATES:
            for j in STATES:
                distance[i,j] = min(distance[i,j],distance[i,k]+distance[k,j])
    positive = [s for s in STATES if weights[s][1] > 0]
    sides = [(distance[2,s],distance[s,INFINITY]) for s in positive]
    require(positive==[6,7] and sides==[(4,6),(5,5)], "sharp vertical costs")
    print("Top facet: positive departures 6,7 have before/after costs", sides)

def read_compressed(word, weights):
    """Evaluate even enormous digit blocks by decomposing a state permutation."""
    state = INFINITY
    x,y = Q(0),Q(0)
    for piece, repeats in word:
        seen = {}
        while repeats:
            if state in seen:
                old,old_x,old_y = seen[state]
                count = repeats // (old-repeats)
                if count:
                    x,y = x+count*(x-old_x), y+count*(y-old_y)
                    repeats %= old-repeats
                    if not repeats:
                        break
                seen.clear()
            seen[state] = repeats,x,y
            for token in parts(piece):
                if token == "10":
                    dx,dy = weights[state]
                    x,y = x+dx,y+dy
                state = advance(state,token)
            repeats -= 1
    require(state==INFINITY,"word did not return")
    return x,y

def decode(point, width, extremes, certificates):
    """Return a compressed digit word. A pair (s,m) means m repetitions of s."""
    x,y = point
    require((x+y).denominator == (x-y).denominator == 1, "point outside the period lattice")
    if y >= abs(x):
        blocks = [("100000",1),("100",int(y+x)),("010",int(y-x)),("000010",1)]
        cost = int(6*y) + 12
        if width is not None and width < cost:
            raise ValueError(f"minimum legal width is {cost}")
        if width is not None and width > cost:
            blocks.append(("0",width-cost))
        return [(s,m) for s,m in blocks if m]
    for i,first in enumerate(extremes):
        second = extremes[(i+1)%len(extremes)]
        alpha,beta = cone_coordinates(first,second,point)
        if min(alpha,beta) >= 0:
            break
    pumps = [max(0,int(alpha)-1), max(0,int(beta)-1)]
    seed = certificates[i][alpha-pumps[0],beta-pumps[1]]
    sites = rotations(first),rotations(second)
    state = INFINITY
    output = []
    for token in parts(seed):
        output.append((token,1))
        state = advance(state,token)
        for j, options in enumerate(sites):
            if pumps[j] and state in options:
                output.append((options[state],pumps[j]))
                pumps[j] = 0
    require(pumps == [0,0] and state == INFINITY, "incompatible seed")
    cost = sum(len(s)*n for s,n in output)
    if width is None:
        width = cost
    if width < cost:
        raise ValueError(f"this construction uses {cost} digits before padding")
    if width > cost:
        output.append(("0",width-cost))
    return output

def main():
    result = run(["gp", "-f", "-q", "-s", "128M"], input=GP, text=True,
                 capture_output=True, check=True)
    require(not result.stderr.strip(), result.stderr)
    lines = result.stdout.splitlines()
    require(len(lines) == 13, result.stdout)
    weights = {}
    for line in lines[:-1]:
        state, period, x, y, dx, dy = line.split()
        weights[int(state)] = Q(dx), Q(dy)
        print(f"state {state:>2}: LR orbit {period}, period ({x},{y}), R weight ({dx},{dy})")
    prime, trace, coefficient, perfect = map(int, lines[-1].split())
    require((prime, trace, coefficient) == (2**61-1, 1527552327, -1640196821848424448),
            "E61 trace")
    require(perfect == prime*2**60, "E61 index")
    print(f"E61 = {perfect}, a_M61 = {trace}, a_E61 = {coefficient}")
    cycles = list(simple_cycles(weights))
    polygon = hull(c.rate for c in cycles)
    print(f"{len(cycles)} elementary token circuits; {len(polygon)} extreme vectors")
    extremes = [next(c for c in cycles if c.rate == rate) for rate in polygon]
    for c in extremes:
        rate = c.rate
        print(f"({rate[0]}, {rate[1]}) at {c.start}, word {c.word}, period ({c.x},{c.y})")

    require(len(cycles)==32 and len(extremes)==5, "cycle enumeration")
    area = sum(x*v-y*u for (x,y),(u,v) in zip(polygon,polygon[1:]+polygon[:1])) / 2
    print(f"area {area}, lattice-normalized area {2*area}")
    certificates = []
    all_excesses = []
    for i,first in enumerate(extremes):
        second = extremes[(i+1)%len(extremes)]
        seeds = cone_seeds(first,second,weights)
        certificates.append(seeds)
        excesses = [len(w)-a*len(first.word)-b*len(second.word) for (a,b),w in seeds.items()]
        print(f"cone {i+1}: {len(seeds)} seeds, max excess {max(excesses)}")
        all_excesses.extend(excesses)
    require(max(all_excesses)==12 and len(certificates[0][0,0])==12,"sharp overhead")
    vertical_costs(weights)
    for x2 in range(-5,6):
        for y2 in range(-5,6):
            if (x2-y2) % 2 == 0:
                target = Q(x2,2),Q(y2,2)
                word = decode(target,None,extremes,certificates)
                require(read_compressed(word,weights)==target,"decoder check")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--target",nargs=2,type=Q,metavar=("X","Y"))
    parser.add_argument("--width",type=int)
    # argparse accepts negative decimals directly but mistakes -3/2 for a flag.
    # Fraction permits surrounding whitespace, keeping the argument exact.
    argv = [" " + arg if arg.startswith("-") and "/" in arg else arg for arg in sys.argv[1:]]
    args = parser.parse_args(argv)
    if args.target:
        word = decode(args.target,args.width,extremes,certificates)
        require(read_compressed(word,weights)==tuple(args.target),"target decoder")
        print("Zeckendorf word:", " ".join(s if n==1 else f"({s})^{n}" for s,n in word))
        print("Total width:",sum(len(s)*n for s,n in word))

if __name__ == "__main__":
    main()
