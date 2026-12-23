"""Finite calculations for the independent-apex terminal transfer and lift."""
from functools import lru_cache, reduce
from itertools import combinations, product
from math import gcd
from operator import xor

from chan_pak_spliced_independent_apices import covers, response
from chan_pak_four_contact_lift import counts


def check(ok):
    if not ok:
        raise ArithmeticError("Two-apex certificate failed")


# Gap 0 remembers its last bit. Gap 1 empty or (first,last).
# Gap 2 empty or its first bit. Empty uses -1.
STATES = list(product(range(2), range(-1,4), range(-1,2)))
START = STATES.index((0,-1,-1))


def steps(letter):
    u,v = divmod(letter,2)
    return [(STATES.index((u,m,r)),
             STATES.index((x,2*(u if m < 0 else m//2)+v,r)),
             STATES.index((x,m,v if r < 0 else r))) for x,m,r in STATES]


TRANS = [steps(i) for i in range(4)]


def outputs(state, e):
    x,m,r = state
    i,y = divmod(max(0,m),2)
    j = max(0,r)
    empty, tail = (m < 0), (r < 0)
    return ((1-x)*(i*(1-y)+e*empty)*(j+tail),
            x*y*i*j-(x+y)*i*tail-e*x*empty*j+e*empty*tail,
            -(x+y)*i*j+e*empty*j+i*tail, i*j)


OUT = [[outputs(s,e) for s in STATES] for e in range(2)]


def transfer(word):
    values = [0]*4
    for order in (0,1):
        row = [0]*len(STATES)
        row[START] = 1
        for letter in word:
            if order:
                letter = (letter>>1)+2*(letter&1)
            nxt = [0]*len(row)
            for k,(a,b,c) in zip(row,TRANS[letter]):
                if k:
                    nxt[a] += k
                    nxt[b] += k
                    nxt[c] += k
            row = nxt
        for k, vec in zip(row, OUT[1-order]):
            for j, x in enumerate(vec):
                values[j] += k*x
    return tuple(values)


def cubic(n,i,j,k):
    if k < i:
        return -(2**(i-k+n-j))*(1+3**(j-i-1))
    if k < j:
        return -2**(k-i+n-j)*3**(j-k-1)
    return -2**(j-i-1+n-k)


def terms():
    @lru_cache(None)
    def test(n, labels):
        return transfer(tuple(sum(v for t,v in labels if t==j) for j in range(1,n+1)))
    def derivative(n, labels, slot):
        return sum((-1)**(len(labels)-r)*test(n, z)[slot]
                   for r in range(1+len(labels)) for z in combinations(labels,r))
    for n in range(2,10):
        for i,j in combinations(range(1,n+1),2):
            check(derivative(n,((i,2),(j,1)),3) == 2**(j-i)*3**(n-j))
            for k in range(1,n+1):
                a,b,c = sorted((i,j,k))
                if min(b-a,c-b)>=2:
                    check(derivative(n,((i,2),(j,2),(k,1)),2) == cubic(n,i,j,k))
    for n in range(5):
        for w in product(range(4),repeat=n):
            h,a,b,c = transfer(w)
            check((a,b,c) == response(w))
            x = sum((t>>1)<<i for i,t in enumerate(w))
            y = sum((t&1)<<i for i,t in enumerate(w))
            check(h == counts(n,x,y)[0])
            # An r-site transitive terminal is exactly r extra zero columns.
            for r in (1, 2, 3):
                check(counts(n+r, x, y)[0] == a + (2**r)*b + (3**r)*c)
    print("Cubic and quadratic coefficients through width nine, all words through width four")


def valuation(x,p):
    d = 0
    while x % p == 0:
        x //= p
        d += 1
    return d


def decode_three(word, base):
    """Recover both rows using only the three scalar observations and the width."""
    x,y,z = base
    check(z > 3**65*y and y > 3**86*x)
    def read(w):
        triple = transfer(w)[1:]
        count = sum(a*b for a,b in zip(triple,base))
        c = (count+z//2)//z
        rem = count-c*z
        b = (rem+y//2)//y
        a,r = divmod(rem-b*y,x)
        check(r == 0 and (a,b,c) == triple)
        return a,b,c

    a,b,c = read(word)
    for digit, bit in ((1, 2), (2, 1)):
        addr, rem = divmod(read((digit,0)+word)[2]-c, 4)
        check(rem == 0)
        for i, letter in enumerate(word):
            mark = addr % 2
            check(mark == bool(letter & bit))
            addr = (addr - mark*3**(len(word)-1-i))//2
        check(addr == 0)
    check(transfer(word+(0,0,0))[1:] == (a,8*b,27*c))
    return a,b,c


def recover_from_probes(word,base):
    def value(w):
        return sum(a*b for a,b in zip(transfer(w)[1:],base))

    def top(b):
        w = (3,0,b,0)+word
        diff = value(w+(0,0))-3*value(w+(0,))+2*value(w)
        result,rem = divmod(diff,2*base[2])
        check(not rem)
        return result

    n = len(word)
    r0 = top(0)
    for b,bit in [(1,2),(2,1)]:
        f,rem = divmod(top(b)-r0,4)
        check(not rem)
        f -= 3**(n+1)
        check(f == sum(2**i*3**(n-i-1) for i,v in enumerate(word) if v & bit))
        left = n//2
        right = n-left
        x,y = f%(2**left), f%(3**right)
        for i in range(left):
            digit = x%2
            check(digit == bool(word[i]&bit))
            x = (x-digit*3**(n-i-1))//2
        for j in range(right):
            digit = y*pow(2,n-1-j,3)%3
            check(digit == bool(word[n-1-j]&bit))
            y = (y-digit*2**(n-1-j))//3


def inverse_tests(base):
    for n in range(7):
        triples = {decode_three(w,base) for w in product(range(4),repeat=n)}
        check((len(triples)==4**n) == (n<2))
        if n<=4:
            for w in product(range(4),repeat=n):
                recover_from_probes(w,base)
    for w in ('01','20'):
        check(decode_three(tuple(map(int,w)),base) == (1,2,0))
    for w in ('20100000201210012001212','2030100210103010102020020010100010003030212120030002020010200'):
        check(sum(a*b for a,b in zip(transfer(tuple(map(int,w)))[1:],base)) % 7 == 0)
    print("Three-read reconstruction through width six, first collision at two")


def milestones():
    from subprocess import run

    base, other = covers(), covers(1)
    check(other == tuple(7*x for x in base))
    check(gcd(*base) == 1 and gcd(base[0], 30*7*23*61) == 1)
    inverse_tests(base)
    for prime, goal in ((7,(0,12,13)), (23,(0,5,14)), (61,(0,3,2))):
        check(tuple(valuation(v,prime) for v in base) == goal)
    for n, weight, address, digits in [
        (23,6,'20300021010000030101202',170),
        (61,16,'2100201200000002000200210030010012121010303010030021212100020',188)
    ]:
        word = tuple(map(int,address))
        check(len(word)==n and word[0]&2)
        for bit in (1,2):
            selected = [i for i,v in enumerate(word,1) if v & bit]
            check(len(selected)==weight and reduce(xor,selected)==n)
            check(all(j-i>1 for i,j in zip(selected,selected[1:])))
        h,*c = transfer(word)
        check(decode_three(word,base) == tuple(c))
        recover_from_probes(word,base)
        p,high = (sum(a*b for a,b in zip(c,t)) for t in (base,other))
        check(high==7*p and len(str(p))==digits and p%7==1)
        print("width",n,"ordinary",h,"prime",p,"septuple",high)
        for v in (h,p):
            commands = f'p={v}; c=primecert(p); print([isprime(p),primecertisvalid(c)])\n'
            result = run(['gp','-fq','-s','128M'],input=commands,text=True,
                         capture_output=True,check=True)
            check(result.stdout.strip()=='[1, 1]')
        print("Both primality certificates verified")


if __name__ == '__main__':
    terms()
    milestones()
