"""Exact packing of companions of a prescribed gained vertex, in one row."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from math import ceil, comb, factorial, perm, prod

sizes = Counter(i*i+j*j+k*k for i in range(-8,9) for j in range(-8,9)
                for k in range(-8,9) if 0 < i*i+j*j+k*k <= 80)
n = sum(sizes.values())
assert n == 2968
f = [1]+[0]*52
for s in sizes.values():
    f = [sum(f[d-i]*comb(s,2*i)*comb(2*i,i) for i in range(d+1))
         for d in range(53)]
def prob(d):
    return F(f[d]*factorial(d)**2,perm(n,2*d))

weights = {224:7,225:20,234:51,235:84,244:74,245:77,255:124,
           333:50,334:65,335:48}
def load_triples(counts):
    cost = 0
    for word, weight in weights.items():
        cost += weight * prod(comb(m, str(word).count(str(r)))
                              for r,m in enumerate(counts,2))
    return cost

for d in range(5,9):
    shapes = [seq for seq in cwr(range(10-d,6),d-1) if sum(seq)==20]
    print("d",d,"shapes",len(shapes))
    if d == 8:
        for seq in shapes:
            score = load_triples([seq.count(r) for r in range(2,6)])
            print(seq,score)
            assert score>=1000
    if d==7:
        assert shapes == [(3,3,3,3,3,5),(3,3,3,3,4,4)]

def caps(a,b,c,d):
    seven = min(comb(b,2)//6,
                min(b*d//5,comb(b,2)//10) + min(comb(c,2),b*c//8,comb(b,2)//6))
    return (int(d>=4),c//5,seven,load_triples((a,b,c,d))//1000)

def failures(bound):
    return n*2652*sum(prob(j)*x/j for j,x in enumerate(bound,5))
universe = []
for d in range(14):
    for c in range((130-10*d)//6+1):
        for b in range((130-10*d-6*c)//3+1):
            a=130-10*d-6*c-3*b
            bound=caps(a,b,c,d)
            universe.append((failures(bound),(a,b,c,d),bound))
worst, state, bound=max(universe)
print("maximal profiles",len(universe))
print("maximizer",state,"counts",bound)
print("failure upper bound in millionths",ceil(worst*10**6))
assert worst<F(94,100)
print("six per row",2652*4//6)

# Conditional equality of the second vector, after at most 105 deletions.
p = F(72,1000)
P = 10**9
T = [P]
for s in range(1,max(sizes.values())+1):
    def atom(i):
        r = min(F(1,2),max(p,F(i,s)))
        return comb(s,i)*r**i*(1-r)**(s-i)
    T.append(ceil(P*max(atom(i) for i in range(s+1))))
dp = [1]*106
for s in sizes.values():
    dp = [max(T[s-i]*dp[j-i] for i in range(min(j,s)+1)) for j in range(106)]
conditional = n*F(dp[-1],P**len(sizes))
first_sum = 0
for d in range(5,53):
    N = n-1-2*d
    assert min(d*(56-d),N-51*d)>=p*N
    new = prod(1+(d-2)*F(comb(i,4),comb(d-1,4)) for i in range(d))
    first_sum += n*prob(d)*comb(52,d)*new
all_charts = first_sum*conditional*3250*comb(57,4)
print("conditional upper bound in units of 10^-36",ceil(conditional*10**36))
print("first test alone, summed upper bound",ceil(first_sum))
print("all roots and charts, failure upper bound in units of 10^-12",
      ceil(all_charts*10**12))
assert all_charts<F(112,10**11)
assert worst+all_charts<F(92,100)
assert (n-65)==2903 and (n-395)==2573

# Four ordered row comparisons with disjoint changed supports.
u6 = n*(530*prob(5)+1768*prob(6))
b = 540
many = u6**4*F(perm(n,12)**4,perm(n,48)*prod(b-133*i for i in range(4)))
many *= 3250*comb(57,4)
print("four disjoint comparisons, all charts at threshold 540, millionths",
      ceil(many*10**6))
assert many < F(74,1000) and worst+all_charts+many < F(994,1000)
assert 2903-(b-1)==2364
