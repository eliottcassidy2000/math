# A universal mixed-clock obstruction from independent relative signs

The [43 and 61 named-slot conjunction](https://github.com/eliottcassidy2000/each-problem/commit/47a33112484e1949512661b1337e56b931371422)
has an explicit counterexample to the product-modulus gate. In fact
every feasible named sparse-sector type pattern has many such
counterexamples within its own relative-sign fiber.

Fix any 13 named speed residues passing separate closed 1/14-band
gates modulo 14*43 and 14*61 in the sector with at most six names
not divisible by 7, and with every speed nonzero at both primes.
Keep its modulo-14 phases and its mod43 residues fixed. Independently
choose either sign of each of its mod61 residues. All 2^13 choices
still pass the separate gates by the sparse-shore theorem (the 0 and
7 classes have unchanged signed distances; ordinary phases cannot
repair a missing whole shore and their local sign is irrelevant).
But **more than 256 of these 8192 choices necessarily fail the
combined gate modulo Q=14*43*61=36722**, for every such feasible
named pattern, not only the example bases.

Proof. Use time numerator t uniformly among the 35,280 residues
mod Q nonzero mod43 and mod61, so these are genuinely mixed scales.
For speed v let g=gcd(v,14), c=14/g in {1,2,7,14}. Multiplication
by v maps t to a uniform residue r=(vt/g) mod c*43*61 among the
residues nonzero at both primes. The change of the mod61 sign gives
the unique partner s satisfying

    s=r mod c*43,    s=-r mod61.

A speed hits the closed band exactly if 14*min(r,Q/g-r)<=Q/g.
Thus the two-hit and single-hit counts can be computed on four
scalar clocks, regardless of v or its named base. Exact census:

| c | #mixed residues | single hits | both signs hit | either sign hits (lifted to Q) |
|---:|---:|---:|---:|---:|
|1|2520|360|40|9520|
|2|5040|720|80|9520|
|7|17640|2520|320|9440|
|14|35280|5040|656|9424|

The corresponding both-sign counts lifted to Q are 560,560,640,656.
The original sector has at least seven names of types c=1 or2.
A union bound implies the number of t at which NOT ONE speed is
forced to hit for both sign options is at least
35280-7*560-6*656=27424. On each such t a sign choice exists that
avoids all 13 speeds.

Moreover choose all 13 signs independently and fairly. Put J(t)=
number of speeds for which at least one sign hits. On the safe time
set just counted the probability of a bad combined scale is
2^-J(t). From the table E_t J <=13*9520/35280.
If S is the actual safe-time fraction and Jbar this unconditional
mean, Jensen gives

    Pr_{t,signs}(all 13 miss) >= S*2^(-Jbar/S)
                          >= (27424/35280)*
                             2^(-(13*9520)/27424)
                          > 1/32.

The strict rational comparison does not require a floating approximation:
S>77/100 and Jbar/S<23/5; (32*77/100)^5>2^23 by integer powers,
so the displayed lower bound exceeds 1/32. Averaging first over
the sign vectors shows that more than 8192/32=256 of them have some
bad mixed time. Distinct vectors correspond to distinct named CRT
lifts because no mod61 name is zero. The conclusion concerns gate
failure; it is not a counterexample to continuous LRC. If positive,
distinct, primitive integer representatives are required, choose
large representatives in the same classes, and choose lifts so
not all share any prime divisor of one fixed representative. Primes
dividing the total modulus are already handled by modular primitivity.

## Exact scalar replay

```python
from math import gcd
p,q=43,61
for c in [1,2,7,14]:
    m=c*p; Q=m*q; inv=pow(m,-1,q)
    N=H=B=0
    for r in range(Q):
        if r%p==0 or r%q==0: continue
        s=(r+m*((-2*r*inv)%q))%Q
        a=14*min(r,Q-r)<=Q
        b=14*min(s,Q-s)<=Q
        N+=1; H+=a; B+=a and b
    print(c,N,H,B,(2*H-B)*14//c)
assert (616**5)>2**23*25**5
```

There is also an asymptotic geometric proof for arbitrary distinct
large odd p and q, both coprime to 14. For two hits choose centered
integer representatives r,s in [-Q_c/14,Q_c/14], Q_c=c p q.
Write r+s=q i, r-s=c p j. Then q|i|+c p|j|<=Q_c/7 and
q i and c p j must have the same parity. This is a diamond of
area 2Q_c/49 on the integer (i,j) lattice, with an index-two parity
constraint. Its lattice count is Q_c/49+O(p+q), by summing the
row intervals or bounding the boundary unit squares. Excluding
nonunits at p,q costs O(p+q) as well. Thus the both-sign conditional
hit frequency tends to 1/49 uniformly in the four types; the single
hit frequency tends to 1/7. The same argument gives a limiting
safe-time lower bound 1-13/49=36/49 and E J <=13*(2/7-1/49)=169/49.
It follows that the product-gate failure fraction is bounded away
from zero uniformly in all named feasible sparse-sector patterns,
not merely in a randomly drawn sample of bases.

The proof is an actual CRT sign-fiber obstruction: separate local
coverage survives every relative sign choice, whereas mixed-scale
coverage can be intentionally destroyed by the same choices.
The pairwise scalar count and the named global assignment have
different quantifiers. No unrestricted lonely-runner result follows.
