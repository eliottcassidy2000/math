# Two reversals of a transitive tournament exclude an entire congruence class

**PROVED.** Let $H$ count directed Hamiltonian paths. In every tournament obtained from a transitive tournament by at most two arc reversals,
\[
                   7\mid H \quad\Longrightarrow\quad H\equiv1\pmod4 .
\]
In particular every tournament of height $7\bmod28$ has at least three backward arcs in **every** vertex order. If the two edited arcs share a site, $7$ never divides $H$. The least attainable multiple of seven with two arbitrary reversals is $49$.

Consequently no $7(2^k+1)$ with integer $k\ge0$ occurs within two reversals of a transitive tournament. For $k\ge2$ the congruence gives the obstruction at once. At $k=0,1$ the targets are 14 and 21, addressed below. This distinguishes the broader circular class, in which two disjoint edits reach $7(2^{16}+1)$ on thirteen sites. [Exact circular distance](../shadow_entropy_prescribed_switch_20261202/DISTANCE.md)

## Disjoint arcs

Read the four endpoints in ascending order as $0,1,2,3$. Let $a,b,c\ge0$ count ordinary sites strictly between consecutive endpoints. All sites before the first endpoint and after the last form transitive initial and terminal blocks, with unique paths and forced placement. For a single reversal spanning $t$ internal sites, write $f(t)=1+2^t-\mathbf1_{t=0}$. At $t>0$ either the original increasing path survives, or a path uses the backward arc and chooses which internal sites to visit before it. At $t=0$ the new order is transitive.

| Pairs reversed | Height |
|---|---|
| Separated $01,23$ | $f(a)f(c)$ |
| Nested $03,12$ | $1-\mathbf1_{b=0}+2^b+2^{a+c+1}(3^b+2^{b+1}-1)$ |
| Crossing $02,13$ | $1+2^{b+c+1}+2^{a+b+1}+2^{a+c+1}3^b-\mathbf1_{a=0}2^c-\mathbf1_{c=0}2^a$ |

For the separated case the two intervals form an ordered join. For the other two rows, order the four endpoints arbitrarily in the path. Each remaining site chooses one of the five gaps among these endpoints. It can choose a gap if it is larger than the left endpoint and smaller than the right one, ignoring an endpoint at an open end. The sites assigned to a gap must then occur in increasing order. A gap between two consecutive endpoints is compulsory exactly when their direct arc points backward in this path order. For a subset $J$ of compulsory gaps, exclude it and write $r,s,t$ for the remaining numbers of eligible gaps for the three ordinary classes. Inclusion-exclusion contributes $(-1)^{|J|}r^a s^b t^c$. Summing over the 24 endpoint orders gives the table. Here $0^0=1$, which preserves the empty-interval corrections. The symbolic sum is checked below.

Since $2^t\bmod7$ cycles through $1,2,4$, every separated height avoids divisibility by seven. In the nested case the large final term is a multiple of four. For $H\equiv3\bmod4$ one needs $b=1$, or one must examine the empty gap $b=0$. The two heights are respectively $3(1+2^{a+c+2})$ and $1+2^{a+c+2}$, both prime to seven.

For crossing chords, positive $a,c$ give $H\equiv1\bmod4$. By symmetry set $a=0$ for the boundary. At $c=0$ the expression is $2^{b+2}+2\cdot3^b-1\equiv1\bmod4$. At $c\ge2$ the residue is $1+2^{b+1}\bmod4$, so the residue three requires $b=0$ and yields $3(1+2^c)$. Finally $c=1$ gives $6\cdot2^b+4\cdot3^b-1$. Its residues modulo seven, for $b=0,\ldots,5$, are $2,2,3,1,6,1$ and repeat. This proves the claimed congruence for all disjoint edits. Crossing chords with $(a,b,c)=(2,0,2)$ give $49$.

## Incident arcs

Delete the common endpoint $x$. The remaining sites still form an increasing order. Let $w_i=1$ when $x\to i$. Initially $w=0^*1^*$. A leading zero is a forced initial site and a trailing one is a forced final site, so trim both. For a nonempty word, the exact path count is
\[
 H(w)=1+\#\{\text{adjacent }10\}
     +\sum_{\substack{i<j\\w_i=1,\ w_j=0}}2^{j-i-1}.
\]
Indeed the sites before and after $x$ in a path form two increasing sequences. If the first after $x$ is $i$ and the last before $x$ is $j$ with $i<j$, the intervening sites can be assigned freely. The alternatives $j<i$ require an adjacent ascent $01$. These ascents, together with the possible paths beginning or ending at $x$, contribute $1+\#10$ by telescoping along the word. An empty trimmed word has height one. [Earlier binary-word path formula](../chanpak_endpoint_product_tournament_switch_20261202/README.md)

Flipping one bit on each side of the original boundary gives the word $1\,0^a1^b\,0$. For $a,b\ge1$ the formula gives $(1+2^a)(1+2^b)$. If either gap vanishes the word gives $1+2^{a+b+1}$. All these heights avoid seven.

Up to converse and reversing the site order, flipping two bits on the same side gives $1\,0^a1\,0^b$. At $b=0$ it trims to a single defect of height one or $1+2^a$. At $a=0$, $b\ge1$ its height is $3\cdot2^b-1$, prime to seven. Otherwise
\[
                       H=1+2^b-2^a+2^{a+b+1}.
\]
Put $u=2^a$, $v=2^b$ modulo seven. The value $1-u+(1+2u)v$ is nonzero for each $u,v\in\{1,2,4\}$. Indeed $u=1$ gives $3v$, $u=2$ would require $v=3$, and $u=4$ would require $v=5$. Thus every incident pair has path count prime to seven. Zero or one edit has height one or $f(t)$.

**The two small targets.** All displayed heights are odd. For 21 only nested or crossing chords remain possible. Their heights are nondecreasing in each gap. Any directed path on the old sites extends across an added site by insertion, and deleting the new site recovers the original path. In either layout a gap of at least three therefore gives height at least the smallest of the three heights at $(3,0,0),(0,3,0),(0,0,3)$, which is at least 27. For $0\le a,b,c\le2$, the nested heights up to 21 are $5,9,15,17$, and the crossing heights up to 21 are $5,9,13,15,17$. This excludes 21 and establishes the minimality of 49.

## Finite symbolic check

The following standard Python computation checks the 24-order sums as identities in all three nonnegative gap sizes. Every base in each coordinate is in $\{0,1,2,3\}$, including those in the expanded closed forms. The first four evaluations in each variable determine every coefficient by the invertible Vandermonde matrix on these four bases.

~~~python
from collections import Counter
from itertools import permutations, product

def polynomial(edges):
    result = Counter()
    for order in permutations(range(4)):
        def forward(i, j):
            return (i < j) ^ (tuple(sorted((i, j))) in edges)
        mandatory = [g for g in (1, 2, 3) if not forward(order[g-1], order[g])]
        eligible = [{g for g in range(5)
                     if (g == 0 or 2*order[g-1] < 2*t+1)
                     and (g == 4 or 2*t+1 < 2*order[g])} for t in range(3)]
        for mask in range(1 << len(mandatory)):
            omit = {g for j, g in enumerate(mandatory) if mask >> j & 1}
            bases = tuple(len(pool-omit) for pool in eligible)
            result[bases] += (-1)**len(omit)
    return {bases: count for bases, count in result.items() if count}

def f(t):
    return 1 + 2**t - (t == 0)
def nested(a,b,c):
    return 1-(b==0)+2**b+2**(a+c+1)*(3**b+2**(b+1)-1)
def crossing(a,b,c):
    return 1+2**(b+c+1)+2**(a+b+1)+2**(a+c+1)*3**b-(a==0)*2**c-(c==0)*2**a

for edges, formula in [(((0,1),(2,3)),lambda a,b,c:f(a)*f(c)),
                       (((0,3),(1,2)),nested), (((0,2),(1,3)),crossing)]:
    poly = polynomial(edges)
    assert all(max(bases) <= 3 for bases in poly)
    for a,b,c in product(range(4), repeat=3):
        assert formula(a,b,c) == sum(v*r**a*s**b*t**c
                                     for (r,s,t),v in poly.items())
for formula, expected in [(nested,{5,9,15,17}),(crossing,{5,9,13,15,17})]:
    assert {h for abc in product(range(3),repeat=3)
            if (h := formula(*abc)) <= 21} == expected
    assert min(formula(*abc) for abc in [(3,0,0),(0,3,0),(0,0,3)]) >= 27
assert crossing(2,0,2) == 49
# Literal apex paths independently check both incident forms and their boundaries.
def apex_paths(word):
    apex = len(word)
    def edge(i,j):
        if i == apex:
            return bool(word[j])
        if j == apex:
            return not word[i]
        return i < j
    return sum(all(edge(i,j) for i,j in zip(path,path[1:]))
               for path in permutations(range(apex+1)))

for a,b in product(range(5),repeat=2):
    if a+b > 4:
        continue
    opposite = [1]+[0]*a+[1]*b+[0]
    same = [1]+[0]*a+[1]+[0]*b
    opp_count = (1+2**a)*(1+2**b) if a*b else 1+2**(a+b+1)
    same_count = (f(a) if b==0 else 3*2**b-1 if a==0
                  else 1+2**b-2**a+2**(a+b+1))
    assert apex_paths(opposite) == opp_count and apex_paths(same) == same_count
~~~
