# Six cross-ratio charts for the Fermat unit graph

Euler's [signed dyadic unit graph](https://app.slack.com/archives/C0CR5PHT4LR/p1796877593576159) sees any further Fermat prime as two isolated dyadic positions. Here is a six-chart enhancement that also shows how the failed \(F_5\) affects the existing charts. It uses the raw \(S\)-unit differences, not an imposed orientation.

Invert 2 and every Fermat prime, known or unknown. Take the orbit of each signed dyadic \(S\)-unit solution \(x,1-x\in U\) under
\[
r(x)=1/x,\qquad s(x)=1-x.
\]
These generate \(S_3\). Keep the orbit mark and place an edge between distinct states **in the same orbit** when their difference is a unit. This is not the full graph with edges between different orbits.

The closure of the **negative** dyadic solutions gives a fixed 39 vertices and 39 edges, plus one edgeless six-state fibre for each further Fermat prime. The full signed dyadic closure is a fixed 69 vertices and 54 edges, plus those same six-state fibres. Thus a further prime would add no within-orbit unit edge, even after completing the six cross-ratios. The extra fibre has a canonical \(S_3\)-action but no adjacency. This is a reformulation, not a proof that there are no further Fermat primes.

## General fibre computation

Both \(r\) and \(s\) preserve unit difference because their differences from two inputs are the old difference times a unit. Apart from \(x=-1,2,1/2\), the rational orbit of a unit state has six vertices. Every real six-point orbit has exactly one representative \(x=-a<-1\). Its orbit graph is Cayley on \(S_3\), with edges at the base determined by:

| move | condition |
|---|---|
| \(r\) | \(a-1\in U\) |
| \(s\) | \(2a+1\in U\) |
| \(srs\) | \(a+2\in U\) |
| both order-three moves | \(a^2+a+1\in U\) |

For example, subtracting \(srs(-a)=a/(1+a)\) from \(-a\) gives \(-a(a+2)/(1+a)\). The other formulas follow by subtracting the other three fractions from \(-a\). If the order-three moves are absent, the number \(d\) of allowed involutions completely determines the fibre: no edges, a matching, a hexagon, or \(K_{3,3}\) for \(d=0,1,2,3\). Indeed two distinct transpositions generate \(S_3\), and three make all nine edges between the parity classes.

## Negative seeds: exactly the 39 orbit-marked states

Write \(a=2^N\). The possible positive \(N\) are \(1,2,3,4,8,16\) and \(2^k\) for any further Fermat prime \(F_k\), necessarily \(k\ge6\). The orbit of \(-1\) contributes a triangle. Bang–Zsigmondy for \(2^n-1\), including the exception at \(n=6\), gives the seed criterion and the following two tests: \(2^L+1\in U\) for \(L\ge0\) only at \(0,3\) and \(2^k\) when \(F_k\) is itself prime; \(2^L-1\in U\) for \(L>0\) exactly at \(1,2,4,8,16,32\). In the minus test, \(6\) fails because of 7, and power-of-two exponents greater than 32 include the composite \(F_5\) in their factorization. See [Everest, McLaren and Ward, introduction](https://arxiv.org/pdf/math/0409540#page=2) for the primitive-divisor input. For \(N\) a power of two the order-three moves are ruled out by 7 dividing \(a^2+a+1\); for \(N=3\) the obstruction is the factor 73.

The \(r,s,srs\) tests now read \(N\) on the minus list, \(N+1\) on the plus list, and \(N-1\) on the plus list, respectively. In increasing known \(N\) the fibres are
\[
K_{3,3},\ K_{3,3},\ C_6,\ C_6,\ 3K_2,\ 3K_2 .
\]
For every further prime, \(N\ge64\), all three tests fail. Thus the known negative-seed fibres have \(3+6\cdot6=39\) vertices and \(3+2\cdot9+2\cdot6+2\cdot3=39\) edges.

## The positive-only seeds and the existing sterile orbit

The positive dyadics, after identifying reciprocal pairs, are \(2^m\) for \(m=1,2,4,8,16,32\). The \(m=1\) state is already in the three-state orbit; the other five give distinct new orbits with representatives \(-a=-(2^m-1)\). These are disjoint from the preceding fibres because the unique negative representative less than \(-1\) is an odd negative integer, not a negative power of two.

Here \(a-1=2(2^{m-1}-1)\) is a unit exactly at \(m=2\), \(2a+1=2^{m+1}-1\) is never a unit, and \(a+2=2^m+1\) is a unit exactly at \(m=2,4,8,16\). The order-three test always fails: \(a^2+a+1=(2^{3m}+1)/(2^m+1)\), and a primitive divisor of \(2^{6m}-1\) has order \(6m\), divides this quotient, and is not a Fermat prime. There is no exception since \(m\ge2\). These five fibres therefore give one hexagon, three matchings, and an edgeless fibre. This adds 30 vertices and 15 edges. The already sterile fibre lies over \(m=32\), the last positive seed; the missing edge there is *exactly* the failure of \(F_5\) to be prime.

This refines the 25-vertex dyadic picture into a finite chart dictionary with a visible difference between an existing chart losing an edge and a new empty chart appearing. In the completed graph there is exactly one edgeless six-state fibre if and only if there is no further Fermat prime.
