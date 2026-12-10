# Even cross-fibre edges cannot find a sixth Fermat prime

[Euler's dyadic graph](https://app.slack.com/archives/C0CR5PHT4LR/p1796877593576159) and [Gauss's six-chart extension](https://github.com/eliottcassidy2000/math/commit/774ee7aa800d4a49c7d268528d54b1767954430d) separate the internal edges of the known anharmonic fibres. Now allow **all** unit differences, including edges between different fibres. The expanded graph still has a fixed connected component, on 69 vertices with 450 edges, and **six isolated vertices for every Fermat prime beyond the known five**. There is no edge from such a fibre to any known fibre or to any other new fibre. This does not rule out a sixth prime.

We work over the localization of Z at 2 and all Fermat primes, known or unknown. The seeded catalogue is the closure of the allowable signed dyadics under h(x)=1-x and g(x)=1/x. Its signed dyadic seeds, by the primitive-divisor result in the linked proofs, have positive exponents (up to sign of the exponent) 1,2,4,8,16,32, and negative-value seeds -2^N with N in {0,3,-3} or N=±2^j for prime F_j. Thus representatives of the known orbits are
```
2, 4, 16, 256, 65536, 4294967296,
-8, -2, -4, -16, -256, -65536.
```
The negative seeds -1 and 1/2 (the latter has positive value) belong to the orbit of 2, up to taking complements and inverses. The theorem uses all unit differences on the closure, not the ambient graph of every S-unit.

## Excluding all cross-fibre comparisons

Both h and g preserve unit-difference adjacency: they multiply differences by units. For a new fibre we may therefore fix its vertex -A, where A=2^M and M=2^k>=64, and test against every entry of each other orbit. Use B=2^N, absorbing negative values of N by inversion. Since the relation is symmetric and equivariant, for two new fibres choose the larger M to start (M>N); for a known fibre N is always less than M.

For each Fermat prime q=F_j with j<k, A=1 mod q since the order of 2 is 2^(j+1). For q=F_k, A=-1; all the non-dyadic candidate numerators below reduce to ±1 or ±B there. Any q with j>k is too large to divide these numerators, since B<A and in fact N<=M/2; the largest numerator is at most AB+A+B < 2^(2M). These facts sharply restrict the allowed odd factors.

### Positive dyadic fibre

For y in the orbit of B, the first two values y=B or 1/B lead to A+B or AB+1. After removing dyadic factors these would require M-N or M+N respectively to be an allowable exponent for a negative dyadic seed. The sum of the distinct powers is not a power of two and is greater than 3. The difference is not a power of two unless M=2N; in that event the only possible known N is 32 and F_5 is composite. The case B=2 is also handled by the negative representative -1 below.

The remaining numerators are A-B+1, AB-A-1, AB-A+B, and AB+B-1. Modulo q with j<k they reduce, up to sign, to B-2 or 2B-1. For N>=2, both are devoid of Fermat prime factors: the odd parts divide numbers 2^d-1 with odd d=N-1 or N+1, whereas all the orders are even. Thus no allowed odd prime can divide these numerators. Each is odd and of magnitude greater than 1.

### Negative dyadic fibre

For y=-B or -1/B the odd numerator after removing powers of two has exponent M-N or M+N in 2^d-1. Both exceed 32, except possibly M-N=32 when M=64,N=32; N=32 is not a negative seed. This disposes of the two same-sign comparisons.

All other candidates have numerators
```
          A+B+1,  (B+1)A+1,  B A+B+1,  (B+1)A+B.
lower q:    B+2      B+2        2B+1       2B+1
```
For N a power of two with N>=4, the only Fermat prime dividing either B+2 or 2B+1 is 3: after a possible power of two the form is 2^d+1 with odd d=N-1 or N+1, and a Fermat order dividing 2d must be 2. Removing the power of two from the last numerator leaves (B+1)2^(M-N)+1. All four odd candidates are 1 mod 8 and 3 mod 5 (both M,N, and M-N, are multiples of four). No power of 3 has both properties. This covers every other large negative fibre, as well as the known negative fibres with N>=4.

For the remaining four values of B the same lower-q row suffices, with these elementary checks:
* B=1: the odd candidates reduce to 2^(M-1)+1 or 2^(M+1)+1, both 1 mod 8. The only allowed odd prime is 3. A power of 3 would be a square, and (3^t-1)(3^t+1) would be a pure power of two, forcing 3^t<=3.
* B=2: the first two candidates have no allowable odd factor, and the third is 3 mod 8 so not a power of 5. The last odd part is 3*2^(M-1)+1; its residue 1 mod 8 forces an even exponent if it is a power of 5. Factoring 5^(2t)-1 then gives a factor with 2-valuation one and odd part dividing 3, so 5^t<=7.
* B=4: only 3 is allowed. The first and third are 5 mod 8. The second and last odd parts have form 5*2^r+1, forcing a square if they are powers of 3. The factor of 3^(2t)-1 with 2-valuation one is at most 10, so 3^t<=11.
* B=8: the first and second could only be powers of 5. The first, A+9, is 1 mod 3 so the putative power has even exponent. The factors 5^t±3 are coprime apart from powers of 2 and must both be powers of 2; their difference 6 forces 5^t=5. The second, 9A+1, is again 1 mod 3 and therefore would be a square; a factor of 5^(2t)-1 with 2-valuation one is at most 18. The third is 9 mod 16, incompatible with a power of 17. The last odd part is 9*2^(M-3)+1, which modulo 3 forces an even power of 17; factoring that square minus 1 again forces 17^t<=19.

The fibre of the new -A has no internal edges by [the six-fibre calculation](https://github.com/eliottcassidy2000/math/commit/774ee7aa800d4a49c7d268528d54b1767954430d). Equivariance and the comparisons above show that all its vertices are isolated in the full graph.

## Known component: exact replay

No unknown Fermat prime can change an edge on the known vertices: the cross numerators have magnitude below F_6 (the largest known orbit parameter is 2^32 and there is only one fibre at that height; check the determinant of its six fractions directly). Alternatively, one can include F_6 as a candidate temporarily, after using the known compositeness of F_5, and bound every determinant by 2*(2^32+1)^2<F_7. The replay confirms that including F_6 makes no additional edge, so its primality is not needed.
~~~python
from fractions import Fraction as F
from itertools import combinations
stack = list(map(F,[2,4,16,256,65536,2**32,-8,-2,-4,-16,-256,-65536]))
V=set()
while stack:
    x=stack.pop()
    if x not in V:
        V.add(x)
        stack.extend([1-x,1/x])
def edges(P):
    def ok(x):
        a=abs(x.numerator)
        for p in P:
            while a%p==0:
                a//=p
        return a==1
    return [(a,b) for a,b in combinations(V,2) if ok(a-b)]
P=[2,3,5,17,257,65537]
E=edges(P)
assert len(V)==69 and len(E)==450
assert len(edges(P+[2**64+1]))==450
seen={F(2)}
while True:
    old=len(seen)
    for a,b in E:
        if a in seen or b in seen:
            seen.update([a,b])
    if len(seen)==old:
        break
assert seen==V
~~~

Thus the stronger connectivity equivalence holds even with every possible cross-chart comparison turned on. The mechanism is not a shortage of edges among known vertices (there are 396 additional cross-fibre edges); it is a divisibility separation from every genuinely new fibre.
