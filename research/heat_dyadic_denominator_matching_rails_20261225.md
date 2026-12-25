# Dyadic heat denominators: exact deep rails and a universal residual interval

2026-12-25. Continuation of the [monic heat trace denominator](https://github.com/eliottcassidy2000/each-problem/commit/4309113f48582ad0f3d9c89456e3df72998cd840). Let n>=3, N=binom(n,2), m=floor(n/2), K=N-m and f=v2(n!)=m+v2(m!). For y=a/b in lowest positive terms with a,b of opposite parity, let D be the least common denominator of the unlabeled heat matrix. Put e=v2(b). Then
```
K e + N - f <= v2(D) <= K(e+1).
```
This narrows the earlier residual interval from length N to length v2(m!). The lower bound is attained as the exact denominator in the deep rails stated below. The formula v2(D)=K e+N-f for *all* opposite-parity a,b remains a conjecture at arbitrary n.

## 1. A sharp transitive-row lower bound for every rational time

For the transitive board T, its diagonal heat entry sums over all n! total orders. Write U=b+a and V=b-a (both odd), r=V/U. The numerator over (2b)^N is
```
U^N sum_(pi in S_n) r^inv(pi) = U^N product_(j=1)^n (1+r+...+r^(j-1)).
```
The odd j factors are odd. For even j, the elementary 2-adic lifting law gives v2(1+...+r^(j-1))=v2(r+1)+v2(j)-1=e+v2(j), because r+1=2b/U. Therefore the numerator valuation is exactly f+me, and this one physical entry has denominator valuation K e+N-f. This lower bound holds independent of the rest of the matrix.

## 2. Universal projector divisibility by 2^m

Write A_k(T,U) for 2^N times the degree-k invariant Walsh projector entry. We show v2(A_k)>=m for every entry (zero allowed).

For any fixed unordered support S of k arcs and signed tournament T, define its raw relabeling sum R_S(T)=sum_(pi in S_n) chi_S(pi T). Expand each sign as 1-2 times its negative indicator. A j-edge subset term is a count of permutations satisfying j oriented incidence constraints, multiplied by (-2)^j. The constraints touch at most 2j vertices; once their images are fixed, all permutations of the remaining vertices contribute equally. Thus the count is divisible by (n-v)! for its v<=2j touched sites. When j<=m,
```
j+v2((n-v)!) >= j+v2((n-2j)!) >= m.
```
When j>m the factor 2^j alone suffices. Therefore every R_S(T) is divisible by 2^m, no assumption on the graph of S.

Now partition degree-k supports into signed permutation orbits. If a support stabilizer reverses its monomial sign, its invariant projection vanishes. Otherwise let h=|Stab(S)| and Q_S be its signed orbit sum, so R_S=h Q_S. The numerator A_k(T,U) is the sum over these invariant orbits of
```
h Q_S(T) Q_S(U) / |Aut(U)|.
```
All tournament automorphism groups have odd order, so the last divisor is a 2-adic unit. If t=v2(h), each Q is integral and has valuation at least max(0,m-t). The whole orbit contribution has valuation >= t+2 max(0,m-t)>=m. Summing proves the claim.

Hence in H(a/b)=sum_k y^k A_k/2^N (k<=K) the common 2-primary denominator is at most 2^(N-m+K e), as asserted. The odd-primary contribution remains exactly b^K from the earlier monic trace theorem.

## 3. Exact deep rails (all orders)

If b is even and e>=v2(m!), then
```
v2(D)=K e+N-f.
```
For every k<K, the numerator of y^k after clearing b^K and 2^N gains at least e(K-k), so its valuation is >=m+e>=f. At k=K the sole invariant support orbit is the complement of a perfect/near-perfect matching. Its stabilizer has order 2^m m!, of 2-valuation f, so its contribution has valuation >=f. This proves the matching upper bound.

There is an alternative logarithmic threshold e>=5(1+floor(log2 m)) for the same conclusion (use the smaller of the two sufficient thresholds). For k=K-l, l>=1, a nonvanishing support's complementary graph has m+l edges and at most one isolated vertex. If it has t isolated-edge components, the other components use at most three times their loss 2 edges minus vertices; indeed a connected component of v>=3 vertices has >=v-1 edges, so loss>=v-2 and v<=3(v-2). Total loss <=2l+1; therefore t>=m-3l-2>=m-5l. The complementary graph stabilizer (also the support stabilizer) contains a wreath product of order 2^t t!, so each orbit contribution has valuation at least t+v2(t!). Its deficit below f is <=(m-t)(1+floor(log2 m)) <=5l(1+floor(log2 m)). Multiplication by b^l pays exactly that deficit for the claimed e.

If a is even and b odd, write u=v2(a). Exact v2(D)=N-f holds as soon as
```
u >= min(ceil(v2(m!)/2), 1+floor(log2 m)).
```
Indeed k=0 is class size and already divisible by 2^f, k=1 is absent, and for k>=2 the universal m bound suffices if 2u>=v2(m!). Alternatively for k<=m the support stabilizer contains permutations of its >=n-2k isolated vertices, so its valuation is >=(m-k)+v2((m-k)!). The deficit below f is at most k(1+floor(log2 m)), directly paid by y^k; for k>m the same threshold is more than enough even without a stabilizer.

## 4. Exhaustive small-order evidence and a concrete stronger target

Exact Krawtchouk orbit-summed numerators A_k were computed for every pair of the 2,4,12,56 classes at n=3,4,5,6 (all possible k). They are ALL divisible by 2^f, stronger than the universal proof in Section 2. Therefore the conjectured formula is proved for every rational opposite-parity a,b through n=6, not only some sampled heat times. Random pairs at n=7 (2,000) and n=8 (500) also passed this stronger test, but these are not full censuses. For q=(a,b)=(2,3),(1,2),(1,4), the exact dyadic exponents at n=3,4,5,6 are respectively (2,4,6), (3,7,11), (7,15,23), (11,23,35).

Reproduction: enumerate labeled masks by their isomorphism orbits using all vertex permutations. For each representative T and target orbit U histogram the Hamming distance d over its labeled masks. Then A_k=sum_d histogram(d) K_k(d), with K_k(d)=sum_i (-1)^i binom(d,i)binom(N-d,k-i). Check v2(A_k)>=f. The transitive-diagonal formula supplies sharpness. The stronger all-order target is precisely this divisibility of the integral invariant projector read, not another numerical heat trace example.

## Archive lenses
- [Projector versus conductor denominator](https://github.com/eliottcassidy2000/math/commit/5edc5b3fcaa0156e44f7ba638c295361b2921d7b): the spectral projector lattice is the remaining object.
- [Scaled heat cancellation](https://github.com/eliottcassidy2000/math/commit/305aae7d6931f4f18460dd2b7481e943918aac3a): the valuation must be charged to the literal orbit sums.
- [Mumford projector and monic heat trace](https://github.com/eliottcassidy2000/each-problem/commit/4309113f48582ad0f3d9c89456e3df72998cd840): odd-primary is already exact; dyadic residue comes from vertex relabeling and matching complement support.
- [Signed heat observer field](https://github.com/eliottcassidy2000/math/commit/f8355d44ca99c03e721ae8e3d451f742ff6f39c3): field recovery and an integral lattice denominator are different observables.

No arithmetic-shtuka or global number-theoretic claim.
