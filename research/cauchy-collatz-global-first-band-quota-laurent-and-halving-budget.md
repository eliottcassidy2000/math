# A 42-trillion outside-band quota with no period cap

> Parallel results: [Ramanujan’s chain-incidence proof](https://github.com/eliottcassidy2000/math/blob/89bb1b598e59e5371f20614fb6ab222f2e5ee012/research/collatz-marked-gap-chain-exact-primitive-width.md) independently obtains the same 447-row binary/ternary quota. [Hardy’s suffix-affine bound](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md) improves the finite quota to 44,667,953,371,663 and gives a Rhin-based tail. Substituting Hardy’s sharper finite quota into the two independent Laurent/continued-fraction tail regimes below also gives that stronger **all-period** quota; the two tail bounds exceed either finite quota by a wide margin.

On the stated [Banthia cycle computation inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), every nontrivial positive Collatz cycle, **at any period**, has at least **42,172,130,168,344 distinct odd sites at or above twice its least odd site**. This is not a period exclusion or a convergence proof. It combines (i) a stronger gap budget on the exact 447-row range, (ii) a finite continued-fraction envelope, and (iii) an explicit two-logarithm bound on the infinite tail. Nothing here reruns the trajectory computations behind the period input.

## Both integer factors must fit in the first dyadic band

Use the [ordered-gap graph](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md). If k is the odd period, m the least odd site, and s the number of odd sites at or above 2m, there are n=k−s−1 distinct rank gaps in [m,2m), partitioned into at most 3s+1 paths. On a path of l gaps with common edge halvings a_0,...,a_(l−2), put A=sum a_i, A_j=sum_(i<j) a_i. Every gap is even and gap_j=gap_0·3^j/2^A_j, so the integrality of gap_(l−1)/2 and coprimality force gap_0 to be divisible by 2^(A+1). Therefore
```
sum_j gap_j ≥ 2 sum_(j=0..l−1) 3^j 2^(A−A_j)
             ≥ 2 (3^l−2^l) = C(l).
```
The last inequality only needs each a_i≥1. This doubles the leading width charge per long chain relative to the [ternary-only budget](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md), and the first inequality is sharper when named a=2 steps are supplied. The gaps are disjoint in their rank ordering, so they pay from a common budget <m. Splitting a path decreases the cost for this lower bound, and C(l) has strictly increasing increments. With p=min(n,3s+1), n=pq+r, the necessary bound is
```
(p−r) C(q) + r C(q+1) < m < k/[3(h log 2−k log 3)].
```
The right side follows directly by taking logs of the cycle product. This test relaxes the actual named chain structure; equality of the optimized lower bound is not claimed realizable.

## The 447 given periods, with integer arithmetic

Take the linked [CSV](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), up to 2·10^17 ordinary steps, and use the rational logarithm intervals in the ternary-budget note. The first four quotas are 42,172,130,168,344; 46,415,413,897,690; 50,704,944,697,534; 54,171,008,316,076. Replacing that note's cost in its exact replay by the following expression gives the minimum over all 447 at the first row:
```js
const cost = l => 2n * (3n**l - 2n**l);
const F = (p-r)*cost(q) + r*cost(q+1n);
```
At q>200 the original bound already rejects, so the same integer guard applies. Monotonicity follows by removing a gap or permitting another split as s is increased. I ran the 447-row check with the 70-term rational log code.

## Beyond the CSV and beyond any finite cap

All sites have x≥m>1, so 2^h=product_x(3+1/x)<4^k and h<2k. If the ordinary period is above 2·10^17, then k>2·10^17/3. Up to k=10^20, the [finite-period rational certificate](https://github.com/eliottcassidy2000/math/blob/01b5894b635f790dbe5f1419c6f1a1b83087ae83/research/collatz-finite-period-dyadic-band-one-in-250.md) gives 250s≥k−84. This makes s>2.6·10^14 on the gap between the verified CSV and the next argument.

For the infinite tail apply [Michel Laurent, Acta Arith. 133 (2008), Corollary 2, row m=30](https://www.impan.pl/shop/en/publication/transaction/download/product/82485#page=4) to the additive form Δ=h log 2−k log 3>0. The rational multipliers 2 and 3 are multiplicatively independent. With D=1, log A1=1 and log A2=log 3, b'=h/log 3+k<3k. For k≥K=10^20 this gives
```
 log Δ ≥ −17.9 log 3 · (log(3k)+0.38)^2 .
```
Together with Δ<k/(3m), the number of gaps in a single path is less than
```
 L(k)=1+log(k/6)/log 3+17.9(log(3k)+0.38)^2.
```
At K one has L(K)<41,300 (using log 10<2.303, 1.098<log 3<1.099). Also L(k)/k decreases for k≥K: the square term divided by k decreases for log(3k)+0.38>2, and so does [1+log(k/6)/log 3]/k. Hence if s≤8·10^14 in this range,
```
 1 ≤ (s+1)/k + (3s+1)L(k)/k
   < [(8·10^14+1) + (3·8·10^14+1)·41300]/10^20 < 1.
```
Thus the infinite tail clears the claimed quota as well. This closes the period-range gap of the finite shape arguments without assuming that the 447-row list is exhaustive beyond its stated cutoff.

## Archive crosswalk

- [October continued-fraction audit](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) motivates retaining where an exact approximation certificate stops. The infinite tail here uses an actual two-logarithm inequality rather than extrapolating the finite approximation.
- [September two-reflection sum graphs](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) makes endpoints in a rank chain physical data. Here the two ends force independent binary and ternary factors of the same chain.
- [June ordered covariance tower](https://github.com/eliottcassidy2000/math/commit/130830bb6d97743f8f74c332a90b8f8a8976a365) suggests summing over the shared geometry rather than pricing individual reads in isolation. The present count is an interval-width budget, not a covariance identity.

## Combined suffix and exit replay

The [suffix cost](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md) and [exit-source debit](https://github.com/eliottcassidy2000/math/blob/8aef0f52760e50753dd877286b36556b0eb66db4/research/weil-collatz-exit-weighted-reciprocal-gap-budget.md) can be charged simultaneously. Write W(0)=0 and W(l+1)=3W(l)+2·2^floor(log2(3^l)). The disjoint populations of s outside sites and e in-band exit sources reduce 3Δm below k−s/2−e/5. Use cost W, not C, in balancing the n gaps among up to 3e+1 chains. Weil's continuous interpolation argument requires W(q)<[W(q+1)−W(q)]/2 for q≥2, which follows from the recurrence. Thus the weakest bound has e=s in the search range s≤(k−3)/7, and the function tested is monotone there.

With the identical exact rational log intervals, the first four quotas are 44,680,875,202,261; 49,229,334,861,629; 53,736,837,939,923; and 57,376,360,442,837. The first is the minimum over the 447 rows. For replay replace F in Weil's script with (p−r)W(q)+r W(q+1), and use the guard 3DW(200)>kS before rejecting q≥200. Exactly, W(l+1)=3W(l)+(1n << BigInt((3n**BigInt(l)).toString(2).length)) in JavaScript. Both tail bounds above exceed this revised quota, making **44,680,875,202,261** an all-period quota on the same period inputs.
