# Ten fixed exact seam upgrades protect one erasure in every order

After the trusted full mod-four tournament report, only the [cut/converse collisions](https://github.com/eliottcassidy2000/math/blob/662e7733223ab1826bb4468fe26d71473f6a6e08/research/tournament_mod4_seams_exact_binary_fibers_and_one_integer_read_20261215.md) need exact queries. The [five-set rigidity result](https://github.com/eliottcassidy2000/abstract-structures/blob/7c39afacc242b986dd6aebc11b9e9b7417a2acf1/abstract-concepts/tournament-mod-four-seams-optimal-exact-upgrades.md) prices faults on five labels. **New:** one erased exact query requires exactly ten fixed exact queries for *every* n≥5, even with repetitions allowed. One wrong exact reply (or two erased replies) requires exactly fifteen in every order. More generally, if each collision requires b≥2 distinguishing replies, then m≥4b+2 and m≥4b+popcount(m−b). This is a statement about the second stage alone.

## Codimension two and the missing Fourier unit

Represent cuts as V=F2^n/<1>, and denote by u_ab the weight-two character for the duad ab. A seam ab|cd distinguishes a collision exactly on the annihilator of L=span(u_ab,u_cd). This two-plane has two weight-two vectors and one weight-four vector. For a bank of m exact queries let f(x) be the number that distinguish cut x. Its normalized Fourier coefficients satisfy
```
f-hat(0)=m/4,
f-hat(α)=c_α/4 for α≠0,
```
where c_α is the number of the named planes containing α. Indeed the indicator of L^perp is the average of the four characters in L. To handle b distinguishing replies require f≥b pointwise. Thus m≤4b is impossible: m<4b fails the average and equality would make f constant despite f(0)=m.

Suppose m=4b+1. Then g=f−b is nonnegative and has mean 1/4. Every nonzero Fourier coefficient c_α/4 of g is at most its mean, so c_α is either 0 or 1. Let U be the span of the α with c_α=1. Equality with the mean means the corresponding character is +1 on the entire positive support of g. Therefore every character in U is +1 on that support, so **every nonzero vector in U** has c_α=1. Now the m disjoint triples of plane characters partition U−{0}, and exactly 2m of those characters have weight two. In particular, for r=dim U,
```
2^r = 3m+1 = 12b+4,
# weight-two vectors in U = 2(2^r−1)/3.
```

But weight-two characters within a subspace always form disjoint vertex cliques: if u_ab and u_bc belong, their sum is u_ac. With clique sizes s_i, their contribution to the span has dimension sum(s_i−1)≤r; hence their number is at most binom(r+1,2). For r≥5, 2(2^r−1)/3 exceeds binom(r+1,2) (check r=5 then induct). If b≥2, the displayed equality forces r≥5, a contradiction. When b=1 it instead forces r=4 and the tight five-set case. This argument allows repeated addresses and does not rely on restricting the board order.

## Exact fault consequences

- One erasure means b=2. The lower bound is ten. The complement of any clean five-schedule inside its fifteen five-label seams covers each restricted cut at least twice, with distinct addresses. Use that same bank inside any larger board. Thus **ten is exact in all orders**.
- One wrong integer reply, or two erasures, means b=3. The AntiGriesmer argument below gives the exact cost **15 in all orders**. Independently, simple counting already proves this in orders 5 through 12: among uniformly chosen cuts of balanced side size k=floor(n/2), one seam covers only
```
[binom(n−4,k)+2 binom(n−4,k−2)+binom(n−4,k−4)] / binom(n,k)
```
of the cuts. For each n=5,…,12 this fraction is less than 3/14. Counting diagnoses 14 (or fewer) as insufficient; all fifteen seams on a five-set suffice. At n≥13 this layer count no longer rules out 14, but the following argument does.

## AntiGriesmer closes the one-wrong-reply gap in all orders

List the three nonzero characters of each seam plane as binary code columns, keeping all multiplicities. There are 3m columns. For any cut x its Hamming weight on those columns is exactly 2(m−f(x)), since a nontrivial functional on a two-plane is one on exactly two of its three nonzero vectors. So that list is a binary anticode of maximum weight at most g=2(m−b).

The [AntiGriesmer argument from the Singer archive](https://github.com/eliottcassidy2000/math/blob/59534f504b8444c49df8feb3d8ad69405f6bc9e1/research/ramanujan_project11_singer_bank_antigriesmer_punctures_20261215.md) works for **multisets** of nonzero columns, not just projective sets. Choose a character evaluation u of maximum actual weight q≤g. Strip its q nonzero sites. On the remaining list, the weight of any other evaluation v is at most floor(q/2), because wt(v)+wt(v+u) is q plus twice the remaining weight. Recurse on that same multiset. When the residual maximum is zero there are no nonzero columns. Therefore
```
3m ≤ 2g−popcount(g) = 4(m−b)−popcount(m−b),
m ≥ 4b+popcount(m−b).
```
For b=3 and m=14, this would say 14≥12+popcount(11)=15, a contradiction. All fifteen seams on one five-set attain b=3 in any larger board, so the exact price is **15**, without repeats. The same bound shows m≥20 at b=4; if repeats are allowed, twenty attain it by four copies of the clean five-bank. This is a direct transfer of an arithmetic-read bound to tournament seams, not a new coding-theoretic inequality.

The [cap-six coordinate fault certificate](https://github.com/eliottcassidy2000/math/blob/22d5c0e7863e4a2d4ea1a89014fa7b90415bc24b/research/gilbreath_cap_six_wall_certificate_coordinate_fault_distance.md) shares the need for b=2e+s+1 distinguishing replies; the [rank-two CRT acquisition](https://github.com/eliottcassidy2000/math/blob/a0490c2cb58e3fd21c04313d908001f569fc5282/research/project11_restricted_frobenius_erasure_bank_two_three_prime_boundary.md) likewise uses fixed-bucket capacities; and the [tournament rigidity atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/7c39afacc242b986dd6aebc11b9e9b7417a2acf1/abstract-concepts/tournament-mod-four-seams-optimal-exact-upgrades.md) supplied the duad support invariant. This does not price errors in the mod-four stage or the separate adaptive exact-query problem.

```js
const C=(n,k)=>k<0||k>n?0:Array.from({length:k},(_,i)=>(n-i)/(i+1)).reduce((a,b)=>a*b,1);
for(let n=5;n<=13;n++){
  const k=n>>1, hit=C(n-4,k)+2*C(n-4,k-2)+C(n-4,k-4);
  console.log(n,hit,Math.round(C(n,k)),Math.ceil(3*C(n,k)/hit-1e-12));
}
```
