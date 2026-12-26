# Two protected Collatz directions: exact thin-strip word count and mixing obstruction

This addresses a different conditioning from the single-direction proper-prefix protected Fourier mixing theorem. A forward word and its separately reversed-forward word may each be required to have nonexpanding accumulated division slope relative to multiplication. Their simultaneous protection can destroy the active switch supply even though either one alone costs only polynomial probability.

Let λ=log_2 3, k≥1, positive integral gaps e_i of total n, G_j=Σ_{i≤j}e_i. Forward slope protection at all prefixes is G_j≤λj. Protection for the reversal is n−G_j≤λ(k−j). Thus both together are exactly
    λj−δ ≤ G_j ≤ λj,   δ=λk−n≥0, 0≤j≤k.
Every such word admits arbitrarily large positive physical starts in the correct dyadic residue cylinder, separately for each direction. Slope protection ensures no strict drop below that direction's own start; it does not require the two starts to coincide and does not establish a positive cycle.

## Width below one

Write f_j=floor(λj), u_j={λj}. For 0≤δ<1 necessarily n=f_k and δ=u_k. Each G_j has at most one integer value f_j, and that value is legal iff u_j≤u_k. Consequently the count is exactly 1 if u_k is a record high among u_1,...,u_k, and 0 otherwise. The unique word is f_j−f_(j−1)∈{1,2}, i.e. the mechanical word. Irrational rotation gives infinitely many record highs approaching 1. Thus at infinitely many near-critical exact totals the double-protected word distribution has a SINGLE atom.

## Width just above one: independent exact swaps

Put α=λ−1∈(1/2,1), β=1−α=2−λ. For 1<δ<1+β, n=f_k−1, δ=1+u_k and 0<u_k<β. Assume n≥k; the excluded small cases cannot be positive compositions. Write G_j=f_j−h_j, h_j∈{0,1}. The second choice is permitted precisely at sites j with u_j≤u_k. Endpoints h_0=0,h_k=1. Since u_k<min(α,1−α), no two eligible positive sites are adjacent. At an eligible j, its previous fractional position is u_j+1−α and the step in f is 2; if j<k, the next step is 1. Thus changing h_j from 0 to 1 replaces exactly the disjoint adjacent pair (2,1) by (1,2). Every allowed interior choice is independent, and the endpoint h_k=1 decreases its last gap from 2 to 1. All gaps remain positive.

If
    A(k)=#{1≤j<k: u_j≤u_k},
the exact double-protected word count is 2^A(k). Uniform irrational-rotation discrepancy implies A(k)/k=u_k+o(1) for this moving threshold. At record-low u_k→0 there are again infinitely many unique words, now at n=f_k−1. If u_k stays bounded below, there is a genuine linear bank of disjoint switches, but only one block type is guaranteed. Neither the two-determinant contraction nor a uniform lower bound on switch count follows on the entire double-protected slice.

This proves a sharp obstruction to extending one-direction mixing uniformly to two-direction protection: on a singleton subsequence any nontrivial fixed modulus has total variation 1−1/M² from uniform on a pair of residues (at least one fixed-pair atom has that discrepancy). This does not contradict the one-direction theorem, or the proper-prefix near-supercritical extension; here both full slope conditions are imposed and δ≥0.

## Exact replay

Fractional comparison is integer arithmetic: u_j≤u_k iff 3^j 2^f_k≤3^k 2^f_j. Eligibility for second clause u_k<β is 3^(k+1)<4*2^f_k. A dynamic count on permissible cumulative integers verifies 707 cases for k≤500, including all 500 width-below-one cases and 207 width-just-above-one cases with n≥k. 124750 exact comparisons. Record high sites through 3000: 1,3,5,17,29,41,94,147,200,253,306,971,1636,2301,2966; record lows through 500: 1,2,7,12,53,359.

```python
P=[3**j for j in range(501)]
f=[x.bit_length()-1 for x in P]
D=[1<<j for j in f]
cases=checks=0
for k in range(1,501):
 A=0
 for j in range(1,k):
  A+=P[j]*D[k]<=P[k]*D[j];checks+=1
 for off in (0,1):
  n=f[k]-off
  if off and (3*P[k]>=4*D[k] or n<k):continue
  dp={0:1}
  for j in range(1,k+1):
   nxt={}
   for g in range(max(0,f[j]-2),f[j]+1):
    if g>n or (1<<(n-g))>P[k-j]:continue
    v=sum(c for h,c in dp.items() if g>h)
    if v:nxt[g]=v
   dp=nxt
  assert dp.get(n,0)==(int(A==k-1) if not off else 1<<A)
  cases+=1
assert (cases,checks)==(707,124750)
```

## Connections and scope

- [Fixed-total joint mixing](https://github.com/eliottcassidy2000/each-problem/commit/9bb465fa96c03208f88dcfac33435ea1b434755d) permits both numerator reads but imposes only exact total; one-direction ballot protection keeps many unrestricted switches. The thin *double* corridor is a distinct population.
- [Ballot diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5) and [first termination](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e) retain a named first-hit carrier.
- [Singular paired numerator lifts](https://github.com/eliottcassidy2000/math/commit/10d892139af6cdf936ae5b35fbcad7489f469dbe) count free residue variables; the mechanical word and sparse independent switches give a concrete physical word restriction that can remove that freedom. No new Collatz or Gilbreath solution is implied.
