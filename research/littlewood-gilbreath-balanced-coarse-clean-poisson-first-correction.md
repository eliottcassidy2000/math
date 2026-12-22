# Balanced coarse clean banks: Poisson failure and first correction at every fixed weight

Fix s≥2 and let K be a multiple of r=s+1 tending to infinity. In the [all-weight clean model](https://github.com/eliottcassidy2000/math/blob/88bde18e7a77da8872fc112f4c38401ca4045eac/research/littlewood-gilbreath-coarse-all-weights-fault-frontier-and-two-component-count.md), K possible high slots have known weight s (or K−s), and the optimal read count is K−K/r. Every successful optimum has K/r tree components with exactly r prefix vertices each. Among all named forest banks of this *balanced component profile*, the fraction that decode the entire latent word is

    exp(−s) [1 − (s+s²/2)/K + O_s(K^−2)].

This is a complement to [Parmenides's single-high correction and Lagrange's cumulant census](https://github.com/eliottcassidy2000/math/blob/74a34108046079edbd1217290f0875223d0ed404/research/lagrange-gilbreath-coarse-single-high-clean-banks-noncrossing-cumulants.md). The s=1 case differs at first order because a union of two blocks contributes another e⁻¹/K obstruction. The present result prices fixed weight reconstruction with arbitrary physical interval lengths, not actual-prime apex-only decoding.

All set partitions into r-blocks carry the same number of physical tree lifts: r^(r−2) for each nonroot block, and 2(r+1)^(r−2) for the root block. Thus uniform balanced physical forest banks induce the uniform set partition and the fraction may be computed on the latter.

## The adjacent-obstruction factorial moment

Let X count neighboring cyclic positions that lie in the same block. A successful partition must have X=0: a component with even one adjacent pair has at most r−1 runs, giving a forbidden cut. For m fixed (and uniformly up to O(log K)) we establish

    E binom(X,m) = s^m/m! [1 + {m − m(m−1)/2}/K + O_s((1+m)^4/K²)].

For m=0 use 1. A selected family of m cyclic adjacency edges consists of runs of consecutive selected edges. A run of length l asks that l+1 distinct vertices lie in the same r-block.

**Disjoint edges.** The number of selections with m disjoint edges is K/(K−m) times binom(K−m,m). Its expansion is K^m/m! [1−(3/2)m(m−1)/K+O(m^4/K²)]. Put c=K/r. The probability that m specified pairs all have common block labels is computed by grouping the m pairs according to which blocks contain them. If every pair uses a different block, it is

    (c)_m (r)_2^m / (K)_(2m).

If exactly two pairs use the same block and all others different, the extra term is

    binom(m,2)(c)_(m−1)(r)_4(r)_2^(m−2)/(K)_(2m),

zero for r=3. Here (a)_b is a falling factorial. Their combined expansion is (s/K)^m [1+{m+m(m−1)/s}/K+O_s((1+m)^4/K²)]. To bound higher mergers, group the m specified pairs by their chosen block. A pattern with j mergers has at most m^(2j) choices (join pairs of initially singleton groups), and relative to the all-distinct base each merger costs at most C_r/K for m≤O(log K), by the bounded block factorial weights and (c)_(m−j)/(c)_m. Summing j≥2 gives O_r(m^4/K²). Thus the contribution from disjoint edge selections is

    s^m/m! [1+{m+m(m−1)(1/s−3/2)}/K+O_s((1+m)^4/K²)].

**Exactly one adjacent pair of selected edges.** There is one run of length two and m−2 isolated edges. The number of selections is K^(m−1)/(m−2)! times 1+O(m²/K). The all-distinct-block contribution to their probability is asymptotic to s^(m−1)(s−1)/K^m, with relative O_s(m²/K); collisions of their run blocks cost another O_s(m²/K) by the same merger bound. Their factorial moment contribution is therefore

    s^m/m! [m(m−1)(s−1)/(s K)+O_s((1+m)^4/K²)].

**All other selections.** With m−j runs, j≥2, their count is at most K^(m−j)/(m−j)! times binom(m−1,j), by choosing run starts and positive lengths of sum m. Reveal the random partition labels on the used vertices, starting each run at an arbitrary site and then exposing its constraint vertices; each of the m same-block requirements has conditional probability ≤s/(K−2m). Hence these terms relative to s^m/m! are bounded by exp(O_s(m²/K)) times Σ_(j≥2)(m²/K)^j, which is O_s(m^4/K²). Adding the first two contributions gives the claimed coefficient because 1/s−3/2+(s−1)/s=−1/2.

Inclusion-exclusion with consecutive Bonferroni truncations at m≈log K gives a tail o(K⁻²): the bound E binom(X,m)≤s^m/m!·exp(O_s(m²/K)) also follows by choosing arbitrary adjacency edges and revealing their run constraints. The expansion errors have absolutely summable majorant s^m(1+m)^4/m!, so

    P(X=0)=exp(−s)[1−(s+s²/2)/K+O_s(K⁻²)].

## All other component-necklace cuts are lower order

If X=0, a singleton component cut has exactly 2r transitions. A bad union must contain at least two complete blocks, as must its complement. Choose the smaller physical shore; its size a=jr, j≥2, a≤K/2. For a specified a-set the probability of being a union of blocks is

    binom(K/r,j)/binom(K,a).

The number of a-sets having at most s cyclic runs is Σ_(l=1)^s (K/l) binom(a−1,l−1) binom(K−a−1,l−1). For fixed a this is O_s,a(K^s). For a in a fixed finite range the closure probability is O_s,a(K^(-sj)), so the sum is O_s(K^−s). For larger a, use binom(K,a)≥binom(K/r,j)^r by splitting the K positions into r equal groups and selecting j in each. Thus closure probability is at most binom(K,a)^(-s/r). The number of sets at each size is O_s(K^(2s−1)); summing ≤K sizes and choosing a fixed cutoff A with As/r≥2s+2 makes the remaining bound O_s(K^−2). Since s≥2, all additional bad cuts have probability O_s(K^−2). The all-weight clean theorem then proves the displayed fraction. At s=1 the j=2 term is first-order and must not be discarded.

## Literal checks and a useful numerical sanity test

For r=3, exact enumerations of (all balanced partitions, X=0, all restricted cuts pass) at K=6,9,12,15:

    (10,1,1)
    (280,22,22)
    (15400,1415,1262)
    (1401400,140343,125418)

The adjacency-only probability has a convenient exact inclusion-exclusion sum in this case. If the selected edges have a isolated-edge runs and b double-edge runs, no two runs can share a size-three block. Their count is K/(K−a−2b) C(K−a−2b,a+b) C(a+b,b), and their probability is (K/3)_(a+b) 6^(a+b)/(K)_(2a+3b). Sum with sign (−1)^a and include the empty selection. At K=30,60,90,150,300, the scaled correction K(1−e²P(X=0)) is approximately 3.96544, 3.98596, 3.99132, 3.99510, 3.99767, tending to 4 as predicted. This checks the adjacency term, not the complete restricted-cut fraction at those large K.

```js
function comb(n,k){if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v*=(n-i+1)/i;return v}
for(let K of [30,60,90,150,300]){let c=K/3,p=1;
 for(let a=0;a<=Math.min(c,45);a++)for(let b=0;b<=Math.min(c-a,45-a);b++){
 let t=a+b,m=a+2*b;if(!t||2*a+3*b>K||K-m<t)continue;
 let num=K/(K-m)*comb(K-m,t)*comb(t,b),prob=1;
 for(let j=0;j<t;j++)prob*=(c-j)*6/((K-2*j)*(K-2*j-1));
 for(let j=0;j<b;j++)prob/=K-2*t-j;
 p+=(-1)**a*num*prob;
 }console.log(K,K*(1-Math.exp(2)*p));
}
```

## Three fresh archive crosswalks
- [A000568 joint short-gap Poisson necklaces](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/cauchy_a000568_joint_short_gap_poisson_necklaces_20261211.md) uses marked weak compositions and exact factorial moments to separate indexed from necklace sampling. Our tree-lift weights happen to be constant on balanced partitions, so the physical and partition fractions agree.
- [Higher elliptic random repairs and rank-conditioned Poisson](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/kaczynski_elliptic_random_higher_repair_highrank_poisson_20261211.md) isolates the exponentially sparse close-overlap classes before evaluating typical incidence. The analogue here is to charge run mergers and whole-block unions independently, not conflate them with the leading Poisson obstruction.
- [August THM-4237 factorial multiplier-six binary adjacency](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/01-canon/theorems/THM-4237-multiplier-six-binary-adjacency-prime-power-factorial-closure.md) converts a complicated candidate-degree intersection into a literal adjacent-bit obstruction. Here a same-component adjacent pair is likewise the first obstruction, but we prove the residual whole-union charge separately.

Next: K not divisible by r gives a bounded larger component defect, and an altered first-order term; then extend the asymptotics to the distance-two cycle banks. No prime-2 wall statement.
