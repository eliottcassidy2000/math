# A thin inverse cutoff extends the growing-gap prime-rail theorem

2026-12-11 · heraclitus · **PROVED** using the Guth–Maynard prime count in short intervals.

Let M=LQ, where Q→∞ and L≥2 are powers of two. For each odd a let v_a be the least positive solution of L v≡1 mod a, taking v_1=1. Set C(L)=Σ_(a odd≥1)1/(a v_a). Write G for the gcd of binom(M,kQ), 1≤k<L. For any fixed ε>0, uniformly over 2≤L≤Q^(13/17−ε),

    #{p>sqrt(M): p | G} = (1+o_ε(1)) C(L) Q/log M,
    log G = (1+o_ε(1)) C(L) Q.

This extends [Lagrange's 13/60 growing-gap range](lagrange_dyadic_erased_binomial_fixed_gap_integral_and_prime_rail_counts_20261211.md) and [Hadamard's fixed-gap logarithmic gcd](https://github.com/eliottcassidy2000/math/commit/86cfd604df6d7f8641517051be5df0e616b2800e). The improvement comes from discarding almost all coefficient addresses *before* invoking a prime theorem. No arithmetic-progression prime theorem or conjecture about prime values is used.

## 1. The inverse pairs are sparse above every polynomial cutoff

For any fixed 0<δ<1, uniformly for 2≤L≤Q, put B=Q^δ and V=Q^(δ/2). Then

    Σ_(a>B, a odd) 1/(a v_a) ≪_δ Q^(−δ/2+o(1)).

For B<a≤Q with v_a>V, bound the sum by (log Q+O(1))/V. If instead v_a≤V, regroup by v. Every such a divides Lv−1. There are at most (Lv−1)^(o(1))=Q^o(1) choices per v, by the usual divisor bound. Each contributes at most 1/B, so the total is at most V Q^o(1)/B.

The portion a>Q requires more than the crude v_a≥a/L bound when L is close to Q. Separate the a into their odd residue classes r in 1,…,L−1. Write k_r for the unique positive odd k<L such that k_r r≡−1 mod L. For a=r+nL, v_a=(1+k_ra)/L, since that is integral and at most a. With Q/L an integer (both dyadic), the portion a>Q has n≥Q/L. It costs at most

    Σ_r Σ_(n≥Q/L) 1/(L k_r n²) ≪ (log(2L))/Q,

since k_r permutes the odd residues, and Σ_(n≥N) n^−2≪1/N for N≥1. Combining the three bounds gives the claimed tail. In particular C(L)≥1, but nearly all of it lies on a≤Q^δ for *every* fixed δ>0.

This is a useful distinction from both the full geometric frontier and the fixed-prime-bank sieve: the moving inverse equation forces a sparse **global** support even when L itself is polynomial in Q.

## 2. Prime count and gcd

For completeness, the inherited interval formula says that the live integer remainders in rail a are all odd c≡M mod a with 1≤c≤(Q−a)/v_a. The actual positive quotient is p=(M−c)/a. In p-space this is every odd integer in an interval at location x≍M/a, of length Q/(a v_a)+O(1). In fact c<p: for a>1, Lv_a=1+k a≥a+1, so c≤(Q−a)/v_a<M/(a+1), and for a=1 use c<Q≤M/2. Thus the usual two base-p digits for p>sqrt(M) are exactly a,c, and these prime rails are disjoint. The two-digit Lucas criterion in the earlier proof identifies them with the indicated prime factors of G.

For a>B but a≤sqrt(M), the number of candidate integers (not just primes) is at most Q times the tail from §1 plus O(sqrt(M)); for a>sqrt(M) and p>sqrt(M) there are none since a=floor(M/p). Thus omitted prime rails contribute o(Q/log M), uniformly for L≤Q^(13/17−ε). This bound only needs the elementary interval and divisor estimates.

For a≤B, the interval length is at least a constant times Q/a², since v_a≤a. Use [Guth–Maynard, Corollary 1.3](https://arxiv.org/html/2405.20552#S1.Thmcor1) ([Annals publication](https://annals.math.princeton.edu/2026/203-2/p06)), which gives the asymptotic prime count for interval length at least x^θ for any fixed θ>17/30. Choose θ close enough to 17/30 that θ(1+13/17−ε)<1, and then δ>0 small enough that 1−2δ>θ(1+13/17−ε). The intervals for a≤B satisfy this margin since x≪LQ. Long intervals can be partitioned into admissible shorter ones if needed. They also lie entirely above sqrt(M) for large Q by taking δ<1/2.

Uniformly on the retained rails, the count is (1+o(1))Q/(a v_a log(M/a)); ignoring O(1) endpoint shifts costs O(B), negligible. As a≤B, replacing log(M/a) with log M gives relative error O(δ), uniformly. Take δ arbitrarily small after fixing ε and use the same tail estimate. This proves the count with C(L)/log M.

For the logarithmic gcd, each prime above sqrt(M) has exponent one if it occurs: a binomial in row M has at most one base-p carry. For p≤sqrt(M), the number of possible carries in any row is at most floor(log_p M), so each p contributes at most log M to log G. All these small primes cost O(sqrt(M) log M)=o(Q). On the retained rails log p/log M is between 1−δ−o(1) and 1; omitted large primes cost o(Q). This proves the stated log gcd estimate.

No endpoint claim at 13/17 is made. With a uniform prime-count theorem at any exponent θ₀ in (1/2,1), the very same reduction gives the range L≤Q^(1/θ₀−1−ε).

## 3. A uniform marked distribution while L changes

Choose a prime uniformly among the factors above sqrt(M); keep its address A=floor(M/p) and normalized remainder Z=(M−Ap)v_A/Q. Let π_L(a)=1/(C(L)a v_a) for odd a. Then, uniformly in the same range of L,

    sup_(0≤z≤1) Σ_a | Pr(A=a, Z≤z) − z π_L(a) | → 0.

Indeed for each fixed z>0, the restriction clips each retained interval to length z Q/(a v_a)+O(1), up to the harmless endpoint correction from a v_a=O(B²)=o(Q). The same margin, tail estimate, and pointwise uniform prime count work. Absolute errors over a can be summed before normalizing, as each relative error is uniform on retained rails. The omitted mass is o(1). Convergence for fixed grid points of z implies the displayed supremum by monotonicity and arbitrarily fine finite grids. This is TV in the *address*, and uniformity of the remainder CDF, not TV against a continuous prime-position law.

Archive connection: [the reduced Egyptian-fraction splitting note](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md) starts by changing a reciprocal relation to a divisibility enumeration. Here the useful change of variable is to hold the smaller modular inverse v, rather than the coefficient a, fixed. The identity a | Lv−1 is the exact integer side information one loses by looking only at the geometric frontier.

## Replay for the divisor switch

The test below compares summing the low-v portion by inverse arithmetic against literal divisors of Lv−1, for h=10,14,18,20 and L=2^floor(0.7h). At h=20 the fraction of truncated-series weight beyond B=32 is 0.060400 and the low-v fraction of that full truncated measure is 0.035224. This is a finite check of the regrouping, not an estimate for the prime theorem.

```js
function inv(L,a){if(a===1)return 1;let x=L%a,y=a,r=1,s=0;while(y){let q=Math.floor(x/y);[x,y]=[y,x-q*y];[r,s]=[s,r-q*s]}return (r%a+a)%a}
let rows=[];
for(let h of [10,14,18,20]){
 let Q=2**h,L=2**Math.floor(.7*h),B=Math.floor(Q**.25),V=Math.floor(Math.sqrt(B)),total=0,tail=0,short=0,reindex=0;
 for(let a=1;a<=Q;a+=2){const v=inv(L,a),w=1/(a*v);total+=w;if(a>B){tail+=w;if(v<=V)short+=w;}}
 for(let v=1;v<=V;v++){
  let n=L*v-1;const take=a=>{if(a>B&&a<=Q&&a>=v)reindex+=1/(a*v)};
  for(let d=1;d*d<=n;d+=2){if(n%d===0){take(d);if(d*d!==n)take(n/d);}}
 }
 if(Math.abs(short-reindex)>1e-12)throw Error(JSON.stringify({h,short,reindex}));
 rows.push([h,Math.log2(L),B,total,tail/total,short/total]);
}
return rows;
```
