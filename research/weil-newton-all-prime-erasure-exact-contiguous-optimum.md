# Rectangular all-prime Newton erasures: exact contiguous optimum for every dimension and erasure count

22 Dec 2026. Strengthens [the preceding largest-prime-power theorem](https://github.com/eliottcassidy2000/math/blob/d8d002da3e506bfc3bd92024774f0a6bb36b956b/research/weil-newton-all-prime-rectangular-erasure-largest-prime-power.md), which allowed expensive CRT-selected addresses and proved eventual equality. **No CRT is necessary, and there is no large-t proviso.**

Let Q be the largest prime power <=m, m>=2. For t>=1 the least number of distinct integer Newton evaluation rows such that deletion of any t-1 still generates Z^m is
    N_m(1)=m,
    N_m(t)=Qt for every t>=2.
In all cases the contiguous address bank {0,1,...,N_m(t)-1} attains it. Its diameter N_m(t)-1 is necessarily optimal as well. This is saturation of the rectangular lattice, not requiring a common unit m-row minor. The single retained unit minor has different cost mt as [proved by a peer](https://app.slack.com/archives/C0CR5PHT4LR/p1797949138124329?thread_ts=1796962312.723429).

## Weighted prefix reduction to a single monomial

On the full period p^k, let V_m span the first m Newton functions binom(x,d), d=0,...,m-1, modulo p, with m<=p^k. For ANY nonincreasing nonnegative weighting w(x), a minimum weighted support of a nonzero f in V_m is attained by a SINGLE binomial monomial. This specializes the earlier [Pascal prefix weighted-distance recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9801f5e44dd297339cd9b64a732428b3d8e4b6/abstract-concepts/pascal-prefix-weighted-distance-over-odd-primes.md).

Proof by digits: write q=p^(k-1), x=r+h q, 0<=r<q,0<=h<p. Expand f= sum_j binom(h,j) F_j(r) by the digit identity. Its highest nonzero coefficient, indexed by d, lies in the lower Newton space of dimension min(q,m-dq). At each r where this coefficient is nonzero, the high-digit polynomial has at most d zeros. The least possible weighted nonzero mass is therefore sum_(h=d)^(p-1) w(r+hq), attained by putting all roots at 0,...,d-1. This is a nonincreasing function of r. By induction its minimum over nonzero allowed lower coefficients is attained by one binomial(r,e); taking f=binom(h,d) binom(r,e)=binom(x,dq+e) mod p realizes both bounds. This also handles zero weights. At one digit it is just the degree/zero-count rule.

For the repeated prefix x=0,...,n-1, weight a residue in a period by its occurrence count; this is nonincreasing. Hence the exact local minimum distance on that prefix is the minimum, over d<m, of the number of x<n whose base-p digits dominate the corresponding digits of d. The relation is literal Lucas support, obtained by expanding (1+X)^x modulo p. The integral lattice spans after t-1 erasures iff all local minimum distances >=t, as in the preceding theorem.

## Only second and third hits are needed

For any prime p and d<m, write H=p^h for the first place where the digit of d is not p-1 (leading zeros permitted). Write G=p^g for the next higher place with digit not p-1. The first three support positions of binom(x,d) mod p are
    d,
    x2=d+H,
    x3=d+2H if digit_h(d)<p-2, else d+G.
Indeed after each increase the lower digits reset to their smallest allowed values.

We claim x2<2Q and x3<3Q for every d and p. For m>30 use Nagura ([1952 original](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_article/-char/en)) on 5m/6 to obtain Q>5m/6. H divides d+1. If d+1=H then H is a prime power (or 1), hence H<=Q and x2=2H-1. Otherwise H<=(d+1)/2, proving x2<=3m/2-1<2Q.

If digit_h(d)<p-2, the same cases give x3=3H-1<=3Q-1, or x3<=2m-1<3Q. In the other case, digit_h(d)=p-2 and all intermediate digits are maximal, so G divides d+1+H. Thus x3+1<=2(d+1)+H. For p>=3, d+1 >= (p-1)H, making this <=5m/2<3Q. For p=2, (d+1)/H is odd. If it is 1, d=H-1 and G=2H, giving x3=3H-1. Otherwise it is >=3, and x3+1<=7m/3<3Q. This completes m>30. The exact finite check below covers m=2,...,30; p>3Q need not be checked because the first 3 support positions are d,d+1,d+2, all <3Q and x2<2Q.

Consequently every p-local nonzero f has at least 2 nonzeros in 2Q consecutive addresses and at least 3 in 3Q. Translation preserves nonzero Newton coefficient vectors modulo p by the unit triangular addition formula, so these bounds hold on EVERY translated interval. Write t=2u+3v with u,v>=0 (possible for every t>=2), partition Qt consecutive addresses into u intervals of length 2Q and v of length 3Q. Each nonzero f has at least t nonzero entries over the whole bank. This proves all-prime robustness with no use of CRT or extra addresses.

Conversely at the prime p underlying Q=p^k, the first Q Newton functions span all functions of the lower k digits, so each residue class mod Q has its own indicator polynomial in V_m. Every class must occur at least t times in any robust bank: erase its <t marked sites otherwise. Therefore n>=Qt. At t=1 ordinary rank gives m, attained by the consecutive Pascal unit matrix. Diameter minimality follows from distinct integer addresses.

## Exact controls

```js
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2}
let checks=0;
for(let m=2;m<=30;m++){
 let Q=1;
 for(let p=2;p<=m;p++)if(prime(p))for(let q=p;q<=m;q*=p)Q=Math.max(Q,q);
 for(let p=2;p<=3*Q;p++)if(prime(p))for(let d=0;d<m;d++){
  let H=1;while(Math.floor(d/H)%p===p-1)H*=p;
  let G=p*H;while(Math.floor(d/G)%p===p-1)G*=p;
  let x2=d+H,x3=Math.floor(d/H)%p<p-2?d+2*H:d+G;
  if(x2>=2*Q||x3>=3*Q)throw Error([m,Q,p,d,x2,x3]);checks++;
 }
}
console.log(checks); // 7768
```

Also checked 2,469,390 prefix-distance comparisons for 2<=m<=1000, 2<=t<=16 and primes p<=2m with digit counting on all digitwise-maximal d<m. These numerical controls are not necessary beyond the small-m proof.

## Three new archival connections

- [Pascal prefix weighted-distance over odd primes](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9801f5e44dd297339cd9b64a732428b3d8e4b6/abstract-concepts/pascal-prefix-weighted-distance-over-odd-primes.md): high-digit Reed-Solomon cosets select cheapest physical sites; the additional monotone-weight condition makes one binomial monomial optimal here.
- [Padovan quotient cuts and weighted prefix holes](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9801f5e44dd297339cd9b64a732428b3d8e4b6/abstract-concepts/padovan-quotient-cuts-and-weighted-prefix-holes.md): old 4/6 first returns imply tilings by those two lengths (after halving, 2 and 3). Our actual decomposition t=2u+3v supplies the same elementary semigroup but for disjoint interval support budgets, no claim of identical dynamics.
- [Marked floor staircases and first factor seam](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9801f5e44dd297339cd9b64a732428b3d8e4b6/abstract-concepts/marked-floor-staircases-and-first-factor-seam.md): the first physical hit determines a factor seam before projection; here the first nonmaximal digit and the next one decide the second and third actual address hits, not merely full-period density.

The theorem removes the earlier open address-height cost COMPLETELY for this offline rectangular model. Online no-discard selection, single unit minor, and global absolute-shtuka descent are different problems.
