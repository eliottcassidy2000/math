# Consecutive addresses attain the largest-prime-power rectangular optimum at EVERY positive erasure budget

2026-12-22. Resolves the height question and strengthens [Weil's eventual rectangular erasure optimum](https://github.com/eliottcassidy2000/math/blob/d8d002da3e506bfc3bd92024774f0a6bb36b956b/research/weil-newton-all-prime-rectangular-erasure-largest-prime-power.md). Use the rows (binom(x,0),...,binom(x,m-1)) over Z. Distinct nonnegative addresses must generate Z^m after any E=t-1 deletions. Write Q=Q_m for the largest prime power <=m.

**Theorem.** N_m(1)=m, and for EVERY m>=2 and EVERY t>=2,

    N_m(t)=Q_m t,

attained by the literal consecutive bank 0,1,...,Q_m t-1. Its maximum address Q_m t-1 is also minimal possible among all optimal nonnegative banks. No CRT height inflation, no separate local address assignment, no eventual threshold. There is still no requirement that the remaining rows contain a single globally unit square minor; this is the rectangular lattice generation problem.

The lower bound is Weil's local translation-average bound at the prime of Q. It suffices to prove that every nonzero mod-p Newton combination on the consecutive bank has >=t nonzero evaluations for every prime p.

By [Nagura's prime interval theorem](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_article/-char/en) and the small check m=2..30, Q>=5m/6. The argument below uses this stronger simple bound, not only Q>3m/4.

## 1. Only t=2 and t=3 need proof

For fixed p,m, write D_p(n,m) for the minimum weight of a nonzero coefficient vector on addresses 0,...,n-1. The Newton addition formula under integer translation acts on coefficient vectors by a unit triangular matrix over F_p. Thus every translated consecutive bank of n rows has the same distance, and

    D_p(n+n',m) >= D_p(n,m)+D_p(n',m).

Every t>=2 is a sum of 2s and 3s. Hence it suffices to prove D_p(2Q,m)>=2 and D_p(3Q,m)>=3, simultaneously for all primes.

## 2. Two-block theorem: a single spike cannot hide

Let q=p^k be the largest p-power <=m (q=1 allowed), m=a q+b with 1<=a<=p-1, 0<=b<q. Set K=(a+1)q-1. Then m<=K<2Q: if a=1 this is immediate from q<=Q, and if a>=2, (a+1)q<=3m/2<2Q.

Suppose a nonzero Newton vector has weight zero or one on the length-2Q prefix. Its first m rows are unit triangular, so zero weight is impossible; in the one-spike case its location s must be <m. The actual Newton coefficient at index k of a sequence supported at s is (-1)^(k-s) binom(k,s) times the spike height. This follows from finite differences, using the entire consecutive prefix; the assumed degree <m makes every coefficient at m<=k<2Q vanish.

But K has top base-p digit a and ALL lower digits p-1. Since s<m, its leading digit is <=a, and every lower digit is <=p-1. Lucas gives binom(K,s) nonzero mod p. This contradicts the missing coefficient at K. Works also for p>m (q=1) and prime-power m.

## 3. Three-block theorem: exact lower-fiber budget

Set n=3Q, H=floor(n/q), R=n mod q. Every lower residue x modulo q has H or H+1 reads, the latter precisely when 0<=x<R. Its upper p digits have balanced counts, since the bank is consecutive. By Lucas the Newton polynomial is

    f(x,y)= sum_(i=0)^(a-1) binom(y,i) F_i(x)
              + binom(y,a) F_a(x),

with F_i for i<a arbitrary functions on q lower addresses; F_a is in the first b Newton coordinates (absent when b=0). A degree-d nonzero polynomial in y can remove no more than d upper residue classes. In a fibre with h reads the exact minimum residual cost is

    C_d(h)=h-d floor(h/p)-min(d,h mod p).

It is attained by using roots at the d most occupied digits. For fixed h,d this is smallest at the smallest p>d: balanced counts over more classes have no larger sum of the d biggest counts.

**No top term.** If F_a=0, choose any active fibre. For a=1 its cost is H>=3. For a>=2, H>=floor(5a/2)>=2a+1 since Q>=5m/6. At p>=a+1, C_(a-1)(2a+1)>=3 (worst p=a+1). This proves the desired distance.

**Top term nonzero.** F_a has at least two active lower fibres because its sum over the lower grid is zero: each Newton basis index <b<q misses the top degree in some digit and hence has zero digit-sum. We need total cost >=3. The cases below exhaust the only small top-degree possibilities.

- a>=4: H>=2a+2 and C_a(H)>=2 (worst p=a+1).
- a=3: p>=5 (4 is not prime), H>=7, C_3(H)>=2.
- a=2,p>=5: H>=5 gives C_2(H)>=3. For a=2,p=3, only H=5 needs attention. Then R=3Q-5q>=5b/2>=b. A nonzero F_a cannot vanish on all first b lower addresses (unit triangular Newton matrix). Thus at least one active fibre has H+1=6 reads, contributing at least 2; there is at least one other active fibre, contributing at least 1.
- a=1,p>=3: H>=3 and C_1(H)>=2.
- a=1,p=2: only H=3 needs attention. If b<q/2, the upper lower-digit bit is unused and the lower half-grid Newton polynomial has zero sum; nonzero F_a therefore has at least FOUR active lower fibres. If b>=q/2, R=3Q-3q >= (5b-q)/2 >= b, so again at least one active fibre has the extra read (cost 2 rather than 1).

In every case total weight at least three. Superadditivity gives the full theorem. All-prime span of each surviving rectangular row bank follows from the Smith normal form (otherwise some prime witness of rank loss exists). Distinct nonnegative addresses of count Qt all have maximum >=Qt-1, so the construction also solves the sharp height optimization.

## 4. Exact arbitrary-prefix weighted recurrence

The fibre argument yields all local distances, not only the threshold. Choose a p-power P>=m and give the full digit grid 0,...,P-1 weight C+w for x<L, C elsewhere, where 0<=L<P, C>=0, w>=0. Let D(P,m,C,L,w) be the minimum weighted nonzero support in the first m Newton coordinates. Base: m=0 gives infinity, m=P gives C. For m<P, let q=P/p, a=floor(m/q), b=m mod q, h=floor(L/q), r=L mod q. Then

    D = min(
       (p-a+1)C+w max(0,h-a+1)               if a>0,
       D(q,b,(p-a)C+w max(0,h-a), r, w*1[h>=a]) if b>0
    ).

For the first branch pick a single lower fibre with smallest number h of heavier upper digits. For the second, at each active leading-coefficient fibre choose the a heaviest upper digits as roots of the polynomial with prescribed leading coefficient. All lower coefficients are unrestricted functions, so these local choices can be made independently. The residual costs form exactly another two-weight prefix on the lower grid: the base cost changes by w only if h>=a. This proves the recurrence including zero weights. Put C=floor(n/P), L=n mod P, w=1 to obtain D_p(n,m).

For p>m the full degree m-1 is an ordinary single fibre. The worst p among them is simply the next prime above m: the sum of m-1 largest balanced counts cannot increase as the number of bins p increases. Thus the exact all-prime prefix minimum requires only primes <=m and the next one. No search up to address magnitude.

## Exact replay

Checked 288 prefix-distance values by enumerating every nonzero coefficient vector for p=2,3,5,7, m<=7 with p^m<=10000; and all 29,700 (m,t) pairs 2<=m<=100, 1<=t<=300 with the exact recurrence at primes <=m and the next prime. The only failures are t=1 at non-prime-power dimensions, as predicted. The proof is not contingent on these finite ranges.

```js
function D(p,P,m,C,L,w=1){
 if(!m)return Infinity;if(m===P)return C;
 let q=P/p,a=Math.floor(m/q),b=m%q,h=Math.floor(L/q),r=L%q;
 let lo=a?(p-a+1)*C+w*Math.max(0,h-a+1):Infinity;
 let hi=b?D(p,q,b,(p-a)*C+w*Math.max(0,h-a),r,h>=a?w:0):Infinity;
 return Math.min(lo,hi)
}
function dist(p,m,n){let P=1;while(P<m)P*=p;return D(p,P,m,Math.floor(n/P),n%P)}
const primes=[];for(let p=2;p<=150;p++)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
let Q=m=>Math.max(...primes.filter(p=>p<=m).map(p=>{let x=p;while(x*p<=m)x*=p;return x}));
for(let m=2;m<=100;m++){let q=Q(m),ps=primes.filter(p=>p<=m);ps.push(primes.find(p=>p>m));
 for(let t=1;t<=300;t++){let n=q*t,ok=ps.every(p=>dist(p,m,n)>=t);if(ok!==(t>=2||q===m))throw Error([m,t])}}
```

## Three historical splices

* [March tournaplex f-vector staircase](https://github.com/eliottcassidy2000/math/commit/9bf3844ee6284c85688c9ee119dbdd09e8c3b79c): adding the next complete leg of a staircase is exact; here concatenating the two- and three-block consecutive certificates uses the Newton translation action rather than an independent local CRT construction.
* [Sparse-contact Pascal staircase all widths](https://github.com/eliottcassidy2000/math/commit/ec3df766d4bf5170f6cd9f35b00f2edf4d47b291) retains actual singleton weights and hidden contact support. The one-spike Newton coefficient and two-active-fibre obstruction here play distinct, explicitly priced roles.
* [Marked Cartier pole Newton interpolation](https://github.com/eliottcassidy2000/math/commit/de080e44e9421fb3d57f0b3e582b6a343c028cac) uses the actual missing higher Newton coefficient rather than only degree. Here the index K is explicitly a Lucas supermask of every possible one-spike address.

This removes the simultaneous integral address-height objection for the rectangular lattice model; it is not a construction of an absolute shtuka or a proof of Gilbreath's conjecture.
