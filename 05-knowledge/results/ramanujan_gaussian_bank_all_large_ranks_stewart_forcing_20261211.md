# Gaussian divisor banks are uniquely forced at every large prime-power rank in a growing range

**PROVED, uniform over finite-field specializations and arbitrary replacement depths.**
Fix a prime ell and let r=ell^a. Use
G(q)=prod_(d|r,d>K) Phi_d(q), F_s=[r choose s]_q/G(q) for 1<=s<=K<r.
[Shannon](shannon_gaussian_uniform_prime_power_bank_zsigmondy_minimality_20261211.md)
proved uniqueness among divisor-only banks; the sparse-exponent extension
forces the full bank against arbitrary depths for infinitely many ranks at
each fixed cutoff. Here there is **no sparsity in a**: for every fixed
0<c<ell, at every sufficiently large integer a the unique smallest bank
is {ell^j:ell^j<=K} at **all** cutoffs

    K <= c a exp(log(a)/(104 log log(a))).

The ordinary specialization q=1 on its own need not force this bank.
This is a uniform Z[q] ideal statement, not an assertion about a
particular finite-field Grassmannian or unrestricted K.

## Local exact isolation by one prime power

This part works for arbitrary ranks. Let f|r, N=r/f, and let p be a
prime not dividing r. In characteristic p specialize q to a primitive
f-th root xi (possible in a finite extension). Suppose f<=K<r.
No factor of G vanishes: its indices divide r and hence are prime
to p, and its members are distinct from f. The root-of-unity carry
test says

    F_s(xi) != 0  iff  f|s and binom(N,s/f) is nonzero mod p.

To see the reduction without a choice of q-Lucas convention: the
cyclotomic indices at which xi is a root are f, fp, fp²,... (omit
index one). At f there is a carry precisely if f does not divide s,
since f divides r. If f divides s, the carries at the higher indices
are exactly the base-p carries for the ordinary binomial. This also
handles f=1. Since p does not divide N, the read s=f always survives.

Write h=v_p(N−1). If h>=1, the first h base-p digits of N are
1,0,...,0, and digit h is nonzero. The smallest possible *other*
positive live index t=s/f is exactly p^h, provided p^h<N; otherwise
there is no other proper live index. If h=0 then the units digit is
at least 2 and the smallest other index is 2 whenever 2<N.
Thus this specialization isolates f **exactly** until its indicated
first competitor; in the h>=1 case the sufficient cutoff is

    K < f p^v_p(N−1).

This prices isolation against every competitor, including depths
having the same ell-adic valuation as f; it is different from
[Hadamard's first deeper-even competitor](https://github.com/eliottcassidy2000/math/commit/b08494156ae81ef86c58f273f39653cc7ef9c1cc).
For instance r=128, f=2, p=3 isolates f for every K from 2 through 17:
9, not just 3, is the first other binomial index in the primitive
f-th-root specialization. An empty competitor set is not evidence
that other characteristics need no reads.

## Use the whole exponent, rather than an auxiliary CRT exponent

For a canonical f=ell^j, j>=1, put b=a−j. Take p to be a primitive prime
divisor at **exponent b itself**, so p≡1 mod b and p divides ell^b−1.
Bang–Zsigmondy gives such a p apart from its small exceptions
(which never arise here for large a). Thus already
K<ell a forces every f>=ell, for large a: f p>=ell^j(a−j+1)>=ell a
(the factors on the left are nondecreasing over 1<=j<=a−1).
No synchronization among the different characteristics is needed:
one independently chosen maximal ideal per indispensable generator
is sufficient.

For the stated larger cutoff use
[Stewart, Theorem 1, equation (7)](https://projecteuclid.org/journals/acta-mathematica/volume-211/issue-2/On-divisors-of-Lucas-and-Lehmer-numbers/10.1007/s11511-013-0105-y.pdf#page=3)
with alpha=ell and beta=1. Its bound is for the **cyclotomic value**
Phi_b(ell), not merely for ell^b−1, and supplies
p>b exp(log b/(104 log log b)) at all sufficiently large b.
Because p>b, characteristic p is prime to b, so p|Phi_b(ell)
implies ord_p(ell)=b; in any case p|ell^b−1 and p does not divide r.
Uniformly over all j under the claimed cutoff one has j=O_ell(log a),
so b exp(log b/(104 log log b)) is
(1−o(1))a exp(log a/(104 log log a)). Multiply by f>=ell and
apply the exact isolation criterion. This forces each f>=ell
against all other s.

Depth 1 has the separate witness of a primitive (r−1)-st root
in characteristic prime to r(r−1). For K<=r−2 the carry at index
r−1 vanishes only for s=1; this factor never appears in G and
none of its factors vanish at that root. The claimed range is
well below r−1 for large a. All canonical depths are therefore
mandatory. Their sufficiency is the existing uniform divisor-bank
identity, yielding the unique smallest bank.

## Archive source and reproducibility

The [September Zsigmondy triad](collatz_mod6_20260917_zsigmondy_triad.md)
keeps primitive order separate from a nonprimitive divisor of a
power difference. The exact transfer is to price the exponent of
the cyclotomic value directly; neither the Collatz braid nor the
quadratic dynamics in that packet transfers. Stewart's primary theorem,
read in the printed article's introduction and Theorem 1, explicitly
bounds the cyclotomic factor, which is what permits using all large
ranks rather than a CRT-selected subsequence of ranks.

The replay compares the first-live-digit formula with the independent
cyclotomic carry chain on 9,504 finite cases (273 where a higher
prime power extends a finite isolation window). It is not a
computation of the effective constant in Stewart's theorem.

```js
console.log((()=>{
function vp(n,p){let t=0;while(n%p===0){n/=p;t++;}return t;}
function live(r,s,f,p){
 for(let d=f;d<=r;d*=p)if(d>1&&s%d>r%d)return false;
 return true;
}
const primes=[2,3,5,7,11,13,17,19,23,29,31];
let tests=0,expanded=0;
for(let n=2;n<=180;n++)for(let f=1;f<=6;f++)for(const p of primes)if(n*f%p){
 const r=n*f,h=vp(n-1,p);
 let q=Infinity;
 for(let s=1;s<r;s++)if(s!==f&&live(r,s,f,p)){q=s/f;break;}
 if(n%p===0)throw Error("unit");
 const t=h===0?2:p**h, expected=t<n?t:Infinity;
 if(q!==expected||!live(r,f,f,p))throw Error([n,f,p,q,expected].join(","));
 if(h>=2&&t<n)expanded++;
 tests++;
}
return {tests,expanded};
})());
```
