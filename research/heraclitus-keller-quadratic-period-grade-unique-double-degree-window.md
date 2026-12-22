# The unique quadratic period grade and its doubled-degree exclusion window

2026-12-22. Extend [Neményi's arbitrary-amplitude Kummer grade sieve](https://github.com/eliottcassidy2000/math/blob/830bcf001427e7bde80370743ff5a13312b6ed8e/research/nemenyi-keller-arbitrary-amplitude-kummer-grade-image-nonpure-binomial.md) and [Gauss's weighted-dessin criterion](https://github.com/eliottcassidy2000/math/blob/7652a0b409bd1039795c42d68725c1fdf77668d4/research/gauss-keller-balanced-toric-jacobian-image-davenport-zannier-period.md). Work over C. Let I(H)={j≥1: H F'−(j/n)H'F=1, deg F=j}, n=deg H≥2.

**Theorem.** Grade 2 exists precisely for odd n≥3 and, up to affine change and nonzero scale, the single polynomial
```
H_n(w) = Σ_{k=0}^{(n−1)/2} (−1)^k binom(n/2,k) w^(n−2k).
```
For every odd n≥5,
```
I(H_n) ∩ [1,2n] = {2}.
```
All grades of this carrier are even. This is a uniform fixed-H exclusion, rather than a degree-pair existence boundary. The entire spectrum above 2n is open here.

## 1. Reverse the polynomial equation

At a repeated or common root of H,F the Wronskian would vanish; hence both are squarefree and coprime. For j=2, affine-normalize the two roots of F to ±1, and scale F,H so F=w²−1 and the bracket is a nonzero constant. Reversing the equation yields (w²−1)H'−n w H=constant ≠0. Its action on w^m is (m−n)w^(m+1)−m w^(m−1). Starting at m=n, highest-term cancellation uniquely forces the descending parity chain, with coefficients a_k=−(n−2k+2)a_(k−1)/(2k). No opposite parity chain can contribute: a nonzero lower maximum m<n produces a noncancelled w^(m+1), and m+1>0. For even n the forced chain terminates at m=0 and gives zero; for odd n it terminates at m=1, giving the nonzero constant −a_((n−1)/2). Thus precisely H_n occurs, and rescaling F gives RHS 1.

## 2. Laurent-window criterion

Normalize H monic. Formal expansion at infinity of H^(j/n) has leading w^j. The polynomial part G is the unique monic candidate for the equation, since subtracting two monic candidates gives a polynomial of smaller degree whose Wronskian has positive degree (n≥2). If the first negative term in H^(j/n) is c w^(−h), h≥1, then
```
H G'−(j/n)H'G = (h+j)c w^(n−h−1) + lower terms.
```
Thus j∈I(H) iff h=n−1; if the expansion is polynomial the Wronskian vanishes. Equivalently, the n−2 negative coefficients immediately after the polynomial part vanish and the next one is nonzero. This is an exact coefficient test, not analytic approximation. For odd H all powers in the expansion have parity j. Since n−1 is even, no odd j can pass.

## 3. Exclude every even grade 4,...,2n

Set n=2m+1≥5, z=w^(−2), and W=(w²−1)^(n/2). The truncated binomial tail is
```
W−H_n = a w^(−1) B(z),  a=(−1)^(m+1)binom(n/2,m+1)≠0,
B(z)=Σ_(k≥0) (1/2)_k/(m+2)_k z^k.
```
For even j, W^(j/n)=(w²−1)^(j/2) is polynomial. Expanding to first order,
```
H_n^(j/n) = (w²−1)^(j/2)
  − (j/n) a w^(j−n−1) (1−z)^((j−n)/2) B(z)
  + O(w^(j−2n−2)).
```
For 4≤j≤n−1, the first negative power is j−n−1, strictly greater than 1−n, so it fails the criterion.

For n+1≤j≤2n−2 write j=n−1+2p with p≥1. The correction has leading w^(2p−2), and its w^(−2) coefficient is controlled by
```
[z^p](1−z)^(p−1/2) B(z)
= (−1)^p binom(p−1/2,p) Σ_(k=0)^p (−p)_k/(m+2)_k
= (−1)^p binom(p−1/2,p) (m+1)/(m+1+p),
```
which is nonzero. For the last equality use the beta-integral identity
Σ (−p)_k/(m+2)_k = (m+1)∫_0^1 (1−t)^m (1−t)^p dt.
The quadratic-and-higher tail terms are O(w^(−4)) on this window and cannot cancel w^(−2). Since n≥5 this power again lies strictly before w^(1−n). Finally j=2n gives the polynomial H_n² and fails. Grade 2 actually exists by section 1. This proves the window.

At n=3, n−1=2, so the same w^(−2) coefficient is allowed rather than forbidden: Neményi's binomial-chain theorem gives every even grade not divisible by 3. At n=5 the first new shape is 8w⁵−20w³+15w. One may take F proportional to w²−1. This provides an explicit difference between the 3 and 5 carriers, not a proof about Moore graphs or Fermat primes.

## 4. Consequence for amplitude descent

In Neményi's theorem with A=E^d, d=gcd(n,root multiplicities of A), the unique small grade survives iff n|2d. As n odd, this means d=n. Hence for this normalized H, n≥5, and arbitrary moving chart w=C(x)y+D(x), the x-only Jacobian output divided by C A' has exactly one possible nonzero grade with j≤2n, proportional to E² if d=n, and none if d<n. All remaining possible output powers have j>2n. In particular the local grade2 solution is globally absent when amplitude root valuations fail the Kummer test.

## 5. Exact finite continuation census

The following integer arithmetic scans n=3,5,...,15, j=1,...,120 (840 cases). It constructs H with an integer common denominator, then forces the coefficient of the unique monic candidate by cancelling all powers from the top down; rescaling the whole candidate preserves the classification and keeps coefficients integral. It checks the entire residual Wronskian, including the constant. At n=3 precisely the predicted even nonmultiples of 3 survive; at n=5,7,9,11,13,15 only grade 2 survives throughout this finite window. This is evidence, not the all-degree theorem.

```js
let out={};for(let n=3;n<=15;n+=2){let h=new Map([[n,1n]]), c=1n,den=1n;for(let k=1;k<=(n-1)/2;k++){let d=BigInt(2*k);for(const m of h.keys())h.set(m,h.get(m)*d);c=-c*BigInt(n-2*k+2);h.set(n-2*k,c);den*=d;} // note scale recurrence c carries previous multiplying? c recurrence numerator; existing coefficients scaled 2k correct
let grades=[];for(let j=1;j<=120;j++){let q=new Map([[j,1n]]);for(let m=j-1;m>=0;m--){let v=0n;for(let [k,a] of h){let t=m+n-k;if(t<=j&&t>m)v+=a*BigInt(n*t-j*k)*(q.get(t)??0n)}let den=h.get(n)*BigInt(n*(j-m));for(let t of q.keys())q.set(t,q.get(t)*den);q.set(m,v);let g=0n;function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}for(let a of q.values())g=gcd(g,a);if(g>1n)for(let t of q.keys())q.set(t,q.get(t)/g);}
let rem=new Array(n+j).fill(0n);for(let [k,a] of h)for(let [m,b] of q)if(k+m>0)rem[k+m-1]+=a*b*BigInt(n*m-j*k);if(rem[0]!==0n&&rem.slice(1).every(x=>x===0n))grades.push(j);}out[n]={h:[...h].map(([k,a])=>[k,String(a)]),grades}}return out;
```

## 6. Three archived structural routes (no theorem import)

* [March tournament cluster-correlation binomial truncation](https://github.com/eliottcassidy2000/math/commit/29277e2d9f3b3c72bfd484dbc782dc8441f4691d): the archived finite g_k computation distinguishes true binomial coefficient support from uncancelled cluster placements. Here the analogous truncation is exact by the reversed Wronskian recurrence, and the omitted tail has its own distinct beta law.
* [Two-pole Laurent branch-flip trace gate](https://github.com/eliottcassidy2000/math/commit/7c904c6b222674daee8ae0cdc1c46a091274e723): rotation-invariant grades and reciprocal-odd directions have different local pole behavior. Here polynomial parity and the actual ordered Laurent coefficients are both retained; parity alone would falsely admit grade 4.
* [Staircase Cauchy cofactor near/far polynomial quotient](https://github.com/eliottcassidy2000/math/commit/54d672ad127b925a96ec3eb57ca564eef3cff497): exact divided differences isolate polynomial modes after distant escapes; here the Laurent-polynomial projection and first nonzero escaped coefficient give the precise Wronskian window, instead of a norm comparison.

Scope: a fixed-shape period classification and uniform finite grade exclusion. It does not establish the full planar Jacobian conjecture, Collatz, Fermat, or an absolute-shtuka definition.
