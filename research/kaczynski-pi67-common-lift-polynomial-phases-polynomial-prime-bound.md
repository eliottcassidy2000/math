# Common-lift polynomial phase sets: polynomial prime bound and all-order seam rejection

2026-12-22. Extends the [bounded polynomial arc phase theorem](https://github.com/eliottcassidy2000/math/commit/2a745995e35c563e87762796a96edfee4d25292a) by imposing the full marked 6/7 lift, rather than only an arc inequality. This produces a much smaller explicit finite denominator grid and an algebraic rejection of every nontrivial final seam.

Let C be the clean decimal Cantor set, and call c=(c1,...,cd) a common-lift phase if there exists x0∈C such that
```
f(j)=sum_(i=1)^d c_i binom(j,i) mod 1,
{x0+f(j)} ∈ C for every j>=0.
```
Coefficients live in R/Z. Use the standard Weyl theorem for polynomial sequences: a nonconstant irrational coefficient would imply uniform distribution modulo one, incompatible with C (or its narrow containing interval); hence all c_i are rational. Each primary component can be isolated by CRT, since a polynomial sequence whose coefficients have p-power denominators has a p-power period (binomial translation, as in the previous phase theorem). Taking j divisible by the other primary periods retains each p-primary value on the SAME marked lift x0.

## Exact exponent bound, polynomial prime bound

A p-primary phase value is a rational difference of two members of C. The signed digit difference set is contained in [-1/9,1/9], and shifting by 1/9 gives digits 0,1,2. By the [exact radical clock theorem](https://github.com/eliottcassidy2000/math/commit/cd7639d0ffc9baf75fd7eb4cc1d1d76d47bbb7c7), every such p-primary value for p not dividing 10 has denominator dividing p^w, with w=v_p(10^ord_p(10)−1). Adding 1/9 introduces only the already rational period-one prime 3; if p=3 and its exponent exceeds two the shift does not lower it. Since c_i are integer differences of f(0),...,f(i), each p-primary coefficient has the same depth cap w_p, independent of d.

For p=2 or 5, a nonzero rational signed-digit expansion with denominator p^a is impossible: it has terminating ordinary decimal, so its signed tape also terminates (after multiplying by a sufficient power of ten its remaining tail is an integer in [-1/9,1/9], hence zero and all remaining signed digits zero). A last nonzero signed digit ±1 gives reduced denominator divisible by both 2 and 5. Thus these two primes are absent.

If p>d, convert the p-primary polynomial to ordinary coefficients modulo p^a (all binomial factorials are invertible). For a>=2 and a unit nonconstant coefficient the derivative modulo p is nonzero at some j0, since degree <p. On j=j0+p^(a−1)u, Taylor expansion produces a nontrivial equally spaced p-grid of values modulo one. This cannot fit into C translated by x0. Thus a<=1 for p>d.

Let s denote the number of distinct values of the resulting nonconstant polynomial P over F_p, degree e<=d<p. For every r with er<p−1, sum_u P(u)^r=0 mod p (including r=0). If d(s−1)<p−1, the Vandermonde on its s different values forces every nonzero multiplicity N_v to be 0 modulo p. But for a nonconstant function each lies between 1 and p−1. Contradiction. Hence
```
p−1 <= d(s−1).
```
On the common lift, those s points lie in an affine p-grid intersecting C. Taking L=ceil(log10 p), the 2^L clean cylinders each have length 10^−L/9 <1/p, so s<=2^L<=2 p^alpha, alpha=log10 2. Thus for p>d,
```
p <= (3d)^(1/(1−alpha)).
```
Every coefficient denominator consequently divides the explicit finite grid
```
N_d = product_(p<=max(d,(3d)^(1/(1-log10 2))), p not 2,5) p^w_p.
```
The prime ceiling is polynomial in d (exponent about 1.431), rather than the doubly exponential scalar-arc estimate. The modulus bound itself is an effective product of those prime powers. This is a theorem for the **smaller common-lift set**; it does not claim the same sharper bound for every phase staying merely in the scalar arc.

## Exact classification through degree nine

For d<=9 and p>=11, a=1. The two initial-digit C clusters each have width 1/90, so s<=2(floor(p/90)+1). When p>=13, 9(s−1)<=p/5+9<p−1; for p=11, s<=2 and 9<10. Thus no such p can occur. At p=7, w_7=1 and the minimum nonzero distance 1/7 exceeds the Cantor diameter. Only p=3 remains, with w_3=2. Its nonzero phase values must be ±1/9 (whole-circle difference in [-1/9,1/9]). Such a value forces the common lift x0 to one of the two exact endpoints 2/3 or 7/9, so every phase value has the same one of those signs, or zero. In fact whenever a nonzero 3-primary phase occurs, CRT combining it with ANY other primary value forces that value to be zero, because the two points separated by 1/9 can only be the two endpoints. This holds at every degree.

For degrees <=3 no nonconstant binary phase modulo9 is possible: its (d+1)-st finite difference is 0 mod9, and magnitude <=2^d<=8, so it is exactly zero over integers. A bounded genuine polynomial is constant.

At degrees 4 through 9 an exact nine-modulus replay of all first d binary values gives precisely the three nonzero period-three patterns 001,010,011 with initial value zero (and their negatives on the other endpoint), in addition to zero. Each is degree 4; its fifth finite difference vanishes mod9 but its fourth does not. Example binomial coefficients for these three patterns modulo9 are respectively (0,1,6,6), (1,7,3,6), (1,8,0,3). Replay:
```js
for(let d=1;d<=9;d++){
 let words=[];for(let mask=0;mask<1<<d;mask++){
  let row=[0,...Array.from({length:d},(_,i)=>mask>>i&1)],c=[row[0]];
  while(row.length>1){row=row.slice(1).map((v,i)=>(v-row[i]+9)%9);c.push(row[0])}
  let seq=[],ok=true,st=c.slice(),T=9*3**Math.floor(Math.log(d)/Math.log(3));
  for(let j=0;j<T;j++){if(st[0]>1){ok=false;break}seq.push(st[0]);for(let i=0;i<d;i++)st[i]=(st[i]+st[i+1])%9}
  if(ok){let p=1;while(p<T&&seq.some((x,i)=>x!==seq[(i+p)%T]))p++;words.push(seq.slice(0,p).join(""))}
 }
 if(words.sort().join()!==(d<4?"0":"0,001,010,011"))throw Error("phase census "+d);
}
```
The period T is exact as an upper bound by binomial translation with v3(T)=2+floor(log3 d). The first generic scalar-arc cubic obstruction ±j³/9 is excluded because it uses BOTH ±1/9 and hence has no common lift. The first actual nonconstant common-lift phase is therefore at degree 4, not 3, and is forced onto an endpoint.

## All-order final seam rejection without enumerating these phases

Write Jc=(c1+c2,...,c_(d−1)+c_d,c_d), the binomial translation of f(j+1)−f(1). Suppose for some B=10^D the phase satisfies the exact seam Jc=Bc. On each p-primary component this gives
```
c_(i+1)=(B−1)c_i,  c_(d+1)=0.
```
If p does not divide B−1, the multiplier is a unit so all coefficients on that primary component vanish, working backward. If p divides B−1, ordinary order lifting gives v_p(B−1)>=w_p. Every coefficient has exponent at most w_p by the common-lift radical theorem. Thus B−1 kills every coefficient and c2,...,cd=0. Only a linear phase may survive; any nonzero rational linear phase visits an entire equally spaced grid, impossible in C's width 1/9. Therefore c=0 at every degree, for every integer D>=1. No individual nonzero candidate has to be tested against J.

This strengthens the effective compactness-clock pathway when its finite clean windows are allowed to approach an actual common-lift C configuration. It does not on its own give a particular finite window length for a fixed q, nor a π-specific approximation. A proof using this phase set must retain the common marked anchor, not replace it by independent signed/arc tests.

## Three archive joins
- [Prime-power Vandermonde one-unit Smith defect](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_prime_power_vandermonde_one_unit_defect_20261212.md): distinct marked values and their occupancies give integral restrictions, not just a norm. Here the finite-field power-sum Vandermonde bounds every nonconstant value spectrum.
- [Moore-57 primary Gram norm cut](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_moore57_primary_gram_norm_cut_20261211.md): primary factors must preserve the actual comparison metric. CRT isolate each phase while retaining the same Cantor lift, rather than independently testing unrelated primary points.
- [Absolute-shtuka affine minimum-degree Smith law](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-affine-minimum-degree-eventual-smith-law.md): the primary unipotent core and actual marked depth decide the lift. Here a single residue exponent w_p both bounds the phase and kills the seam operator B−1.

The open π digit target is still separate from this all-order finite-horizon structure.
