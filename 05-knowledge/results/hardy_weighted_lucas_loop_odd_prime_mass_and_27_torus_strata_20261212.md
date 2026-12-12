# Local Smith measures for weighted Lucas loops and the order-27 torus

For the [weighted closure](https://github.com/eliottcassidy2000/math/commit/4cf0f984287f24d0398170a8ec0e8ec303bf6e99) let D=1+4a and U_j(a) satisfy U_0=0, U_1=1, U_(j+2)=U_(j+1)+aU_j. The two possible nonunit Smith entries are U_m and DU_m. [Ramanujan](https://github.com/eliottcassidy2000/math/commit/44f35c9a776733e53f362fcf3373ee7aed87bc4e) classified the full 2- and 3-adic lists and all higher-prime discriminant branches. The missing higher-prime diagonal branches have a uniform exact count by split and norm-one tori. The fixed-weight valuation lifting used here is classical (see [Sanna](https://www.fq.math.ca/Papers1/54-2/Sanna02242016.pdf)); here the weight varies, and we count the fibers of that parameter.

## Count of return classes at p≥5

Write n=v_p(m), s=gcd(m,p−1), t=gcd(m,p+1), and A(b)=b−1−[2|b]. Set R=((A(s)+A(t))/2). Among the residue classes a mod p that are not discriminant classes, **exactly R** have a nontrivial return, divided into A(s)/2 split and A(t)/2 nonsplit classes. More finely, each d>2 dividing m and precisely one of p−1,p+1 gives φ(d)/2 classes with first return d. The other non-discriminant classes have no return, including a≡0.

Indeed for p∤aD the root ratio r of X²−X−a is defined up to inversion, and

    a=−r/(1+r)²,         D=((r−1)/(r+1))².

If the roots split, r ranges over F_p^×. Otherwise Frobenius exchanges the roots and r lies in the norm-one subgroup of F_(p²)^×. Conversely each r in either torus other than ±1 gives a unit weight in F_p, with the asserted split type: Frobenius fixes r or sends it to r^−1, respectively. The intersection of the tori is {±1}. The rational map identifies exactly reciprocal pairs, and U_m=0 mod p iff r^m=1. This proves all of the counts, including the subtraction of the two exceptional points when appropriate.

For a mod-p class of first return d, the map a(r) has nonzero derivative (r−1)/(1+r)^3, and the zero of U_d as a function of r is simple (p∤d). Hence Hensel lifts exactly one weight root in the class to every modulus p^j. For integral weights in this class, lifting the exponent gives v_p(U_m)=n+v_p(U_d), by Binet in the unramified splitting ring. Thus each positive integer value of v_p(U_d) occurs, and in each starting class the proportion at depth at least j is p^(1−j).

## Exact local Smith distribution

The fractions below are natural densities in positive integer weights, equivalently Haar measures on Z_p. For j≥1:

| Pair | Fraction |
| --- | --- |
| (0,0) | (p−R−1)/p |
| (n+j,n+j) | R(p−1)/p^(j+1) |
| (n,n+j) | (p−1)/p^(j+1) |

The third row is Ramanujan's discriminant branch: the linear function D has one root mod p and exactly one lift at every depth, and v_p(U_m)=n there. The latter also follows from v_p(r−1)≥1/2>1/(p−1) in the splitting field. The rows exhaust all finite positive weights. In particular at any finite set of odd primes, the exact levels are independent under uniform weights taken modulo sufficiently large powers of those primes. This remains true jointly with the finite congruence classes for the 2/3 lists.

On the 24-site loop the numbers of ordinary return classes for primes p≡1,5,7,11,13,17,19,23 mod 24 are respectively 11,3,5,5,5,5,3,11. The discriminant class is a distinct option in every case. On the 27-site loop at p≠2,3, put e=min(3,max(v₃(p−1),v₃(p+1))). The ordinary return classes number (3^e−1)/2, i.e. 1, 4 or 13. In the 13-class case the breakdown by exact order 3,9,27 is 1+3+9. At p=53 these are respectively {52}, {10,43,44}, {1,11,15,16,25,36,40,46,47}, all from the norm-one torus. At p=47 there is just one such class (order 3), although the [Catalan elliptic curve has a marked point of order 27 over that same field](https://github.com/eliottcassidy2000/math/commit/4856645a84e8ae972f9adb802b08cde938714842). The distinction gives a concrete guard for the dictionary: equal numeric clock lengths do not identify the elliptic torsion group with the multiplicative Frobenius torus. The exact order tiers here are the inversion-pair counts in a cyclic 3-primary subgroup.

## Replay

Direct modular recurrence compares the predicted counts mod p and p² across the listed primes and lengths, excluding discriminant weights from the ordinary test. It also tabulates the first returns mod 53. The outer loops visit 1,205,496 weight residues.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function U(m,a,P){let u=0,v=1;for(let j=0;j<m;j++)[u,v]=[v,(v+a*u)%P];return u;}
function A(g){return g-1-(g%2===0?1:0);}
let cases=0;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59]){
 const P=p*p;
 for(let m=1;m<=72;m++){
  let N=0,N2=0,h=m%p===0;
  for(let a=0;a<P;a++)if((1+4*a)%p!==0){
   if(U(m,a,P)%p===0)N++;
   if(U(m,a,P)===0)N2++;
  }
  const R=(A(gcd(m,p-1))+A(gcd(m,p+1)))/2;
  if(N!==p*R||N2!==(h?p*R:R))throw Error([p,m,N,N2,R]);
  cases+=P;
 }
}
const a53={};for(let a=0;a<53;a++)if(U(27,a,53)===0){let d=[3,9,27].find(k=>U(k,a,53)===0);(a53[d]??=[]).push(a);}
console.log(cases,a53);

```
