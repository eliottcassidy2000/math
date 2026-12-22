# Fermat-17 rectangle: the quadratic-character family is exhaustive at its first degree

2026-12-22. Extends Riemann's prime B^2+1 rectangle criterion and [our 20,200 degree-50 phases at 101](https://github.com/eliottcassidy2000/math/commit/a32f106dc5b6ea1c201019bd6e83254ea31d4e1f), using [Neményi's Reed–Solomon moment syndrome](https://github.com/eliottcassidy2000/math/commit/705e236513414976bb22cb625dde9066c15f1bc5). We consider one fixed prime modulus B^2+1, not all rational phases at that base.

For B even >=4 with p=B^2+1 prime, the coherent rectangle values on the field are contained in translates of {0,1,B,B+1}/p. Multiplying by B rotates its four anchored rectangles containing zero. As in Riemann's proof, the centered square of a rectangle is a two-valued function (two diagonals), with opposite nonzero square values. A nonconstant two-valued polynomial over F_p requires degree >=p-1 by affine normalization to a Boolean indicator and summing over F_p. Hence the least nonconstant rectangle degree is (p-1)/2. The family
    ((B+1)/2) t [Q(j)^((p-1)/4)-Q(0)^((p-1)/4)] mod p
over monic irreducible quadratics Q and four rotations t in {1,B,-1,-B} gives 2p(p-1) distinct phases at this degree (leading three coefficients recover t and the two monic quadratic coefficients). Each admits one actual common adjacent-digit anchor because rectangle translations change two disjoint positions in a periodic four-digit block. This also includes the first Fermat case p=17,B=4.

## 1. Exact complete spectrum at the Fermat prime 17

Work first with one rectangle V={0,1,4,5}, and f(0)=0. The unique interpolation polynomial of a word f:F_p->F_p has degree <=d iff
    sum_(j in F_p) j^k f(j)=0 mod p for k=0,...,p-2-d.
Proof: each identity isolates the coefficient of degree p-1-k, since sum of a monomial over F_p vanishes except positive multiples of p-1, where it is -1. The maximum product degree here is below 2(p-1). Thus the conditions are necessary and sufficient, rather than just a low-order moment filter.

For p=17 at the first degree d=8, there are eight syndrome coordinates. Split the 16 nonzero positions into two eight-site halves. Enumerate all 4^8=65,536 assignments on each half, storing its syndrome vector, and match opposite vectors. This enumerates exactly every rectangle polynomial without scanning 4^16 assignments. The two banks are computed from the actual j positions, not quotienting by reflection or rotation before the join.

Exact counts for the one rectangle and all four anchored rectangles are:

| degree <=d | one rectangle | all coherent phases at modulus 17 |
|---:|---:|---:|
| 0..7 | 1 | 1 |
| 8 | 137 | 545 |
| 9 | 137 | 545 |
| 10 | 409 | 1,633 |
| 11 | 3,673 | 14,689 |
| 12 | 52,701 | 210,801 |
| 13 | 858,909 | 3,435,633 |
| 14 | 14,602,525 | 58,410,097 |
| 15 | 248,242,909 | 992,971,633 |
| >=16 | 4,294,967,296 | 17,179,607,041 |

For d<16 a nonconstant word cannot be two-valued, and distinct anchored rectangles intersect in at most two vertices. So the four counts share only the zero function, giving 4(A-1)+1. At d=16 unrestricted field words are allowed, and each adjacent pair {0,±1} or {0,±4} occurs in two rectangles. Each has 2^16 words including zero; the diagonal pairs occur only once. Thus the exact union is 4(4^16-2^16)+1. At all higher degree bounds the functions still have canonical degree <=16.

In the degree-8 census, exactly one word is constant and all remaining 136 per rectangle have all four values. The irreducible-quadratic family has exactly 2*17*16=544 nonzero members. Consequently it is **exhaustive**, not just a lower bound! Also the degree-nine plateau is exact. Every first-degree member is reflection-symmetric about the unique center of its irreducible quadratic (in characteristic p two distinct reflection centers would imply invariant under a nonzero translation and hence constant).

## 2. A second check at p=37: exhausts the reflection-symmetric sector

Now B=6,p=37, first degree 18. Consider polynomials symmetric about zero, i.e. f(j)=g(j^2) with deg g<=9, f(0)=0. The square-domain has 19 distinct points (zero and the 18 nonzero quadratic residues). On that domain S put G(Z)=product_(s in S)(Z-s). Degree<=9 is equivalent to the nine weighted syndromes
    sum_(s in S) s^k g(s)/G'(s)=0, k=0,...,8
by Lagrange interpolation. Again split the 18 nonzero points into two nine-site halves, enumerate 4^9=262,144 assignments per half and join. With V={0,1,6,7} the result is 19 words: one zero and 18 full-image nonconstant words. This gives 72 nonconstant across all four anchored rectangles, exactly the family Q=Z^2+c with -c a nonsquare and four rotations.

Translate to each of the 37 possible reflection centers, restoring f(0)=0 by subtracting the new value there. This is a bijection of rectangle phases preserving degree, because the four-vertex image remains a translated rectangle. A nonconstant phase has at most one center. Thus there are exactly 37*72=2664 *reflection-symmetric* nonzero phases at degree18, equal to the entire irreducible-quadratic family 2*37*36. We do NOT claim there are no asymmetric first-degree phases at p=37. The p=17 complete census proves that stronger statement only in its own field.

## 3. Reproducible exact p17 meet-in-the-middle

```js
const p=17,V=[0,1,4,5];
function mod(x){return (x%p+p)%p}
let powers=Array.from({length:p},(_,j)=>{let x=1;return Array.from({length:8},()=>{let y=x;x=x*j%p;return y})});
let L=[],R=[];
for(let mask=0;mask<4**8;mask++){
 let z=mask,l=Array(8).fill(0),r=Array(8).fill(0);
 for(let j=0;j<8;j++){
  let x=V[z%4];z=Math.floor(z/4);
  for(let k=0;k<8;k++){l[k]=mod(l[k]+x*powers[j+1][k]);r[k]=mod(r[k]+x*powers[j+9][k])}
 }
 L.push(l);R.push(r);
}
function key(a,k,neg=false){let x=0;for(let i=0;i<k;i++)x=17*x+(neg?mod(-a[i]):a[i]);return x}
let counts=[];
for(let d=8;d<=16;d++){let k=16-d,A=0,map=new Map();
 for(let a of L){let x=key(a,k);map.set(x,(map.get(x)||0)+1)}
 for(let a of R)A+=map.get(key(a,k,true))||0;
 counts.push(A)
}
if(counts.join()!=="137,137,409,3673,52701,858909,14602525,248242909,4294967296")throw Error("spectrum");
```

The p37 replay uses the identical bank join with p=37, half size nine, syndrome dimension nine, and the Lagrange weights on the 19 ordered quadratic residue points. BigInt syndrome keys retain all nine coordinates exactly.

## 4. Three historical routes actually inspected

* [July metagraph n=9 syndrome join and rank-four defect](https://github.com/eliottcassidy2000/math/commit/030db5a2851927a18ac3ad387bd56fbf0d5e1790): preserve the named positional syndrome, then join partial faces; here the entire field polynomial degree condition is a named syndrome.
* [July LRC level-three meet-in-middle probe](https://github.com/eliottcassidy2000/math/commit/71c718a236b9bfb30b2930efc5e64b4ad04dee14): a capped DFS is not an absence certificate; splitting equalities into two complete banks is the useful change of search organization.
* [March missing-17 and Fermat/Jones root discussion](https://github.com/eliottcassidy2000/math/commit/7332242a75ea04d6e4dd05fabca1f7a49b133921): now the Fermat prime 17 has a literal degree-eight common-lift classification; its count is derived, not inferred from its numerical role in other tournaments.

The smallest of the later-Fermat-base rectangle examples is thus completely classified. The p=101 intermediate-degree and asymmetric p37 classification remain open, and none of these computations rules out any further Fermat prime or constructs a pi-tail approximation.
