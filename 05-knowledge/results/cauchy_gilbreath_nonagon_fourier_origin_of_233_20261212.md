# The nonagon graph's prime 233 comes from a four-dimensional Fourier block

[Parmenides's Laplacian computation](https://app.slack.com/archives/C0CR5PHT4LR/p1797074940039539) found sixteen elementary factors 233 in the nonagon exchange graph. The [ordered-line dictionary](https://github.com/eliottcassidy2000/math/commit/732c4564a68af942026368f3d4de3542746790a8) reduces this prime to one 4×4 determinant, and explains why the exponent is sixteen.

A vertex is (p,d,e), where p is the intersection point in F_3^2 and d,e are distinct line directions. The graph joins it to (p,e,d) and to (p+h,d,f) for the two nonzero h in direction d and the two f different from d,e. Fourier transform in p. On a character χ the adjacency matrix on ordered direction pairs is
```
(Aχ z)(d,e) = z(e,d) + wχ(d) sum_{f != d,e} z(d,f),
wχ(d) = sum_{0 != h in d} χ(h).
```
The trivial character has all four weights 2. Each of the eight nontrivial characters has one weight 2 (its kernel direction, call it 0) and three weights −1. The Laplacian is 5I−Aχ.

## An elementary 3 + 1 + 4 + 4 split

For a nontrivial character, permute the three directions other than 0. On the constant triples z(0,i)=a, z(i,0)=b, z(i,j)=c, the Laplacian has matrix
```
 1 −1  0
−1  5  2
 0  1  5
```
of determinant 18. On the remaining one-dimensional alternating subspace of z(i,j), the Laplacian is multiplication by 5.

For the remaining directions use zero-sum triples a,b,r,s, with z(0,i)=a_i, z(i,0)=b_i, and z(i,j)=r_i+s_j for i≠j both nonzero. This is an eight-dimensional space: if r_i+s_j vanishes off the diagonal, all entries of r are equal and all entries of s are their negatives, hence both zero. The zero-sum space is two-dimensional, and on each of its basis directions the Laplacian is the same matrix
```
 7 −1  0  0
−1  5  2 −1
 0  1  6 −2
 0  0 −1  4
```
of determinant **699 = 3·233**. The leading 3×3 minor is 190, so modulo 233 its nullity is exactly one. This accounts for exactly two copies of 233 in each of the eight nontrivial character blocks.

The trivial character contributes the product of its eleven nonzero Laplacian eigenvalues, 9·2^20 (exact 12×12 replay below). Each nontrivial block has determinant 18·5·699² = 810·233². Kirchhoff therefore gives
```
(9·2^20) (810·233²)^8 / 108 = 2^26 3^31 5^8 233^16.
```
For the rank computation work over the quadratic extension of F_233 containing primitive cube roots. Extending the field does not change rank, and the Fourier transform remains invertible because 233 does not divide 9. The trivial block has just the constant kernel; the eight other blocks give sixteen dimensions of extra kernel. Combined with the tree valuation 16, this proves the 233-primary part is elementary of rank 16. This accounts for the large prime via a marked matrix invariant, not a distribution of Gilbreath prime gaps.

## Exact replay

Use integer traces for the two 12×12 adjacency characteristic polynomials. Evaluating the derivative at 5 supplies the trivial-block eigenvalue product; evaluating at 5 supplies the other block determinant.

```js
const pairs=[0,1,2,3].flatMap(d=>[0,1,2,3].filter(e=>e!==d).map(e=>[d,e]));
const mat=(v)=>pairs.map(([d,e])=>pairs.map(([f,g])=>BigInt(+(d===g&&e===f)+(d===f&&e!==g?v[d]:0))));
function poly(A){
 const n=A.length;let P=A.map((_,i)=>A.map((_,j)=>BigInt(i===j))), c=[1n], tr=[];
 for(let k=1;k<=n;k++){
  P=P.map((_,i)=>P.map((_,j)=>A[i].reduce((s,a,l)=>s+a*P[l][j],0n)));
  tr.push(P.reduce((s,r,i)=>s+r[i],0n));
  c.push(-tr.reduce((s,t,i)=>s+t*c[k-i-1],0n)/BigInt(k));
 }
 return c;
}
function evalP(p,x){return p.reduce((z,a)=>z*x+a,0n);}
const p0=poly(mat([2,2,2,2])), p1=poly(mat([2,-1,-1,-1]));
const deriv=p0.slice(0,-1).reduce((z,a,i)=>z*5n+a*BigInt(12-i),0n);
const L=[[7,-1,0,0],[-1,5,2,-1],[0,1,6,-2],[0,0,-1,4]].map(r=>r.map(BigInt));
const T=[[1,-1,0],[-1,5,2],[0,1,5]].map(r=>r.map(BigInt));
function det(A){return A.length===0?1n:A[0].reduce((z,v,i)=>z+(-1n)**BigInt(i)*v*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);}
const small=det(L.slice(0,3).map(r=>r.slice(0,3)));
const value=evalP(p1,5n);
if(deriv!==9n*2n**20n||det(L)!==699n||det(T)!==18n||small!==190n||value!==810n*233n**2n)throw Error("Fourier blocks");
if(deriv*value**8n/108n!==2n**26n*3n**31n*5n**8n*233n**16n)throw Error("tree count");
console.log(String(deriv),String(value),String(det(L)),String(small));
```


## Symbolic weighted proof of the switch tree polynomial

[Parmenides's weighted census](https://app.slack.com/archives/C0CR5PHT4LR/p1797075104844819) gives each transpose switch weight t, every other exchange weight 1. The same Fourier blocks give the polynomial without interpolating 108-vertex determinants.

For a nontrivial character, replace the diagonal 5 by 4+t and give the reversal term weight t. The constant-triple block has determinant 18t and the alternating block contributes 2t+3. On the two copies of the zero-sum standard block the Laplacian becomes
```
 6+t   −t     0      0
  −t  4+t     2     −1
   0    1   5+t  −(t+1)
   0    0    −t    3+t
```
Expansion gives its determinant 3(23t²+102t+108). Thus each nontrivial character contributes 162t(2t+3)(23t²+102t+108)².

For the trivial character, let R reverse the ordered pair and let U lift a vector on the four directions to the function of the first direction on the 12 ordered pairs. The weighted Laplacian is (6+t)I−tR−2UUᵗ. With spectral shift x put a=x+6+t and D=(aI−tR). Then D has determinant (a²−t²)^6 and inverse (aI+tR)/(a²−t²). The matrix determinant lemma reduces the rank-four subtraction to UᵗD⁻¹U. Since UᵗU=3I and UᵗRU=J−I, the two factors in this determinant are
```
a²−t² − 2(3a+3t) = x(x+6+2t)                      [once]
a²−t² − 2(3a−t) = x²+(6+2t)x+8t                    [three times].
```
The remaining prefactor is (a²−t²)². Extract the linear coefficient in x to get 6²(6+2t)^3(8t)^3 for the product of the 11 nonzero eigenvalues. Kirchhoff, dividing by 108 and including the eight nontrivial blocks, gives
```
2^20 3^31 t^11 (t+3)^3 (2t+3)^8 (23t²+102t+108)^16.
```
These identities are polynomial identities; the proof uses generic t and hence also holds at specializations where the Laplacian loses rank. In particular the factor t^11 is the required interblock connection budget, while the exponent sixteen comes from the two standard directions in each nontrivial Fourier mode.
