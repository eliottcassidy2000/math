# A parity twist yields 248 contacts in the eight-dimensional checkerboard family

This extends [Weil's two-hole lattice, with 144 contacts](https://github.com/eliottcassidy2000/math/blob/f6463f245faee963daa626b2d4669d236e263bab/research/weil-cross-polytope-two-hole-index-four-lattice-symmetry.md). In the same half/quarter-grid construction, replace the two-shore residue set by the eight-coordinate extended Hamming code, and put a nonzero parity character on its integral lifts. The minimal l1 norm is 2, and there are exactly **248** shortest vectors: 128 integer, 112 half-grid, and 8 quarter-grid. This is the sharp count in the specified checkerboard extension family, not a global translative or lattice upper bound. The untwisted code has 240 l1 contacts; the count matches the familiar Euclidean E8 number, but the norm and contact mechanism are different.

## Model and local count

Let D be the integer vectors of even coordinate sum in dimension eight. Take a binary linear code C containing the all-ones vector, every nonzero word of weight at least four, and a linear f:C→F₂ with f(1)=0. View each codeword u as a 0/1 integer vector. Define
```
B_f = { z+u/2 : u in C, z integral, sum(z)=f(u) mod 2 }
h   = e_1+(1/4,...,1/4)
M_f = B_f union (h+B_f).
```
The complement symmetry of C rules out weight six, and doubling forces every supported word to be even in this checkerboard model. We take C even throughout. Thus the only nonzero weights are 4 and 8. Two weight-four words have even intersection (because their sum also has weight 0, 4 or 8), so C is self-orthogonal and dim C≤4. The carry when adding u/2 and v/2 has parity u·v=0; hence B_f is a lattice, and 2h belongs to B_f because f(1)=0. This proves closure. More generally, any choice of one parity lift for each half-residue in this even minimum-four code must be a linear f by the same carry argument. The family fixes the original integer checkerboard, the half-grid all-ones shift, the chosen quarter coset and minimum norm 2.

Integer shortest vectors are ±2e_i and all signed sums of two different basis vectors, giving 128. A weight-four word gives exactly eight half-grid vectors of norm 2 because half of the sixteen sign patterns have the specified parity. Weight eight gives none at that norm. In h+B_f the fractional coordinates for u are 1/4 or 3/4, so the unique nearest representative has all absolute coordinates 1/4; it attains norm 2 precisely when f(u)=1. Indeed nearest rounding subtracts u and must remove the odd integer offset e_1, while |u| is even. No other quarter-grid representative has norm 2. Therefore the count is
```
128 + 8(|C|−2) + #{u in C : f(u)=1}.
```
The maximum is 128+112+8=248, attained exactly when dim C=4 and f≠0.

## Classification and metric stabilizer

In dimension four for C, choose generating rows 1,g1,g2,g3. Label each coordinate by its three bits in the gi. Every nonconstant linear combination of the gi has weight four; hence all seven nontrivial Walsh sums of the coordinate label multiset vanish. Every label of F₂³ occurs exactly once. So C is precisely the affine-function code on F₂³, and its permutation group is AGL(3,2) (preserving the affine coordinate functions forces a coordinate permutation to be affine). All seven nonzero f killing 1 are equivalent: each evaluates the slope on a nonzero geometric direction.

Any linear l1 isometry is a signed permutation. Its permutation π must preserve C. Its sign-flip mask s must belong to C and satisfy f(s)=0, as is seen by applying it to h; the integer offset in the difference from h has even parity. On the half-grid, this sign change contributes parity s·u=0 by self-orthogonality, so π must separately preserve f. Conversely these conditions suffice. The stabilizer is therefore ker(f) ⋊ Stab_AGL(3,2)(f), of order 8·192=1536. The order-192 part consists of eight translations and the 24 linear maps fixing the distinguished direction. This compares to [the face-incidence Hamming construction](https://github.com/eliottcassidy2000/math/blob/672069b22219e7923558d9c1898303fc07aef0de/research/shannon-cross-polytope-40-contact-square-incidence-hamming.md): here a code on eight names specifies an actual half-grid lift, while the length-16 code there is a contact-incidence read. The parity character is extra information, not an unmarked Hamming-code invariant.

## Exact enumeration

Use integer coordinates scaled by four, and enumerate the entire l1 ball of radius eight. The character in the replay is u(0)+u(1).

```js
const C=new Set();
for(let a=0;a<8;a++)for(let b=0;b<2;b++){
 let w=0;
 for(let x=0;x<8;x++){let y=a&x,p=b;for(;y;y&=y-1)p^=1;w|=p<<x;}
 C.add(w);
}
const f=w=>(w^(w>>1))&1;
const z=Array(8).fill(0), count=Array.from({length:9},()=>[0,0,0]);
function gen(j,budget,used){
 if(j<8){
  for(let k=-budget;k<=budget;k++){z[j]=k;gen(j+1,budget-Math.abs(k),used+Math.abs(k));}
  return;
 }
 if(!used)return;
 const odd=z[0]&1;
 if(z.some(v=>(v&1)!==odd))return;
 let w=0,b=-odd;
 for(let i=0;i<8;i++){const u=(z[i]>>1)&1;w|=u<<i;b+=(z[i]-odd-2*u)/4;}
 if(C.has(w)&&(b&1)===f(w)) count[used][odd?2:w?1:0]++;
}
gen(0,8,0);
if(count.slice(0,8).some(x=>x.some(Boolean))||count[8].join()!=='128,112,8')throw Error('shell');

```
