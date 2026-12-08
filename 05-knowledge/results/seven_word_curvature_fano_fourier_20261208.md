# A seven-term mirror between triangle curvature, Fano pencils, and Fourier signature

Read the supplied word (7,5,1,−1,1,5,7) at offsets −3,…,3. This extends the older [5/6/7 hidden compositions and 11](hidden_compositions_5_6_7_eleven_20261113/README.md), [19/37 modular direction layers](prime_geometry_19_37_signed_rails_20261208.md), and the [two-half Fermat reflection](fermat257_path_mirror_field_tower_20261208.md). The exact seven-term source was not located by text search; the constructions below start directly from the supplied word.

## 1. Six is actually a pairing center

Fold at −1: there are three mirrored pairs with values 1,5,7, and one unmatched center of value −1. The four values form the additive rectangle
    (−1,1,5,7) = (−1) + {0,2} + {0,6},     −1+7=1+5=6.
Thus 6 is the flat readout of both opposite sums, not a missing seventh entry to insert. The offsets above the center are 2,6,8 with the last the sum of the first two. Equivalently the third Boolean coordinate controls duplication, not a third independent weight.

Separately the normalized angle excess of a (2,3,n) triangle is
    chi(n)=1/2+1/3+1/n−1=(6−n)/(6n).
For the two outer labels, 5 chi(5)=+1/6 and 7 chi(7)=−1/6. Hence five spherical triangle excesses and seven hyperbolic triangle deficits cancel as a signed sum, with the Euclidean middle at zero. This is a balance of angles, not a gluing assertion. The orbifold normalization at 7 also gives [the Hurwitz −1/42](https://www.labri.fr/perso/zvonkin/Research/hurwitz-arXiv.pdf).

## 2. The Fourier signature literally changes sign at six

Periodize the same Laurent kernel about zero on Z/n and form its real symmetric circulant C_n. Its eigenvalues at n-th roots z are P(z+z^−1), where
    P(X)=7X³+5X²−20X−11.
The sign counts and determinant are exactly

    n   positive  negative   determinant
    5       3         2        225625
    6       3         3      −3095575
    7       3         4          1600
    10      5         5    (not needed)

There are no zero modes at these four periods. In particular
    signature(C_n)/(6n) = chi(n),    n=5,6,7.
At six the operator is nonsingular: the flatness means equal positive and negative counts, not a lost eigenvector. This is a finite spectral identity for this word, not a general curvature law. Period ten already disagrees.

Exact calculation: P(2)=25. At primitive fifth roots the trace satisfies X²+X−1=0, so P reduces to −11X−13, with opposite signs at the two traces and norm −95. This is the old golden trace showing up in the same sensor as 11 and 19 (95=5·19). At order six the real traces 2,1,−1,−2 have eigenvalues 25,−19,7,−7 with multiplicities 1,2,2,1. At primitive seventh roots X³+X²−2X−1=0, and P reduces to −2(X+1)(X+2): two traces give negative and one positive, each twice. Its cubic norm is 8. At ten the extra primitive tenth-root relation is X²−X−1=0, so P reduces to 1−X with opposite signs; combine with the fifth-root traces, 2 and −2.

At n=7, C_7 is the symmetric part of a **literal weighted Paley tournament**, minus the identity: use directed residue steps H={1,2,4}, of respective weights 1,5,7. Then W+W^T−I gives the word. This is an energy probe attached to the orientation, not its Hamilton count. The exact integral Smith factors are
    1,2,2,2,2,2,50.
Indeed det=1600=2^6·5²; mod 2 all entries are one and rank is one. Mod 5 the only zero Fourier mode is z=1: on the other modes the factors X+1 and X+2 cannot vanish, since the seventh trace polynomial evaluates to +1,−1 at −1,−2. The roots of z^7−1 are simple in characteristic 5, hence rank six. These two rank checks determine the Smith factors. In particular the cokernel is (Z/2)^6 ⊕ Z/25: a six-bit parity loss and one odd phase of order 25, not two independent phases of order five.

## 3. The Fano pencil is the geometric mirror, but a Singer wheel is not

Take the seven nonzero vectors (a,b,c) in F2³ and give them weight −1+2a+6b. The point h=(0,0,1) is the center −1, and v→v+h pairs the remaining six into values 1,5,7. On the full cube the missing origin is a second −1; restoring it completes the rectangle with two copies of each corner. Equivalently the weight has only constant and two linear Walsh characters, 3−(−1)^a−3(−1)^b. This is an exact 3+1 footprint, with the third comparison silent in the weight but not in the geometry.

The three lines through h have sums 1,9,13. The four other lines each take one point from each pair and hence all sum to 13. Since the total is 25, the three pencil complements have sums 24,16,12. In fact, any three pair-constant weights and any center weight give this same uniform off-pencil mechanism. This recovers the previous {1,3,7,9} and 12/16/24 themes as specific point or line reads, not identical structures.

There is an exact conflict with **cyclic** reflection. Label the same Fano plane by a Singer clock F8^× of order 7. On the wheel centered at 1, the reciprocal pair v,v^−1 would be on a line through 1 only if v+v^−1=1. That forces order three, absent in F8^×. Thus none of the mirror pairs from a Singer wheel is one of the three additive pencil pairs. On the 21-point PG(2,4) wheel the same no-go holds: if 1,u,u^−1 represent distinct collinear projective points, then u satisfies a quadratic over F4; a nonbase u in F64 has degree three. More generally the nontrivial reciprocal pairs on lines through 1 in a Singer wheel over Fq occur exactly inside a quadratic subfield, when one exists. (A projective reciprocal singleton is not a pair.) This is why both the 7 and the 21 clocks need a seam marker if the desired pairing is a pencil rather than a clock reflection.

## Exact finite replay (JavaScript)

```js
const check=b=>{if(!b)throw Error("failed")};
const w=[7,5,1,-1,1,5,7], mod=(x,n)=>(x%n+n)%n;
function det(n){
  let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
    BigInt(w.reduce((s,x,k)=>s+(mod(k-3,n)===mod(j-i,n)?x:0),0))));
  let q=1n,sign=1n;
  for(let k=0;k<n-1;k++){
    let r=A.findIndex((a,i)=>i>=k&&a[k]!==0n);if(r<0)return 0n;
    if(r!==k){[A[r],A[k]]=[A[k],A[r]];sign=-sign;}
    for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){
      let b=A[i][j]*A[k][k]-A[i][k]*A[k][j];check(b%q===0n);A[i][j]=b/q;
    }
    for(let i=k+1;i<n;i++)A[i][k]=0n;q=A[k][k];
  }return sign*A[n-1][n-1];
}
check([5,6,7].map(det).join()==="225625,-3095575,1600");
let h=4,W=v=>-1+2*(v&1)+6*((v>>1)&1), seen=new Set(), pencil=[],other=[];
for(let a=1;a<8;a++)for(let b=a+1;b<8;b++){
  let l=[a,b,a^b].sort((a,b)=>a-b),key=l.join();if(seen.has(key))continue;
  seen.add(key);(l.includes(h)?pencil:other).push(l.reduce((s,v)=>s+W(v),0));
}
check(pencil.sort((a,b)=>a-b).join()==="1,9,13"&&other.join()==="13,13,13,13");
```
