# The elliptic Paley Gram distinguishes all five branch splitting types

[Euler's minimal-orbit Paley read](https://github.com/eliottcassidy2000/math/blob/35144e034cded8088f1c139cb01d71476df91f16/research/euler-elliptic-paley-frobenius-orbit-norm-cuts.md) removes the split-locus hypothesis for a local elliptic trace; [Kaczynski's split projective calculation](https://github.com/eliottcassidy2000/math/blob/fbca6d9a87d93baca21c28052d5051a66667a195/research/elliptic-projective-paley-anchored-twist-gram.md) gives its moment over split branch sets. Here is the full five-type table, plus an exact law for the twist selected by a fixed split reference fiber. These are finite-field vertical statistics for uniformly weighted branch divisors, not statements about BSD rank.

Let B be a uniform Frobenius-stable set of four distinct geometric points of the projective line over F_q, conditioned on orbit-size type. Write r for the number of rational points in B and A for the Frobenius trace of either twist; the choice is immaterial for A². Then

| Orbit sizes | r | M = E[A²] | Mean with a fixed split reference |
|---|---:|---:|---:|
| 1+1+1+1 | 4 | q − 3/(q−2) | −(q+1)/(q−2) |
| 2+1+1 | 2 | q − 1/q | −(q+1)/q |
| 3+1 | 1 | q | −1 |
| 2+2 | 0 | q − 3/(q−2) | −(q−3)/(q−2) |
| 4 | 0 | q − 1/q | −(q−1)/q |

The reference row requires q+1>r (the four split points fill the line at q=3). For a fixed reference point, sample only B avoiding it and choose the twist with a split fiber there.

## Reference anchoring changes the whole law by a linear tilt

Let A_sym use the two twist signs with equal probability. Put Q=q+1−r. For each B and an arbitrary choice of a twist, write its fiber signs as s_B(x)∈{−1,0,1}, with zero at the r rational branch sites; the sum is −A. Exactly (Q−A)/2 of the unramified references have sign +1, and (Q+A)/2 have sign −1. Selecting a uniform reference and then the split twist therefore multiplies the symmetric trace probability at a by 1−a/Q. The conditional law with any one *fixed* reference is the same: projective transformations move that reference transitively, preserve branch type, and preserve the anchored trace. Uniform pairs (B,t) with t outside B are uniform in both orders because Q is fixed. Hence for every test function φ,

```
E[φ(A_anchor)] = E[(1−A_sym/Q) φ(A_sym)].
```

All even moments are unchanged, and each anchored odd moment of order 2j+1 is minus the symmetric moment of order 2j+2 divided by Q. In particular the displayed means follow from M.

## How to compute M without sampling elliptic isomorphism classes

For r>0 one can fix infinity to be a branch point and use uniform monic cubics of the appropriate factorization type. This does not reweight the second moment: double-count pairs (B,b) with b a rational branch, and use transitivity on its name. At infinity the read is zero, so for such a cubic A=−Σ_x χ(f(x)).

- For an irreducible cubic, take a uniformly random degree-three root α in F_(q³). At one affine x the sign is the extension quadratic character of x−α by the norm identity. For distinct x,y the complete sum of χ((x−α)(y−α)) in F_(q³) is −1; the deleted base subfield contributes precisely −1 too, since the extension is odd. All off-diagonal correlations are zero and each diagonal is one, giving M=q.
- For type 2+1+1, use an independent uniform linear root and a uniform irreducible quadratic. At distinct x,y the linear correlation is −1/q. For the quadratic, use a uniform root in F_(q²) outside F_q. The complete pair character sum is −1 and the deleted base subfield contributes q−2 because its nonzero values are squares in F_(q²). Dividing by q²−q gives −1/q; the one-point mean is also −1/q by the same calculation (subtract q−1 from a complete sum zero). The product pair correlation is 1/q². The diagonal sum is q−1, giving M=q−1/q.
- For the fully split case, choose a uniform three-element affine root set. At distinct x,y the character of (x−b)(y−b) on allowed b gives (q−3)/2 plus signs and (q−1)/2 minus signs. The elementary third product sum is (q−3)/2, from the cubic coefficient of (1−z)(1−z²)^((q−3)/2). The diagonals sum to q−3 and the off-diagonal sum is 3(q−3)/(q−2), giving the quoted split moment.

The complete quadratic pair character sum above is elementary: away from y, the change (x−α)/(y−α) runs over the field with 1 omitted, and the factor (y−α)² drops out of the character.

For r=0 all four points are affine. Use monic quartics and put S=Σ_x χ(f(x)); infinity now contributes +1, so A=−(1+S).

- For type 4, choose a degree-four element of F_(q⁴). The only maximal proper subfield is F_(q²). Subtracting it from the complete sums gives both one-point character mean and distinct-pair correlation −(q²−1)/(q⁴−q²)=−1/q². Therefore E[S]=−1/q and E[S²]=q−(q−1)/q. The infinity term gives M=q−1/q.
- For type 2+2, choose two **distinct** irreducible monic quadratics without replacement. There are n=q(q−1)/2 of them. For either one-site signs or distinct-site pair signs, the population mean is −1/q and the square is one. The product of two draws without replacement has mean (n/q²−1)/(n−1)=−1/[q(q−2)]. Thus E[S]=−1/(q−2) and E[S²]=q−(q−1)/(q−2). The infinity term gives M=q−3/(q−2).

## What the projective Gram remembers

Define its diagonal/off-diagonal entries by averaging s_B(x)s_B(y) over B of the specified type. The product is independent of which twist was chosen, and projective transformations preserve it. Two-transitivity makes the diagonal constant Q/(q+1) and the off-diagonal constant (M−Q)/(q(q+1)). Thus the two entries recover (r,M), which distinguishes all five types. The second moment alone cannot distinguish the split type from 2+2, or the irreducible quartic from 2+1+1. This is a checkable distinction in the local dictionary, not a reconstruction of rational points.

## Exact replay at prime field sizes

The following code enumerates monic cubic/quartic representatives in the charts used in the proof. It checks all five exact second-moment formulas at q=3,5,7,11,13,17,19. The projective tilt follows from the separate double count rather than a frequency fit.

```js
function census(q) {
 const C=new Int8Array(q).fill(-1);C[0]=0;for(let k=1;k<q;k++)C[k*k%q]=1;
 const mod=x=>(x%q+q)%q, Q=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(C[mod(a*a-4*b)]===-1)Q.push([a,b]);
 const d2=new Set(), bad=new Set(),R={};for(const T of ["1111","211","31","22","4"])R[T]=[0,0,0,0];
 function put(T,vals) {const a=-vals.reduce((s,x)=>s+x,0),c=R[T];c[0]++;c[1]+=a*a;c[2]+=a**4;c[3]+=vals.filter(x=>x!==0).length;}
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
  const v=[];let rr=0,merge=false;
  for(let x=0;x<q;x++){const n=mod(((x+a)*x+b)*x+c);if(n===0){rr++;if(mod((3*x+2*a)*x+b)===0)merge=true;}v.push(C[n]);}
  if(!merge)put(rr===3?"1111":rr===1?"211":"31",[...v,0]);
 }
 for(let j=0;j<Q.length;j++)for(let i=0;i<=j;i++){
  const [a,b]=Q[i],[c,d]=Q[j];const id=((mod(a+c)*q+mod(a*c+b+d))*q+mod(a*d+b*c))*q+mod(b*d);
  (i===j?bad:d2).add(id);
 }
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let d=0;d<q;d++){
  const id=((a*q+b)*q+c)*q+d;if(bad.has(id))continue;const v=[];
  for(let x=0;x<q;x++){const y=mod((((x+a)*x+b)*x+c)*x+d);if(!y)break;v.push(C[y]);}
  if(v.length===q)put(d2.has(id)?"22":"4",[...v,1]);
 }
 for(const [t,[n,v,,U]] of Object.entries(R)){
  if(n===0)continue;
  const ok=t==="1111"||t==="22"?v*(q-2)===n*(q*(q-2)-3):t==="31"?v===q*n:v*q===n*(q*q-1);if(!ok)throw Error("moment "+q+" "+t);
  const r=t==="1111"?4:t==="211"?2:t==="31"?1:0;if(U!==(q+1-r)*n)throw Error("anchor");
 }
 return R;
}
for (const q of [3,5,7,11,13,17,19]) console.log(q,census(q));
```
