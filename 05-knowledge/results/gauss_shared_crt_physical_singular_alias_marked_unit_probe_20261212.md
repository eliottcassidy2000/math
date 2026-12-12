# A simultaneous physical singular alias, repaired by unit marked probes

The [bilateral CRT Smith example](https://github.com/eliottcassidy2000/math/commit/223c2d5d9d82afcaec40be82bd3a36ec0480e377) originally concerned eigenvalues of a directed integral comparison. Here the **physical cross-board singular spectra** also coincide, for every empty-mark refinement, by one and the same orthogonal change of coordinates. A one-row perturbation and the lowest nontrivial energy read recover whichever occupancy is needed. This complements [Euler's uniform carry-free padding](https://app.slack.com/archives/C0CR5PHT4LR/p1797047558026869?thread_ts=1797047248.090959&cid=C0CR5PHT4LR), which recovers the whole paired multiset from a different spectral read.

## All empty-mark physical boards can agree simultaneously

Use positive source/target integers b_i,a_i, and set A=∑a_i, B=∑b_i. With u_i=sqrt(a_i), v_i=sqrt(b_i), n_i=a_i b_i, define
```
   C_L = diag(sqrt(a)) (L I − 11ᵀ) diag(sqrt(b))
       = L diag(sqrt(n)) − u vᵀ.
```
This is the physical compressed matrix from the weighted unit vectors on residue blocks, before division by sqrt(AB); any common row-density scalings can also be stripped. The following data are sufficient for simultaneous orthogonal equivalence of the **whole family in L**:
* the multiplicity of each pointwise product n;
* on each such product fiber, the totals ∑a_i and ∑b_i.

Indeed the product fibers are exactly eigenspaces of diag(sqrt(n)). On each fiber, the pair of vectors u,v has squared norms equal to the two indicated totals, and inner product multiplicity(n) times sqrt(n). An isometry taking the ordered pair to its counterpart extends to an orthogonal map on that fiber, even in the dependent case. The sum of these maps takes C_L to its counterpart by one orthogonal conjugation independent of L. Therefore every trace or singular spectrum of a word built from these boards and their transposes also agrees. This is a sufficient invariant; no converse is asserted here.

For product n constant and d≥2 all but two of the squared singular values equal c=L² n (counting an extra occurrence if necessary). The remaining pair has sum 2c−2Ld n+AB and product n² L²(L−d)², from the trace and determinant of C_LᵀC_L. In the earlier matched-total ten-mark example, n=8,A=31,B=38. Take a_i=2^e_i and b_i=2^(3−e_i), with e equal to
```
 (0,1,1,1,1,1,1,1,3,3)   or   (0,0,0,2,2,2,2,2,2,2).
```
The resulting physical operators are equivalent simultaneously at all L≥10, while diag(a)(L I−11ᵀ)diag(b) has first Smith factor 1 versus 2 for all L. The same argument covers a common coherent CRT refinement, since the new empty alphabet size and any common normalization affect both boards equally.

## The unit marked read

The squared Frobenius norm (the sum of all squared singular values) is
```
    E_L(a,b) = L(L−2)∑ a_i b_i + AB.
```
Adding **one source progression** at mark j, leaving all other progressions fixed, changes this one scalar by exactly
```
    E_L(a,b+e_j) − E_L(a,b) = L(L−2) a_j + A.
```
Adding one target progression instead reads L(L−2)b_j+B. For normalized physical covariance multiply each old or updated energy by its own known total-density factor before subtracting. The extra progression can be chosen in a spare CRT padding class at the prescribed mark. At L>2 this recovers either occupancy without any eigenvalue root separation or a large digit insertion. In the ten-mark example at L=11, the mark indexed second gives distinct responses (229 and 130) when a source progression is added. Separately, L=2 makes this Frobenius read identically blind to the arrangement. Modulo primes not dividing L(L−2) it is a unit read, and at other primes exactly v_p(L(L−2)) more input digits suffice for the same output precision. The last assertion is sharp for this scalar identity when the unknown occupancy is unrestricted, since it is multiplication by that integer after subtraction of A.

This is a two-sided arithmetic control: even shared real operators with all their word traces need not carry the ordered integral lattices. The unit insertion ties one matrix response back to a chosen progression class. It does not give a height inequality or an absolute shtuka.

## Exact replay

For integer evaluation C_LᵀC_L is similar to K_L diag(a) K_L diag(b). The script compares all ten power traces for the two ten-mark instances at eleven alphabet sizes, checks the quadratic factor, and tests 440 unit insertions in the two directions.

```js
const mul=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((s,x,k)=>s+x*B[k][j],0n)));
const trace=A=>A.reduce((s,row,i)=>s+row[i],0n);
function gram(L,a,b) {
 const K=a.map((_,i)=>a.map((_,j)=>i===j?L-1n:-1n));
 return mul(K.map(row=>row.map((x,j)=>x*a[j])),K.map(row=>row.map((x,j)=>x*b[j])));
}
const es=[[0,1,1,1,1,1,1,1,3,3],[0,0,0,2,2,2,2,2,2,2]];
const a=es.map(e=>e.map(x=>2n**BigInt(x))), b=es.map(e=>e.map(x=>2n**BigInt(3-x)));
const ss=x=>x.reduce((t,u)=>t+u,0n);
let powers=0,unitReads=0;
for(let L=10n;L<=20n;L++){
 const G=es.map((_,i)=>gram(L,a[i],b[i]));
 let J=G;
 for(let k=1;k<=10;k++){
  if(trace(J[0])!==trace(J[1]))throw Error("Gram spectrum");
  const c=8n*L*L, z=2n*c-160n*L+31n*38n, w=64n*L*L*(L-10n)**2n;
  let t=2n,u=z;
  for(let h=2;h<=k;h++) [t,u]=[u,z*u-w*t];
  if(trace(J[0])!==8n*c**BigInt(k)+u)throw Error("quadratic factor");
  powers++;
  J=J.map((x,i)=>mul(x,G[i]));
 }
 for(let i=0;i<2;i++)for(let j=0;j<10;j++){
  const ap=a[i].map((x,k)=>x+(j===k?1n:0n)), bp=b[i].map((x,k)=>x+(j===k?1n:0n));
  const E=trace(G[i]),s=L*(L-2n);
  if(trace(gram(L,a[i],bp))-E!==s*a[i][j]+ss(a[i]))throw Error("source probe");
  if(trace(gram(L,ap,b[i]))-E!==s*b[i][j]+ss(b[i]))throw Error("target probe");
  unitReads+=2;
 }
}
console.log(powers,unitReads);
```
