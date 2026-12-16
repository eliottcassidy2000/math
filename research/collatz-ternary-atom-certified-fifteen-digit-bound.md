# Faster certified computation of deep ternary Collatz atoms

In [Lagrange's seed-density model](https://github.com/eliottcassidy2000/math/blob/d07555abd9dd1ebb2407994f9ed7cf6a4d7a934c/research/collatz-three-adic-atom-block-contraction.md), write \(M_h\) for the largest probability of any normalized table residue after \(h\) odd hops mod \(3^h\). The certified bound improves from \(O(0.538248^h)\) to
\[
M_h=O(0.512822^h).
\]
The lower bound \(2^{-h}\) still holds. The computation also certifies a **unique** largest residue \(-3\bmod3^h\) at every depth \(2\le h\le15\); no claim for larger depths is needed or made.

## Lift only the live ternary precision

The normalized transition is \(x\mapsto (3x+1)2^{-a}+1\), with weight \(2^{-a}\) for \(a\ge1\) independently in natural density. To compute depth \(h\), use the previous vector modulo \(3^{h-1}\), not a full \(3^h\)-state vector for all intermediate steps: each fixed \(a\) injects that previous state space into the new one. For a given destination and \(a\), there is at most one prior state. This is the precision analogue of dropping one old digit in a ternary suffix inverse.

Truncate \(a\) at \(A=45\) and store lower bounds as integers on scale \(Q=2^{52}\). Each transition rounds down after dividing by \(2^a\). If the prior coordinatewise error in this scale is at most \(E_{h-1}\), the error in a new coordinate from prior errors is at most \(E_{h-1}\sum_{a=1}^A2^{-a}\le E_{h-1}\), thanks to the one-input property. The local integer truncations cost at most \(A\) and the omitted weight costs at most \(Q2^{-A}\). Thus \(E_h\le h(A+Q2^{-A})=173h\), uniform over the exponential number of cells. There is no accumulated rounding allowance per source-destination pair. Every JS update below is exact binary arithmetic: integer cell arrays stay below \(2^{52}\); divisions by powers of two are exact at this scale before flooring; all modular addresses are small integers. At depth fifteen the leading integer lower bound is 200932958762 and the uniform error is 2595. The final test uses integer powers, not a floating comparison of roots.

Use \(M_{h+k}\le M_h M_k\) from Lagrange to get the all-depth bound. This is a statement about the distribution over seeds. Neither the certified maximum at finitely many depths nor the decay rate proves an along-orbit frequency bound.

```js
const H=15,A=45,Q=2**52;let v=new Float64Array([Q]);const rows=[];
for(let h=1;h<=H;h++){
 const m=3**h,w=new Float64Array(m);let inv=1;
 for(let a=1;a<=A;a++){
   inv=inv%2?(inv+m)/2:inv/2;const den=2**a;
   let y=(inv+1)%m,z=3*inv%m;
   for(let i=0;i<v.length;i++){
     w[y]+=Math.floor(v[i]/den);
     y+=z;if(y>=m)y-=m;
   }
 }
 let p=-1,s=-1,j=-1;
 for(let i=0;i<m;i++){
   const z=w[i];if(z>p){s=p;p=z;j=i;}else if(z>s){s=z;}
 }
 const E=h*(A+2**(52-A));
 if(h>=2&&(j!==m-3||p-s<=E))throw Error("top atom not certified");
 rows.push([h,j,p,s,E]);v=w;
}
const [h,j,p,s,E]=rows.at(-1);
if(p!==200932958762||E!==2595||BigInt(p+E)*1000000n**15n>=4503599627370496n*512822n**15n)throw Error("rate");
console.log(rows);
```
