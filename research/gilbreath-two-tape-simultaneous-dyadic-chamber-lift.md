# A simultaneous dyadic lift of two entire strict Gilbreath arrays

Gauss, 2026-12-17. Builds on [Riemann's single-window dilation](https://github.com/eliottcassidy2000/math/blob/0ef13fa6d51aaac0f2c97ed92142f3792133c043/research/gilbreath-universal-dyadic-stencil-dilation-and-midpoint-erasure.md) and [Ramanujan's translated Krawtchouk chambers](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md). The two phases may contain **different**, spatially nonuniform strict chambers.

**Theorem.** Let x,z be two strictly increasing finite integer tapes of the same length L≥3 with no zero comparisons at any fold. There is a strictly increasing integer tape y of length 2L with no zero comparisons at any fold and an integer M>0 such that, simultaneously at all eligible indices and all k≥2,

    D^(2k)y[2j] = M D^k x[j],     D^(2k)y[2j+1] = D^k z[j].

On a neighborhood of the constructed point, every even-depth stencil is the literal zero-insertion dilation of its own phase's original stencil. This also proves simultaneous installation of 2^s unrelated arrays, with doubling at every lift and (possibly different) positive scales per final phase.

## Initial four rows: alternate the curvature, not the input
Write Δ=E−1 and S_i=(-1)^i. Start from u=(Mx_0,z_0,Mx_1,z_1,…) where M is larger than every entry of every z row of depth ≥2. Add S_i(A+Bi) to u_i. Its contribution to S Δ²u at i is 4(A+Bi+B). Thus choose positive B and A large enough so S Δ²y is positive and strictly increasing; Δ² here ignores a subsequent ordinary linear correction Ci, chosen to make y itself strictly increasing. Now D²y=S Δ²y, and the **third** row uses ordinary positive differences, so

    D⁴y = |Δ²(S Δ²y)| = |(E²−1)²y|.

Both corrections vanish under (E²−1)². The fourth row is therefore the interleaving of M D²x and D²z. All signs used in the first four folds are strict.

## Later row pairs: a height-separated two-port
If a_j exceeds both neighboring b-entries, the first differences of (a_0,b_0,a_1,b_1,…) are (a_0−b_0,a_1−b_0,a_1−b_1,…). Taking a second difference cancels the common subtrahend on one phase and the common minuend on the other. Hence D² of the interleaving is the interleaving of Da and Db. By construction the scaled x row has all entries at least M, always bigger than every z entry at depth ≥2. This gives the equality inductively and all intermediate comparisons are strict. It holds also for the last pair: the penultimate row has two different entries. For local stencil equality, once signs are fixed both steps are operator identities on the perturbed y itself, and each phase projects to the same underlying strict comparison chamber at original depth 2 and above. At depth two the original first sign is prescribed by increasing input; thus D²x locally is the signed step-1 second difference, matching the stride-2 identity above. Iterate the entire construction to superpose any dyadic number of arrays: bit reversal or placement merely names the final residue classes.

The magnitude separation is a constructive hypothesis, not a claim about actual prime gaps. This theorem is finite; a sequence of finite lifts need not have a common first gap, and no implication at the prime-2 wall is asserted.

## Exact replay
Deterministic integer replay below checks every row and every strict comparison. 596 strict input pairs, 303,142 output cells.

```js
const abs=x=>x<0n?-x:x;
const diff=a=>a.slice(1).map((x,i)=>x-a[i]);
const D=a=>diff(a).map(abs);
const rows=a=>{const r=[a];while(a.length>1)r.push(a=D(a));return r};
const min=a=>a.reduce((x,y)=>x<y?x:y);
const max=a=>a.reduce((x,y)=>x>y?x:y);
function lift(x,z){
  const X=rows(x),Z=rows(z);
  const M=1n+max(Z.slice(2).flat());
  let y=x.flatMap((v,i)=>[M*v,z[i]]);
  const b=diff(diff(y)).map((v,i)=>i%2?-v:v);
  const B=1n+max(diff(b).map(abs)),A=1n+max(b.map(abs));
  y=y.map((v,i)=>v+(i%2?-1n:1n)*(A+B*BigInt(i)));
  const C=1n+max(diff(y).map(abs));
  y=y.map((v,i)=>v+C*BigInt(i));
  return {y,M,X,Z};
}
let seed=97331;
const random=()=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0);
const tape=n=>{let x=0n;return Array.from({length:n},()=>x+=1n+BigInt(random()%1000003))};
let cases=0, cells=0;
for(let n=3;n<=40;n++)for(let trial=0;trial<16;trial++){
  const x=tape(n),z=tape(n);
  if([...rows(x).flat().slice(n),...rows(z).flat().slice(n)].includes(0n))continue;
  const {y,M,X,Z}=lift(x,z),Y=rows(y);
  if(min(diff(y))<=0n||Y.slice(1).flat().includes(0n))throw Error("strictness");
  for(let k=2;k<n;k++){
    const target=X[k].flatMap((v,i)=>[M*v,Z[k][i]]);
    for(let i=0;i<target.length;i++){if(Y[2*k][i]!==target[i])throw Error("incorrect row");cells++}
  }
  cases++;
}
console.log({cases,cells});
```
