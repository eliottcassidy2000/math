# Phase freedoms and the cut criterion for optimum order-87 banks

The [odd](https://github.com/eliottcassidy2000/math/commit/111e6083a35aacdceb9bb50f62b6b0980e85ad8) and [even](https://github.com/eliottcassidy2000/math/commit/fbeffef9296badbf011964871eebcf7ffae0d933) literal counts are known. Here is a structural description of the banks themselves. Conditional on the marked positions, the phase choices split into **one connected set of forced relative phases and isolated free choices**. At odd width there are 0, 1, 2, or 3 isolated residues per block. At even width, the missing mark must be at a residue that cuts the connected set; the remaining isolated residues give either 0 or 3 independent choices per block. This gives a direct sampler and all two-site phase correlations without a transfer in the width.

## Phase graph

Use the physical encoding in the linked papers: 16 residues in each of m blocks, a swap of the two phases at the seam, and nine partial residues in every optimum. At odd width every partial column is marked. At even width all but one are marked. The [pair-conflict criterion](https://github.com/eliottcassidy2000/math/commit/ae78f48a6c40f95ca1cecb02112cd7eac0317997) says that at specified pairs of marked columns their phases must be opposite in the infinite lifted word. Draw one edge for each such pair. This is an XOR system: a wrap across the seam reverses the parity rule when expressed within the finite word. Each consistent connected component contributes one freely chosen sign; for two marked columns in one component the relative sign is forced, and for columns in distinct components their phases are independent under the uniform conditional law.

On projecting the infinite phase graph to 16 residues, keep the shift in block index along each edge (0 or 1 in its forward direction). A residue walk with net shift 1 connects a vertex to its translate in the lifted graph. The replay below finds such walks by assigning block offsets along a spanning forest and checking the non-tree edges.

## Odd width: one spanning component and isolated residues

For odd m, put y(r,k)=x(r,k) XOR (k mod 2) on the lifted signs. Then y has period m and an edge of shift d forces relative parity 1 XOR d. The single-period system is sufficient: repeat its solution for y. It is necessary as well: an inconsistent cycle of the residue system can be repeated m times, returning to its starting vertex in the m-block quotient with odd parity. The 12 legal canonical masks can thus be found by solving ordinary signed systems on just nine vertices, not by a walk transfer.

For each of the 12 masks, the residue graph has one nontrivial component with a unit-shift closed walk; all other residues are isolated. This component lifts to one connected component at every width. If a residues are isolated, its phase assignment has 2^(am+1) choices. The phase on its connected part is determined by a one-period coloring with alternating sign across blocks. The remaining am marks may be independently assigned either phase.

## Even width: a missing mark is a cut, not a source of new phase freedoms

Use the seven admissible dihedral mask types from the even literal theorem; in the list below these are exactly the types with a=0 or a=3. Rotate the missing partial column to 0. There are 81 candidates for the resulting partial residue mask. For 64 of them, even after removing *all* copies of residue zero, a unit-shift closed residue walk survives. Because the same mask admits an odd-width one-block assignment, every such walk flips the sign in the infinite lift. Iterating it for an even width gives no flip, incompatible with the required seam swap. Thus these masks cannot be repaired by removing only one column.

For each of the other 17 masks, every edge crossing a boundary between two 16-slot blocks meets the boundary column itself. On [0,16] the two boundary columns lie in a single connected component, with opposite phases. The component stays connected after deleting either endpoint, and the other vertices are isolated. Hence removing the one missing column opens the circle into a chain of these components meeting at the other boundary columns. The chain carries a single choice of starting phase, and all other choices occur at the isolated marks. There are three isolated residues per block in sixteen masks and none in the exceptional mask 43691. In particular the defect does not create a second independent global phase.

This gives all banks with the hole normalized: 16 families of 2^(3m+1) assignments and one family of 2 assignments. The hole can occupy any of 16m column positions, recovering the known labeled count. A uniform sampler chooses the family with weight equal to its number of assignments, then chooses independent fair bits for its phase components (and chooses the physical hole location uniformly in the even case).

## Finite residue checks

Masks below encode partial residues as one bits. `spec` is the pair criterion from the linked even-width construction; the new checks use only 16 or 17 positions, with no width parameter.

```js

const S=6561, shift=Array(S), A=Array(S), B=Array(S);
for(let h=0;h<S;h++){shift[h]=(h%2187)*3;let x=h,a=0,b=0;for(let t=0;t<8;t++){if(x%3===1)a|=1<<t;if(x%3===2)b|=1<<t;x=x/3|0;}A[h]=a;B[h]=b;}
const P=(c,i)=>(c>>((i+16)%16))&1, pc=c=>c?1+pc(c&(c-1)):0;
function canonical(c){
 for(const s of [-1,1])for(let z=0;z<16;z++){let x=0;for(let j=0;j<16;j++)x|=P(c,s*j+z)<<j;if(x<c)return false;}
 return true;
}
function spec(c){
 const f=Array.from({length:8},(_,r)=>2-P(c,r)-P(c,r+8));
 return Array.from({length:16},(_,b)=>{
  let mask=0;if(!P(c,b))return -1;
  for(let d=1;d<=8;d++){
   const a=(b+16-d)%16,r=a%8,s=b%8;if(!P(c,a))continue;
   if((r-s)%2){if(!f[r]||!f[s])mask|=1<<(d-1);}
   else if(d===8 && !f[r])
    for(let j=1-r%2;j<8;j+=2)if(f[j]===0||(f[j]===1&&[j,j+8].some(t=>!P(c,t)&&(t-a+16)%16<=8))){mask|=1<<(d-1);break;}
  }
  return mask;
 });
}
function edges(c,drop=false){
 const X=spec(c),E=[];
 for(let j=0;j<16;j++)if(P(c,j)&&!(drop&&!j))
  for(let d=1;d<=8;d++)if(X[j]>>(d-1)&1){
   const i=(j-d+16)%16;if(!drop||i)E.push([i,j,+(j<d)]);
  }
 return E;
}
function walk(V,E){
 const seen=new Set(), comps=[];let ok=true;
 for(const root of V)if(!seen.has(root)){
  const Q=[root],where=new Map([[root,0]]),p=new Map([[root,0]]),volts=new Set();
  seen.add(root);
  for(let k=0;k<Q.length;k++)for(const [a,b,d,s] of E){
   let t,h;if(a===Q[k]){t=b;h=d;}else if(b===Q[k]){t=a;h=-d;}else continue;
   if(!where.has(t)){where.set(t,where.get(Q[k])+h);p.set(t,p.get(Q[k])^s);seen.add(t);Q.push(t);}
   else{
    volts.add(where.get(Q[k])+h-where.get(t));
    if((p.get(Q[k])^s)!==p.get(t))ok=false;
   }
  }
  comps.push({Q,volts:[...volts],p});
 }
 return {comps,ok};
}
const residues=(c,L)=>Array.from({length:L},(_,i)=>i).filter(i=>P(c,i));
const odd=[];
for(let c=0;c<65536;c++)if(pc(c)===9&&canonical(c)){
 const V=residues(c,16),E=edges(c);
 if(!walk(V,E.map(([a,b,d])=>[a,b,0,1^d])).ok)continue;
 const cs=walk(V,E.map(([a,b,d])=>[a,b,d,0])).comps, U=cs.filter(z=>z.Q.length!==1);
 if(U.length!==1||!U[0].volts.includes(1))throw Error("odd connectivity");
 odd.push([c,cs.length-1]);
}
const expect=[[511,3],[1531,3],[1533,2],[4591,3],[5611,3],[5613,2],[5621,1],[5869,3],[21847,0],[21851,1],[21867,2],[21931,3]];
if(JSON.stringify(odd)!==JSON.stringify(expect))throw Error(JSON.stringify(odd));
const candidates=new Set();
for(const [c,a] of odd)if(a===3||a===0)for(const s of [-1,1])for(let z=0;z<16;z++){
 let e=0;for(let j=0;j<16;j++)e|=P(c,s*j+z)<<j;if(e&1)candidates.add(e);
}
const even=[];let bad=0;
for(const c of candidates){
 const X=spec(c),full=edges(c);
 if(full.some(([a,b,d])=>d&&b!==0)){
  if(!walk(residues(c,16).filter(v=>v),edges(c,true).map(([a,b,d])=>[a,b,d,0])).comps.some(g=>g.volts.includes(1)))throw Error("bypass has no unit winding");
  bad++;continue;
 }
 const V=residues(c,17), E=[];
 for(let j=1;j<=16;j++)if(P(c,j))for(let d=1;d<=8&&d<=j;d++)
  if(X[j%16]>>(d-1)&1)E.push([j-d,j,0,1]);
 for(const skip of [-1,0,16]){
  const g=walk(V.filter(x=>x!==skip),E.filter(([a,b])=>a!==skip&&b!==skip));
  const B=g.comps.filter(z=>z.Q.length>1), iso=g.comps.length-1;
  if(!g.ok||B.length!==1||iso!==(c===43691?0:3))throw Error("broken block");
  if(skip===-1&&(!B[0].Q.includes(0)||!B[0].Q.includes(16)||(B[0].p.get(0)^B[0].p.get(16))!==1))throw Error("end signs");
 }
 even.push(c);
}
even.sort((a,b)=>a-b);
if(candidates.size!==81||bad!==64||even.length!==17)throw Error("even count");
console.log({odd,even,rejected:bad});

```
