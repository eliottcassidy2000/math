# All locally sharp tetrahedral packings are binary stacks

December 12, 2026. [Cauchy's halo certificate](https://github.com/eliottcassidy2000/math/commit/ce2c851d74dda5fdb8037a55211fd08c49cbdf38) gives center density \(1/30\) for cutoff-eight tetrahedral addresses. The equality regime is not lattice rigid: it has a freely chosen binary sequence of slips.

Let \(T=\{(x,y,z)\in\mathbb Z_{\ge0}^3:x+y+z\le3\}\). Centers are pairwise separated by at least four in the norm \(\|v\|=\max(\sum v_i^+,\sum v_i^-)\). A center is *locally sharp* if the 64-site halo of the signed shadow in Cauchy's proof contains exactly ten holes. The following classifies nonempty packings in which every center is locally sharp, and hence every **periodic** density-\(1/30\) packing. It does not assert that all asymptotic density maximizers have no isolated or zero-density defects.

Up to an integral translation and permuting the four homogeneous coordinates \((x,y,z,-x-y-z)\), every locally sharp packing is
\[
 \bigcup_{j\in\mathbb Z}
   \{(x,y,z):y-z=5j,\quad x-2z\equiv s_j\pmod6\},
 \qquad s_{j+1}-s_j\in\{2,5\}\pmod6 .
\]
Every choice of the bi-infinite binary increment sequence works. In particular, alternating increments give a periodic nonlattice optimum, and an aperiodic increment sequence gives transverse aperiodicity. Constant increments yield the lattice special cases.

## Finite certificate: the charts and their overlaps

Make the following finite data from Cauchy's shadow \(S\) and halo \(H\): \(U=\{0\}\cup\{p-s:p\in H,s\in S,\|p-s\|\ge4\}\), with 163 sites. For a center at zero, its equality chart is the exact subset of occupied sites in \(U\), since every nonzero candidate covers at least one halo site. Enumerate halo cover/hole decisions at hole budget ten rather than nine. The complete search uses **41,663 calls** and gives **24 distinct charts**; each lists 14 neighbors. For any of the six unordered pairs of homogeneous coordinates, take their difference as a prospective layer normal. In coordinates making that normal \(h=y-z\), the four charts are exactly the restrictions to \(U\) of the displayed stack in layers \(-5,0,5\): the two increments on either side can be chosen independently. There is no site in \(U\) at any farther nonzero multiple of five.

For two listed centers separated by \(v\), their charts must agree on \(U\cap(v+U)\), on both occupied and unoccupied sites. Comparing all possibilities gives **528 compatible marked overlaps**; every one preserves the layer normal up to sign. The attached certificate regenerates the charts, identifies their normal classes by their restrictions (rather than by enumeration order), and checks every overlap. It also verifies that the center layer includes the vectors \(\pm(2,1,1)\) and \(\pm(-2,2,2)\) in each canonical chart.

## From overlap consistency to the global stack

Start from one center and use its normal. Every chart neighbor has the same normal, by the overlap check. The two indicated in-plane vectors generate exactly the lattice \(h=0,\ x-2z\equiv0\bmod6\); they generate index six within \(h=0\) by expressing that plane in \((x,z)\) coordinates. Thus repeated required neighbors force the full layer coset. Any of that layer's known neighbors at height \(5\) forces the full next coset by the same argument, and similarly downwards. The chart at any chosen center imposes the permitted step \(2\) or \(5\). Induction produces the displayed union as a subpacking.

The union is saturated, so no further centers can be present. Indeed reduce each candidate site to its height class \(0\le h<5\) within a layer gap, and its residue \(x-2z\bmod6\) relative to the lower layer. The replay checks all 60 cases (five heights, six residues, two upper shifts): some site in a neighboring selected layer is within norm three. Hence no additional candidate can coexist.

Conversely, the in-plane lattice has minimum norm at least four, and neither allowed adjacent-layer residue contains a vector of norm at most three at height five. Layers that are at least two apart have \(|h|\ge10\), so their separation is automatic from \(|h|\le2\|v\|\). This proves the packing condition. All actual chart neighbors then lie within layers \(-5,0,5\), giving one of the accepted local charts. Each stack has center density \(1/30\): for each fixed \(z\), one in five \(y\) coordinates is on a layer, and for each such pair one in six \(x\) coordinates is selected. The boundary error is uniform over the increment sequence. A periodic packing with that density makes Cauchy's halo double count an equality in its period, so every center must have ten holes in its halo. If the stack were a single lattice coset, translating by any step between adjacent layers would preserve the stack and force a constant increment. Conversely a constant increment is a congruence lattice.

This is a discrete translation-packing classification, not a statement about continuously translated tetrahedra (for that distinct problem see [Zong's local bound](https://www.sciencedirect.com/science/article/pii/S0001870814001492)).

## Standalone certificate

```js


const Z=[0,0,0],add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),key=x=>x.join();
const norm=a=>Math.max(a.reduce((z,x)=>z+Math.max(x,0),0),a.reduce((z,x)=>z+Math.max(-x,0),0));
const raw=(m,fn)=>{const a=[];for(let x=-m;x<=m;x++)for(let y=-m;y<=m;y++)for(let z=-m;z<=m;z++)if(fn([x,y,z]))a.push([x,y,z]);return a;};
const S=raw(2,a=>a.reduce((z,x)=>z+Math.max(x,0),0)<=2&&a.reduce((z,x)=>z+Math.max(-x,0),0)<=1), K=new Set(S.map(key)), bit=i=>1n<<BigInt(i);
function search(P,budget){
 const world=P.filter(a=>!K.has(key(a))), idx=new Map(),cand=[],mask=[],cover=[];
 world.forEach((p,i)=>{let b=0n;
  for(const s of S){const c=sub(p,s),h=key(c);if(norm(c)<=3)continue;
   if(!idx.has(h)){idx.set(h,cand.length);cand.push(c);cover.push(0n);}
   const j=idx.get(h);b|=bit(j);cover[j]|=bit(i);
  }mask.push(b);
 });
 const conflict=cand.map((a,i)=>cand.reduce((z,b,j)=>norm(sub(a,b))<=3?z|bit(j):z,0n));
 const lookup=new Map(cand.map((_,i)=>[bit(i),i])); const All=(1n<<BigInt(cand.length))-1n;
 let nodes=0,dead=0;const solutions=[];const chosen=[],holes=[];
 function rec(todo,avail,left){
  nodes++;
  if(!todo){solutions.push({centers:chosen.map(i=>cand[i]),holes:holes.map(i=>world[i])});return false;}
  let best=0n,min=1000,jj=-1;
  for(let i=0;i<world.length;i++)if(todo&bit(i)){
   const b=avail&mask[i];if(!b&&!left){dead++;return false;}
   let n=0;for(let x=b;x&&n<min;x&=x-1n)n++;
   if(n<min){min=n;best=b;jj=i;if(n===0)break;}
  }
  for(let q=best;q;q&=q-1n){const j=lookup.get(q&-q);chosen.push(j);const ans=rec(todo&~cover[j],avail&~conflict[j],left);chosen.pop();if(ans!==false)return ans;}
  if(left){holes.push(jj);const ans=rec(todo&~bit(jj),avail&~mask[jj],left-1);holes.pop();if(ans!==false)return ans;}
  return false;
 }
 const v=rec((1n<<BigInt(world.length))-1n,All,budget);
 return {n:world.length,c:cand.length,nodes,dead,solutions};
}

const E=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]];
const P=raw(3,a=>E.some(e=>norm(sub(a,e))<=2)), H=P.filter(a=>!K.has(key(a)));


const R=search(P,10);
const U=new Map([[key(Z),Z]]);
for(const p of H)for(const s of S){const v=sub(p,s);if(norm(v)>=4)U.set(key(v),v);}
const B=R.solutions.map(o=>new Set([key(Z),...o.centers.map(key)]));
const qualifies=(j,v,i)=>{
 for(const h of U.values()){
   const w=add(v,h); if(U.has(key(w))&&B[i].has(key(w))!==B[j].has(key(h)))return false;
 }return true;
};

const mod=(x,m)=>(x%m+m)%m;
const ht=([x,y,z])=>y-z, f=([x,y,z])=>mod(x-2*z,6);
const perm=(a,b=[])=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i),[...b,x])):[b];
const quart=a=>[...a,-a.reduce((x,y)=>x+y,0)];
const P4=perm([0,1,2,3]);
const labels=Array(B.length).fill(null);
function marker(p,lo,hi){
 const set=new Set();
 for(const a of U.values()){
  const v=quart(a),A=p.slice(0,3).map(i=>v[i]), t=ht(A), s=f(A);
  if(t===0&&s===0||t===5&&s===hi||t===-5&&s===mod(-lo,6))set.add(key(a));
 }
 return set;
}
for(const p of P4)for(const lo of [2,5])for(const hi of [2,5]){
 const label=[p[1],p[2]].sort().join(), S=marker(p,lo,hi);
 const i=B.findIndex(y=>y.size===S.size&&[...y].every(x=>S.has(x)));
 if(i<0||(labels[i]!==null&&labels[i]!==label))throw Error('bad chart label');
 labels[i]=label;
}
if(labels.includes(null)||new Set(labels).size!==6)throw Error('orientation census');
let overlaps=0;
for(const [i,b] of B.entries())for(const p of b){
 const v=U.get(p);if(!norm(v))continue;
 for(let j=0;j<B.length;j++)if(qualifies(j,v,i)){overlaps++;if(labels[i]!==labels[j])throw Error('orientation slip');}
}
const near=raw(3,a=>norm(a)<=3), close=raw(4,a=>norm(a)<=3);
for(const shift of [2,5]){
 if(near.some(v=>ht(v)===5&&f(v)===shift))throw Error('adjacent layer clash');
 for(let h=0;h<5;h++)for(let r=0;r<6;r++){
  const q=[r,h,0];
  if(!near.some(v=>{const p=sub(q,v), t=ht(p),s=f(p);return t===0&&s===0||t===5&&s===shift;}))throw Error('not saturated '+[shift,h,r]);
 }
}
const central=[...U.values()].filter(a=>ht(a)===0&&f(a)===0);
if(central.length!==7||!central.some(a=>key(a)===key([2,1,1]))||!central.some(a=>key(a)===key([-2,2,2])))throw Error('missing in-layer basis');
if([...U.values()].some(v=>norm(v)&&ht(v)===0&&f(v)===0&&norm(v)<4))throw Error('in-plane clash');
for(let x=-3;x<=3;x++)for(let z=-3;z<=3;z++)if((x||z)&&norm([x,z,z])<=3&&f([x,z,z])===0)throw Error('in-plane clash');
if([...U.values()].some(v=>Math.abs(ht(v))>5&&ht(v)%5===0))throw Error('remote layers in halo');
if(R.nodes!==41663||B.length!==24||overlaps!==528)throw Error('census '+[R.nodes,B.length,overlaps]);
console.log({nodes:R.nodes,patterns:B.length,layerAxes:new Set(labels).size,overlaps,saturatedClasses:60});

```
