# Every odd four-tick Rule 30 wire board needs a winding square at minimum genus

December 11, 2026. This independently closes and cross-checks the parity question in [Shannon's all-width transfer](https://github.com/eliottcassidy2000/math/blob/0df9cb34e23cdb397e574f95946e06b07b699578/05-knowledge/results/shannon_rule30_four_tick_winding_transfer_criterion_20261211.md), extending the [individual width-seven and width-nine exclusions](https://github.com/eliottcassidy2000/math/blob/acd934ddda907ee7513d6a393b36774240501cf7/05-knowledge/results/euclid_rule30_four_tick_odd_width_seven_nine_deck_gap_20261211.md).

**Theorem (finite-state exact).** For every odd spatial width w≥5, the direct Rule 30 w×4 graph has no minimum-genus orientable rotation with all face squares closing in the infinite lattice. Equivalently, every minimum-genus rotation winds around time on at least two square faces. At even widths the checkerboard provides such a no-winding rotation. In any index-D translation cover of an odd w×4 base, with r the order of the time wrap in the deck group, the exact minimum among deck-invariant rotations is

    1 + wD + D − D/r.

In particular at **every odd w≥5**, the half-period symmetry on w×8 costs exactly one extra handle: unrestricted genus 1+2w, shift-invariant genus 2+2w. This is the direct wire graph, not the Rule 30 dynamics or a physical tournament.

Shannon's [concurrent independent implementation](https://github.com/eliottcassidy2000/math/commit/d8a26a872e95c85a86edea73f4fc0c71a88ca3e8) agrees on the exact graph and its parity.

## Complete parity census

The oriented contractible square dictionary has 40 span-one and eight span-two faces. Enumerating compatible anchor letters gives 23,435, with 81 distinct older span-two projections. The sparse frontier graph has **528 nonisolated states and 1,056 directed edges**, hence 375 strongly connected components (including singleton acyclic components). Exactly 23 components contain cycles:

| Vertices per component | Internal edges | Number of components | Period |
|---:|---:|---:|---:|
| 2 | 2 | 20 | 2 |
| 6 | 8 | 2 | 2 |
| 124 | 336 | 1 | 2 |

Every internal edge joins opposite breadth-first distance parities. Therefore an odd closed walk is impossible. The checkerboard shows there are even closed walks; no width-by-width cutoff is involved.

## Why the enumeration is complete

Generate every oriented four-step word that returns in the lattice with four distinct vertices, identify cyclic roots via its dart set after anchoring the least x at zero, and use all time placements mod four. A letter is a subset of these faces with no repeated outgoing dart and no forced proper rotation subcycle at any vertex. These immediate conditions are necessary; the DFS enumerates all subsets satisfying them. Because each incoming dart is the reversal of an outgoing dart, the distinctness check also gives distinct successor inputs. Distinct outgoing darts give distinct successor outputs.

In a compressed state (A₂,B), only column two of the older letter's span-two subbank can enter the next column; the other contribution is column one of B. If these dart masks overlap they cannot be completed. Otherwise index the new letters C by their **column-zero dart mask**, which must be the exact complement. For each candidate test that the merged successors at all four times are six-cycles. Then, and only then, insert the edge (A₂,B)→(B₂,C). States not incident to any edge cannot belong to a cycle. A cyclic walk assembles all its neighboring letters consistently, since the older projection on each step is forced from the previous letter. Each dart is used exactly once when its column is completed. Conversely, an all-contractible quadrangulation yields this walk by reading the unique left anchor of each face. The small SCC graph is exhaustive, not a sample of realizable boards.

For the genus consequence, girth four makes the base minimum 1+w; [Hardy's one-column seam](https://github.com/eliottcassidy2000/math/blob/d1872fb4d8f6e747120b0e04d4c9edbfbbd3f170/05-knowledge/results/hardy_rule30_four_tick_winding_and_twelve_tick_patch_barrier_20261211.md) attains it with exactly two oppositely winding faces. A square cannot wind spatially for w≥5. Time-winding squares therefore have voltages ±(0,4), and the oriented sum of all face voltages is zero (each edge is counted both ways). The obstruction just proved forces at least two. A base face of deck order j lifts to D/j faces, so at least 2(D−D/r) faces are lost compared with D copies; Hardy's pair attains equality. A base rotation above minimum already costs at least D more handles upstairs and cannot beat the formula. The unrestricted w×8 genus is known from [Littlewood's contractible patch](https://github.com/eliottcassidy2000/math/blob/8614093717da0624889ffb3c6c011d632a710ed0/05-knowledge/results/littlewood_rule30_five_column_quadrangulation_odd_wrap_20261211.md).

## Self-contained exact replay

```js
const dictionary=(()=>{
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(v,n)=>(v%n+n)%n;
const F=[],seen=new Set();
for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let c=0;c<6;c++)for(let d=0;d<6;d++){
const s=[a,b,c,d];if(s.some((z,i)=>s[(i+1)%4]===(z+3)%6))continue;
const X=[0],Y=[0];for(const q of s){X.push(X.at(-1)+dx[q]);Y.push(Y.at(-1)+dt[q]);}
if(X[4]||Y[4]||new Set(X.slice(0,4).map((x,i)=>x+","+Y[i])).size!==4)continue;
const l=Math.min(...X);
for(let t=0;t<4;t++){
const id=(x,y,d)=>24*(x-l)+6*mod(y+t,4)+d;
const d=s.map((a,i)=>id(X[i],Y[i],a)),key=d.slice().sort((a,b)=>a-b).join();if(seen.has(key))continue;seen.add(key);
const p=s.map((a,i)=>[id(X[i+1],Y[i+1],(a+3)%6),s[(i+1)%4]]);
F.push({d,p,span:Math.max(...X)-l});
}
}
return F;
})();
const solve=(F)=>{
const C=F.slice().sort((a,b)=>b.span-a.span),U=new Uint8Array(72),S=new Int8Array(72);S.fill(-1);
const letters=[],older=new Map(),by0=new Map();
const one=0xffffff;
function rec(i,sel){
 const A=[new Int8Array(24),new Int8Array(24)], mask=[0,0];A.forEach(x=>x.fill(-1));
 const K=new Int8Array(24);K.fill(-1);let m=0,key=0;
 for(const f of sel){const z=C[f];if(z.span===2){
   key|=1<<f;
   for(const d of z.d)if(d>=48)m|=1<<(d-48);
   for(const [j,b] of z.p)if(j>=48)K[j-48]=b;
 }}
 for(let j=0;j<48;j++){if(U[j])mask[j/24|0]|=1<<(j%24);A[j/24|0][j%24]=S[j];}
 if(!older.has(key))older.set(key,{key,m,K});
 const id=letters.length;
 letters.push({key,A,mask,sel:sel.slice()});
 if(!by0.has(mask[0]))by0.set(mask[0],[]);by0.get(mask[0]).push(id);
 for(let k=i;k<C.length;k++){
  const {d,p}=C[k];if(d.some(v=>U[v]))continue;
  for(const [j,v] of p)S[j]=v;
  let ok=true;
  for(const [j,d] of p){let v=d,b=j-j%6,c=1;while(v!==j%6&&S[b+v]>=0&&c<=6){v=S[b+v];c++;}if(v===j%6&&c!==6){ok=false;break;}}
  if(ok){for(const j of d)U[j]=1;sel.push(k);rec(k+1,sel);sel.pop();for(const j of d)U[j]=0;}
  for(const [j] of p)S[j]=-1;
 }
}
rec(0,[]);
const ab=[...older.values()], aid=new Map(ab.map((u,i)=>[u.key,i])),L=letters.length;
const comb=(a,b,c)=>{for(let j=0;j<24;j+=6){let i=0,n=0;do{const k=j+i;i=a[k]>=0?a[k]:b[k]>=0?b[k]:c[k];n++;if(i<0||n>6)return false;}while(i!==0);if(n!==6)return false;}return true;};
const adj=new Map(),rev=new Map();let edges=0;
for(let i=0;i<ab.length;i++)for(let j=0;j<L;j++){
 const A=ab[i],B=letters[j];if(A.m&B.mask[1])continue;
 const ask=one^(A.m|B.mask[1]);const list=by0.get(ask);if(!list)continue;
 for(const k of list){const C=letters[k];
 if(!comb(A.K,B.A[1],C.A[0]))continue;
 const u=i*L+j,v=aid.get(B.key)*L+k;
 if(!adj.has(u))adj.set(u,[]);if(!rev.has(v))rev.set(v,[]);
 adj.get(u).push(v);rev.get(v).push(u);edges++;
 }}
const all=new Set([...adj.keys(),...rev.keys()]);
const visit=new Set(),sort=[];
for(const z of all)if(!visit.has(z)){
 const stk=[[z,0]];visit.add(z);
 while(stk.length){
  const A=stk.at(-1),x=A[0],adjx=adj.get(x)||[];
  if(A[1]===adjx.length){sort.push(x);stk.pop();continue;}
  const y=adjx[A[1]++];if(!visit.has(y)){visit.add(y);stk.push([y,0]);}
 }
}
const assigned=new Map(), comps=[];
for(let i=sort.length-1;i>=0;i--){
 const z=sort[i];if(assigned.has(z))continue;const comp=[],q=[z],id=comps.length;
 assigned.set(z,id);for(let j=0;j<q.length;j++){const x=q[j];comp.push(x);for(const y of rev.get(x)||[])if(!assigned.has(y)){assigned.set(y,id);q.push(y);}}
 comps.push(comp);
}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
const essential=[];
for(let id=0;id<comps.length;id++){
 const comp=comps[id],q=[comp[0]],dd=new Map([[comp[0],0]]);let g=0,e=0;
 for(let j=0;j<q.length;j++){const x=q[j];for(const y of adj.get(x)||[])if(assigned.get(y)===id){
   e++;const n=dd.get(x)+1;if(!dd.has(y)){dd.set(y,n);q.push(y);}g=gcd(g,n-dd.get(y));
 }}
 if(e)essential.push({size:comp.length,e,g});
}
return {letters:L,projections:ab.length,edges,states:all.size,comps:comps.length,essential};
};
if(dictionary.length!==48||dictionary.filter(x=>x.span===2).length!==8)throw Error("dictionary");
const r=solve(dictionary);
if(r.letters!==23435 || r.projections!==81 || r.edges!==1056 || r.states!==528 || r.comps!==375 || r.essential.length!==23 || r.essential.some(c=>c.g!==2))throw Error(JSON.stringify(r));
const sizes=r.essential.map(c=>c.size).sort((a,b)=>a-b);
if(sizes.filter(x=>x===2).length!==20 || sizes.filter(x=>x===6).length!==2 || sizes.at(-1)!==124)throw Error("components");
console.log(r);
```
