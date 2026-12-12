# The unrestricted cutoff-eight tetrahedral slope is exactly 30

For three short marks of cutoff eight, the unrestricted asymptotic monomial cost is **30 long-cutoff units per square-zero mark**. In the integer formulation, the maximum center density for a translate packing of
```
A3 = { (x,y,z) in Z³ : x,y,z ≥ 0, x+y+z ≤ 3 }
```
is exactly **1/30**, even allowing nonlattice centers. This closes the gap in [the lattice and signed-shadow calculation](https://github.com/eliottcassidy2000/math/commit/4ff17c77e972b2c034e66998193f0266dd842edb) and [the unrestricted discrete-to-continuous bound](https://github.com/eliottcassidy2000/math/commit/31d62c851d783e1dea97803c72a8348a4095c4ca). It does not settle other cutoffs or the continuous tetrahedron packing density.

## A shadow with a 64-site halo

Let ||v|| be the maximum of the positive-coordinate sum and negative-coordinate magnitude sum. The possible differences of A3 are exactly the integer vectors with ||v||≤3, so allowed centers are separated by at least 4. Around each center put the signed 28-site shadow
```
S = { v : sum(v+) ≤ 2, sum(v−) ≤ 1 }.
```
Its copies are disjoint: S−S lies in the same forbidden difference set. Use the four unit vertices E={0,e1,e2,e3}, and the halo
```
H = (union over e in E of {x : ||x−e||≤2}) minus S.
```
There are 64 halo sites. Two finite facts supply a sharp packing certificate:

1. **Each center sees at least ten holes in its translated H**, where a hole is a site not belonging to any shadow copy.
2. **Each hole is seen by at most five centers.**

For fact 1 fix a center at zero. For each halo point p, a center covering it must be p−s for some s in S, and must be at distance at least 4 from zero. The union of these lists consists of 162 candidates. Branch on an uncovered halo point: either choose one of its remaining centers and discard intersecting (or too close) center choices, or declare it a hole and remove all choices covering it. Fully covering all but nine halo sites is impossible: the entire recursion has **20,233 calls**. This is valid even in an infinite packing because no center outside the candidate list meets this halo.

For fact 2 fix the hole instead. The centers seeing it give pairwise distance-at-least-four points in H by taking their differences from that hole. The resulting 64-vertex compatibility graph has largest clique **five**, checked in **9,002 calls** below. Both bounds are attained locally in the index-30 lattice.

## Double count to reach the lattice bound

For each center in a large lattice box the shadow uses 28 distinct sites and its halo contains at least ten unoccupied sites. Each unoccupied site contributes to at most five such halos. Thus the number of occupied-plus-unoccupied sites in the box enlarged by a bounded margin is at least (28+10/5) times the number of original centers. Letting the box grow gives the density upper bound 1/30. This argument does not assume periodicity or a lattice optimum.

The subgroup x+5y+19z=0 modulo 30 attains the bound: the 20 points of A3 have distinct residues. Its shadow misses exactly the residue classes 22 and 28, and around each center its halo contains five sites of each of those classes. By [the physical-tail pullback](https://github.com/eliottcassidy2000/math/commit/cc2a741b7e14507a9c46ac57073bcbaa3937e8a3) this proves B/D≥30r in the variable-tag model as well. The earlier explicit tags from the lattice construction give B/D≤30r+622, so the asymptotic coefficient is exact with a bounded upper remainder.

## Finite certificate (Node.js)

No optimizer, initial packing, sliding-window hypothesis, or external data is needed.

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
 let nodes=0,dead=0;const chosen=[],holes=[];
 function rec(todo,avail,left){
  nodes++;
  if(!todo)return {chosen:chosen.slice(),holes:holes.slice()};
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
 return {n:world.length,c:cand.length,nodes,dead,answer:v&&{centers:v.chosen.map(i=>cand[i]),holes:v.holes.map(i=>world[i])}};
}

const E=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]];
const P=raw(3,a=>E.some(e=>norm(sub(a,e))<=2)), H=P.filter(a=>!K.has(key(a)));
const R=search(P,9);
if(S.length!==28||H.length!==64||R.n!==64||R.c!==162||R.answer!==false||R.nodes!==20233)throw Error(JSON.stringify(R));
let best=0,calls=0;
function clique(T,k){
 calls++;best=Math.max(k,best);
 for(let i=0;i<T.length;i++){
  if(k+T.length-i<=best)break;
  clique(T.slice(i+1).filter(v=>norm(sub(T[i],v))>=4),k+1);
 }
}
clique(H,0);
if(best!==5||calls!==9002)throw Error('multiplicity');
const mod=a=>((a[0]+5*a[1]+19*a[2])%30+30)%30;
const A=raw(3,a=>a.every(x=>x>=0)&&a.reduce((z,x)=>z+x,0)<=3),smod=new Set(S.map(mod));
if(A.length!==20||new Set(A.map(mod)).size!==20||smod.size!==28||
   H.filter(a=>!smod.has(mod(a))).length!==10)throw Error('equality lattice');
console.log({shadow:S.length,halo:H.length,candidates:R.c,nodes:R.nodes,cliqueCalls:calls,maxMultiplicity:best});
```
