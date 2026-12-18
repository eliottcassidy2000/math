# A 28-board signed three-switch wheel modulo seven

For all nonempty signed survivor directions in F7³, a single set of **28 distinct boards** gives uniform sums. The existing [14-board exclusion](https://github.com/eliottcassidy2000/math/blob/30385c7a0f31ed85de479606ca4ab3d770ce459f/research/prouhet-blind-cyclic-signed-weight-alphabet-shape.md) and basic divisibility by 7 reduce the unrestricted optimum to **21 or 28**. There is no centrally symmetric solution of size 21, even allowing board multiplicities. The unrestricted size-21 case remains open in this note.

## Explicit construction

Include the origin and the three-element orbit of each of these nine vectors under (x,y,z)→(2y,2z,2x):
```
(0,0,2), (0,3,1), (1,2,4), (1,5,4), (1,6,3),
(2,1,5), (3,2,1), (3,5,3), (5,3,5).
```
The map has order three over F7: the permutation has order three and 2³=1 mod 7. The resulting boards are all distinct. For each of the 13 directions in {−1,0,1}³ other than zero, up to negation, the direct residue histogram is (4,4,4,4,4,4,4). This uniformity concerns unit signs, not every nonzero coefficient in F7. The construction also gives a 28-board *set*, so knowing one board does not entail a duplicate position.

## Central symmetry obstruction at 21

Translation preserves all the required uniformities. A centrally symmetric multiset can therefore be centered at 0. Its origin multiplicity is odd and at most three. Every nonzero vector has some signed direction in which its dot product vanishes: among the eight subset sums of its three coordinates, at least two coincide mod 7, giving a nonzero signed relation. Thus three origins would already fill the zero bin in every direction and preclude any further boards. The origin occurs exactly once.

The remaining ten opposite pairs must fill each direction's four absolute-value bins |residue|=0,1,2,3 with pair counts (1,3,3,3). No pair may repeat, as it would then repeat a zero in a direction. The replay starts with the 57 projective points (first nonzero coordinate normalized to one), and multiplies each by 1,2 or 3 to enumerate exactly the 171 opposite pairs. It chooses an unsatisfied bin, and branches on which available pair is first chosen for it. A saturated bin forbids all pairs hitting it, and a bin with too few candidates is immediate failure. Excluding already-tried members of the pivot bin at a node only removes duplicate branches: a solution contains some first eligible member. The exact search visits 315,584 nodes and never completes a ten-pair cover. This symmetry obstruction is not a lower bound on general 21-board samplers.

```js
const p=7,D=[],B=[];
const mod=x=>(x%7+7)%7;
for(let j=1;j<27;j++){let a=[j%3,Math.floor(j/3)%3,Math.floor(j/9)%3].map(t=>t===2?-1:t);if(a.find(Boolean)===1)D.push(a);}
for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
 const v=[a,b,c];if(v.find(Boolean)!==1)continue;
 const z=D.map(t=>mod(v.reduce((s,x,i)=>s+x*t[i],0))),mask=z.reduce((m,x,i)=>m|(!x?1<<i:0),0);
 if(!mask)throw Error("axis assumption");
 B.push({v,z:z.map(x=>x===0?0:[1,2,4].includes(x)?1:-1),mask});
}
const seeds=[[0,0,2],[0,3,1],[1,2,4],[1,5,4],[1,6,3],[2,1,5],[3,2,1],[3,5,3],[5,3,5]];
const sample=[[0,0,0],...seeds.flatMap(([x,y,z])=>[[x,y,z],[mod(2*y),mod(2*z),mod(2*x)],[mod(4*z),mod(4*x),mod(4*y)]])];
if(new Set(sample.map(x=>x.join())).size!==28)throw Error("duplicate");
for(const d of D){const n=Array(7).fill(0);for(const x of sample)n[mod(x.reduce((a,v,i)=>a+v*d[i],0))]++;if(n.some(i=>i!==4))throw Error([d,n]);}
const C=B.flatMap(b=>[1,2,3].map(t=>({v:b.v.map(x=>mod(t*x)),idx:b.v.reduce((s,x,j)=>s+x*7**j,0),a:D.map((d,j)=>{const x=mod(t*b.v.reduce((s,y,i)=>s+y*d[i],0));return 4*j+Math.min(x,7-x);})})));
const hit=Array.from({length:52},(_,i)=>C.map((b,j)=>b.a.includes(i)?j:-1).filter(j=>j>=0));
const f=Array.from({length:52},(_,i)=>i%4?3:1),dead=new Int16Array(C.length),used=[],good=[];
let nodes=0,max=0,sol=null;
function set(j,x){dead[j]+=x;}
function dfs(){
 nodes++;max=Math.max(used.length,max);
 if(used.length===10){sol=used.map(i=>C[i].v);return true;}
 let best=null, ratio=Infinity;
 for(let i=0;i<52;i++)if(f[i]){
  const row=hit[i].filter(j=>!dead[j]);
  if(row.length<f[i])return false;
  let r=row.length/f[i];
  if(r<ratio){ratio=r;best=row;}
 }
 const removed=[];
 for(const j of best){
  if(dead[j])continue;
  used.push(j);
  for(const i of C[j].a)if(!--f[i])for(const b of hit[i])set(b,1);
  if(dfs())return true;
  for(const i of C[j].a)if(f[i]++===0)for(const b of hit[i])set(b,-1);
  used.pop();set(j,1);removed.push(j);
 }
 for(const j of removed)set(j,-1);
 return false;
}
if(dfs()||nodes!==315584||max!==7)throw Error([nodes,max,sol]);
```
