# 35 raw lanes are necessary and sufficient for 35 paid drivers

The [parallel-square observer](https://github.com/eliottcassidy2000/math/blob/c17180b939590a6d69aa62a61d8c003b2aa4407a/research/gilbreath_parallel_pascal_fibers_38_lane_read_20261214.md) gave 35 paid drivers using 38 lanes on the actual prime 84,047 prefix. Combine several types of local read instead. A 35-lane witness certifies the same 35 paid drivers, attaining the unrestricted raw-input lower bound of **560 prime-label bits**. This is about the same calibrated late parity block. The separately checked old wall, late suffix deficit and cap are unchanged.

Let b be the 512 raw lane parities and y=Zb the corresponding Pascal outputs over F₂, with Z the submask zeta matrix. It is invertible (indeed Z²=1). Each lane is a parity of 16 disjoint raw bits. If an observer knows all labels in k lanes, but not the whole of any other lane, each other lane can be set arbitrarily in a compatible completion, independently. Thus the possible y are a system My=c of k independent binary equations. Choose k linearly independent columns of M and solve using only those output coordinates. This gives a completion of weight at most k. The same argument applies after any adaptive sequence of reads: the constructed completion agrees on the entire query transcript. So no raw-input observer can certify weight ≥35 in fewer than 35·16 actual bit reads. This lower bound is for the free-input model; externally promised prime constraints or direct parity queries change the model.

## Matching mixed-fiber witness

First use the square derivative in address bits S=40. Its output z records the 128 parities of disjoint S-squares. At least wt(z) original paid cells follow. Now use the three bits T=208 (bits 4, 6 and 7), disjoint from S, to group these 128 new coordinates into sixteen eight-cell blocks. At each base u∩(S∪T)=∅, a transformed local coordinate at t⊆T is known if every lane v∪S∪t with v⊆u was selected. The known bit is the XOR of those lanes. The first derivative identity shows that this bit is precisely the XOR of z_(u∪j) over j⊆t: this is the Pascal transform *within* the local block.

For the recorded query set, enumerate the 256 local z patterns at each block and keep the smallest weight consistent with its known coordinates. There are ten blocks whose minimum is 1, two whose minimum is 2, one of minimum 3, one of minimum 4, and two of minimum 7. The total is 10+4+3+4+14=35. Each lower bound holds for every unseen-label completion. The witness was found by switching among local read modes, but verification is exhaustive and does not need the search heuristic. The information argument makes this a global lower bound and upper witness for the raw-bit observer, not only for these particular block shapes.

No universal pinning of the actual prime gap tape or all-depth height result is inferred from this single optimal certificate.

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const S=40,T=208,Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;
const subs=u=>{const a=[];for(let v=u;;v=(v-1)&u){a.push(v);if(!v)return a.sort((a,b)=>a-b);}};
const ord=subs(T),pos=new Map(ord.map((x,i)=>[x,i]));const K=ord.length;
const pc=y=>{let n=0;for(;y;y&=y-1)n++;return n;};
function certificate(Q){
 const read=new Set(Q), out=[],used=new Set();
 for(let u=0;u<L;u++)if(!(u&(S|T))){
  const known=[];
  for(const t of ord){
   const need=subs(u).map(v=>v|S|t);
   if(need.every(v=>read.has(v))){known.push([t,need.reduce((s,v)=>s^lane[v],0)]);need.forEach(x=>used.add(x));}
  }
  let min=K;
  for(let y=0;y<1<<K;y++){
   if(known.every(([t,b])=>subs(t).reduce((s,j)=>s^((y>>pos.get(j))&1),0)===b))min=Math.min(min,pc(y));
  }
  out.push(min);
 }
 return {score:out.reduce((a,b)=>a+b,0),census:Array.from({length:K+1},(_,i)=>out.filter(v=>v===i).length),used:used.size};
}
const checked=certificate(Q);
if(Q.length!==35||checked.score!==35||checked.used!==35||p[N]!==84047)throw Error("fixture");
console.log({Q,checked,prune:Q.filter(i=>certificate(Q.filter(j=>j!==i)).score>=35)});

```
