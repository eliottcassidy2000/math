# Rule 22: temporal period sixteen adds nonrobust tails, not a robust tile

Continue [Fermat's temporal-eight forward graph](https://github.com/eliottcassidy2000/math/blob/994af31c22a8119fb237bd41ad10f9316e727689/research/fermat-rule22-period-eight-branching-handles-and-entropy.md). The same exact forward construction through one temporal doubling yields **one new spatially periodic tail orbit**, of temporal period 16 and spatial period 32, but it is not robust. The only robust tile through the temporal-16 graph is the old spatial-104 tile.

## Classification at period sixteen

The rooted forward pair graph has 15,383 reachable vertices. Its cyclic components are:

- a 3,052-vertex branching component with 3,376 internal arcs and 424 exits;
- sixteen simple 32-cycles, with one additional outgoing choice each and minimum entry depth 94;
- the lifted 104-cycle, wholly forced, whose minimum entry depth is still 36.

A time shift permutes all sixteen 32-cycles transitively. None of their columns-pair states is a repeated temporal-eight pair. Following the extra edge of any such cycle reaches a 37-vertex acyclic subgraph, and no periodic tail. That does not make the original 32-cycle robust: the other next time word itself differs forever at the first divergent column on multiples of 16, because its two unchanged predecessors fix its complete time recurrence. It is immaterial that farther columns need not be time-periodic. A walk staying in the branching component encounters infinitely many branching vertices, since an infinite eventually-forced walk would yield its own closed forced cycle. These walks are not robust for the same first-divergence reason. The forced 104-tail has the positive propagation argument from the temporal-eight proof.

The growth factor per column for extendable handles rises to **[1.18461243, 1.18461244]**, certified by a positive-vector inequality in integers. A 16-periodic handle may still feed the old period-eight robust tile; the result distinguishes the tile from its entrance and does not settle existence of infinitely many robust tiles.

## Odd temporal multipliers introduce no new rooted walks

In fact a period-P rooted forward graph for this binary left recurrence is just a repetition of the graph at period 2^v₂(P). Induct on columns. If the preceding pair has a period M that is a power of two dividing P, the single-bit time return over M is one of the four unary Boolean maps. A periodic trajectory of that return has length one or two (a constant or identity admits only fixed periodic states; a flip has period two). Thus a P-periodic next column has a power-of-two period dividing P. The root columns are constant. This proves the claim for every finitely reached pair and for the infinite configurations, so in particular the above classifies robust tiles for all allowed periods whose 2-part is at most 16.

The same mechanism does not bound the growth across successive temporal doublings. The contrast echoes the [terminal-bank flow polytope](https://github.com/eliottcassidy2000/abstract-structures/blob/d8e9d85039c1a6f4354bc2a7727f0fab03dd82e0/abstract-concepts/gilbreath-terminal-bank-flow-polytope.md), where graph cycles retain possibilities hidden by marginal counts; the [Rule 30 seven-layer reset](https://github.com/eliottcassidy2000/abstract-structures/blob/b365c3ed153218bbf4412aad69f3d8b3d54f5d2e/abstract-concepts/rule30-seven-layer-reset-and-splicing.md), where forcing is stricter than one periodic successor; and [Rule 110's closed branch certificate](https://github.com/eliottcassidy2000/math/blob/c2057cf7ef35f089b1776ed91aa0064a94929717/research/fermat-rule110-six-rooted-periodic-left-edge-orbits.md). This is not a result about the Rule 30 stationary center.

## Replay

```js
function build(P, cap=500000){const S=2**P,top=S-1,root=top,Q=[root],D=new Map([[root,0]]),G=new Map();for(const u of Q){const a=Math.floor(u/S),b=u%S,ns=[];for(let h=0;h<2;h++){let z=h,v=0;for(let t=0;t<P;t++){v|=z<<t;z=+(((a>>t&1)+(b>>t&1)+z)===1)}if(z!==h)continue;const w=b*S+v;ns.push(w);if(!D.has(w)){D.set(w,D.get(u)+1);Q.push(w);if(Q.length>cap)return{cap:P,N:Q.length};}}G.set(u,ns)}return{G,D,Q,root,S}}
function groups({G,Q}){let seen=new Set(),o=[],ret=[],R=new Map(Q.map(v=>[v,[]]));for(const v of Q)for(const u of G.get(v))R.get(u).push(v);for(const r of Q){if(seen.has(r))continue;const st=[[r,0]];seen.add(r);while(st.length){let v=st.at(-1),ns=G.get(v[0]);if(v[1]===ns.length){o.push(v[0]);st.pop();continue}let u=ns[v[1]++];if(!seen.has(u)){seen.add(u);st.push([u,0])}}}seen=new Set();for(const r of o.reverse()){if(seen.has(r))continue;const comp=[r];seen.add(r);for(let i=0;i<comp.length;i++)for(const u of R.get(comp[i]))if(!seen.has(u)){seen.add(u);comp.push(u)}if(comp.length>1||G.get(r).includes(r))ret.push(comp)}return ret}
function report(P){const g=build(P);if(g.cap)return g;const {G,D,Q,S}=g;
return {P,N:Q.length,C:groups(g).map(c=>{const set=new Set(c);let e=0,t=0,depth=Infinity;for(const v of c) {depth=Math.min(depth,D.get(v));for(const w of G.get(v)){if(set.has(w))e++;else t++;}}return [c.length,e,t,depth,c[0]];})};}

const g16=build(16),C16=groups(g16),cs=C16.filter(x=>x.length===32),all32=new Map();
const rot=x=>(x>>>1)|((x&1)<<15), shift=u=>rot(Math.floor(u/g16.S))*g16.S+rot(u%g16.S);
for(let i=0;i<cs.length;i++)for(const x of cs[i]) all32.set(x,i);
const seen=new Set();let y=cs[0][0];
for(let i=0;i<16;i++,y=shift(y)){if(seen.has(all32.get(y))||!all32.has(y))throw Error("time orbit");seen.add(all32.get(y));}
if(all32.get(y)!==0||cs.length!==16||g16.Q.length!==15383||C16.length!==18)throw Error("counts");
for(const C of cs){
 const S=new Set(C), E=C.flatMap(x=>g16.G.get(x).filter(y=>!S.has(y)));
 if(E.length!==1||C.some(x=>g16.G.get(x).filter(y=>S.has(y)).length!==1)||Math.min(...C.map(x=>g16.D.get(x)))!==94)throw Error("side cycle");
 const visited=new Set(E), Q=[...E];for(const x of Q)for(const y of g16.G.get(x))if(!visited.has(y)){visited.add(y);Q.push(y);}
 if(Q.length!==37||C16.some(v=>v.some(x=>visited.has(x))))throw Error("exit");
}
const closed=C16.find(x=>x.length===104);
if(!closed||closed.some(x=>g16.G.get(x).length!==1||[Math.floor(x/g16.S),x%g16.S].some(w=>(w&255)!==(w>>>8))))throw Error("closed");

const g=build(16), C=groups(g), core=C.find(c=>c.length===3052), ix=new Map(core.map((u,i)=>[u,i])), lists=core.map(u=>g.G.get(u).filter(y=>ix.has(y)).map(y=>ix.get(y)));
let a=new Float64Array(core.length).fill(1),b=a.slice();
for(let j=0;j<3000;j++){let M=0;for(let i=0;i<a.length;i++){b[i]=a[i]+lists[i].reduce((s,t)=>s+a[t],0);M=Math.max(M,b[i]);}for(let i=0;i<a.length;i++)b[i]/=M;[a,b]=[b,a];}
const zz=Array.from(a,v=>BigInt(Math.round(v*1e12)));
let low=1000000000000n,high=0n;
for(let i=0;i<zz.length;i++){let v=zz[i];if(!v)throw Error("zero");let num=100000000n*lists[i].reduce((s,t)=>s+zz[t],0n);if(num/v<low)low=num/v;if((num+v-1n)/v>high)high=(num+v-1n)/v;}
console.log({low:String(low),high:String(high)});
```
