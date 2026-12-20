# Gold32 reunion at 63 does not give an optimal ladder

[Euler's three-seed frontier](https://github.com/eliottcassidy2000/math/blob/2497ea84bdbda2b32b111aa126ef0c56c56a38f6/research/euler-gold32-persistence-third-seed-reunion-63.md) has a unique 40-plane winner at 63 that retains the full budget-57 winner. It is therefore also an equality family for the two earlier seeds. Fix that common endpoint. How much must an irrevocable path to it sacrifice along the way?

| Start | Minimum total missing plane-steps | Minimum worst per-budget deficit | Orders attaining both | One optimal deficit word |
| --- | ---: | ---: | ---: | --- |
| 29-plane seed at 55 | 3 | 1 | 8 | 011100000 |
| 30-plane merger at 56 | 2 | 1 | 40 | 01100000 |
| 31-plane seed at 57 | 1 | 1 | 40 | 0010000 |

Each benchmark is the *pointwise optimum retaining that row's start*, not the unconditional frontier and not the pointwise optimum constrained to the common endpoint. In particular, even beginning at 57 and aiming at the winner that actually retains that state, no per-budget perfect path exists. The sacrifice can be concentrated at budget 59 alone. Orders count named waiver insertions, not unlabelled isomorphism classes or necessarily distinct plane counts.

Allowing **any** optimal final family does not lower those minimum total regrets. Among the 19 A-endpoints, 12 attain total regret 3, one attains 4, four attain 5, one attains 7, and one attains 9. Among the seven B-endpoints, five attain 2 and two attain 3. Thus the common endpoint is as good as the best available endpoint, but not every tied final family is equally easy to reach. In fact the unique 61 A-optimum is contained in the common 63 endpoint and in exactly two of the four A-optimal 62 masks that sit inside it. The loss on the shortest path to reunion occurs earlier, not on the last two steps.

## Why subset DP is exact

A nested chain ending at the common 63 mask never uses a name outside that mask. Its missing names relative to the starts number 8, 7, 6. For every subset S of those names, count all exterior planes whose masks are contained in the start union S, add the original 18, and subtract from the pointwise benchmark at the corresponding budget. The DP minimizes the sum of this exact deficit, taking the minimum over the last name inserted. Among sum minimizers break ties by smaller worst deficit and count orders by that pair of objectives.

Even if only the planes rather than all waivers are irrevocable, this still gives the same optimum: the intrinsic union of their required waivers is nested, and can be padded to full budget by inserting unused names from the fixed endpoint set, if necessary working backwards from the endpoint. Padding can only increase the number of readable planes. Conversely each path of waiver masks gives a nested path of closed plane families.

This uses the atlas's [A06 coherence vs. cost and C12 exact-face accounting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): a common terminal object does not certify a locally cheapest persistent comparison.

```js
const t=(()=>{
const old={"10":[{"u":"773712616787083109093869600"}],"11":[{"u":"618975129390798623729518624"}],"12":[{"u":"773717634301471158091909152"}],"13":[{"u":"604707329307578483871234"}],"14":[{"u":"604707329307578483871298"}]};
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}


const U=badset.map(x=>[Number(x&0xffffffffn),Number(x>>32n&0xffffffffn),Number(x>>64n)]);
function bc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xF0F0F0F)*0x1010101)>>>24;}
const A=U.map(u=>u[0]),B1=U.map(u=>u[1]),C=U.map(u=>u[2]);


const f=1141,Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n);
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const F=w=>R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);
function climb(a,k){
 const T=R.filter(([i,m])=>pop(m&~a)<=k-pop(a)),Q=[a],seen=new Set(Q);
 let max=0,masks=[],fam=new Set();
 for(let j=0;j<Q.length;j++){const w=Q[j],X=F(w);
 if(X.length>=max){if(X.length>max){max=X.length;masks=[];fam.clear();}masks.push(w);fam.add(X.join(","));}
 for(const [,m] of T){const u=w|m;if(pop(u)<=k&&!seen.has(u)){seen.add(u);Q.push(u);}}}
 return {max,masks,fam:fam.size};
}
let c=climb(BigInt(old[13][0].u),16),d=climb(BigInt(old[14][0].u),17);
if(c.masks.length!==1||d.masks.length!==1)throw Error("baseline");

const e=climb(d.masks[0],18);if(e.masks.length!==1)throw Error("57");

const P=[c.masks[0],d.masks[0],e.masks[0]], benchmarks=[[29,30,31,32,34,36,38,39,40],[30,31,31,33,35,37,39,40],[31,31,32,34,36,38,40]];
function pathTo(seed,u,ref){
 if((seed&~u)!==0n)return null;
 const bits=[];for(let v=u&~seed;v;v&=v-1n)bits.push(v&-v);const Q=[seed];for(let b of bits)Q.push(...Q.map(w=>w|b));
 const Cc=Q.map(w=>18+F(w).length), deficits=Cc.map((v,i)=>ref[pc(i)]-v);
 if(deficits.some(d=>d<0))throw Error('baseline');
 const D=[{sum:0,lin:0,ways:1,trail:[deficits[0]]}];
 for(let i=1;i<Q.length;i++){let best={sum:Infinity,lin:Infinity,ways:0};for(let j=i;j;j&=j-1){let k=i^(j&-j),prior=D[k],s=prior.sum+deficits[i],l=Math.max(prior.lin,deficits[i]);if(s<best.sum||s===best.sum&&l<best.lin)best={sum:s,lin:l,ways:0,trail:[...prior.trail,deficits[i]]};if(s===best.sum&&l===best.lin)best.ways+=prior.ways;}D.push(best);}
 return D.at(-1);
}
const w=climb(P[2],24).masks[0];return {w:w.toString(),ds:P.map((a,i)=>pathTo(a,w,benchmarks[i]))};
})();
if(JSON.stringify(t)!=="{\"w\":\"174841141117576422158503490\",\"ds\":[{\"sum\":3,\"lin\":1,\"ways\":8,\"trail\":[0,1,1,1,0,0,0,0,0]},{\"sum\":2,\"lin\":1,\"ways\":40,\"trail\":[0,1,1,0,0,0,0,0]},{\"sum\":1,\"lin\":1,\"ways\":40,\"trail\":[0,0,1,0,0,0,0]}]}")throw Error("reunion DP");
console.log(t);
```

The all-endpoint crossing check uses the following suffix inside the replay closure in place of its previous suffix:

```js
const M={out:[null,null,[c.masks[0],d.masks[0],e.masks[0]].map(w=>climb(w,24).masks.map(String))]};
const P=[c.masks[0],d.masks[0],e.masks[0]], benchmarks=[[29,30,31,32,34,36,38,39,40],[30,31,31,33,35,37,39,40],[31,31,32,34,36,38,40]];
function pathTo(seed,u,ref){
 if((seed&~u)!==0n)return null;
 const bits=[];for(let v=u&~seed;v;v&=v-1n)bits.push(v&-v);const Q=[seed];for(let b of bits)Q.push(...Q.map(w=>w|b));
 const Cc=Q.map(w=>18+F(w).length), deficits=Cc.map((v,i)=>ref[pc(i)]-v);
 if(deficits.some(d=>d<0))throw Error('baseline');
 const D=[{sum:0,lin:0,ways:1,trail:[deficits[0]]}];
 for(let i=1;i<Q.length;i++){let best={sum:Infinity,lin:Infinity,ways:0};for(let j=i;j;j&=j-1){let k=i^(j&-j),prior=D[k],s=prior.sum+deficits[i],l=Math.max(prior.lin,deficits[i]);if(s<best.sum||s===best.sum&&l<best.lin)best={sum:s,lin:l,ways:0,trail:[...prior.trail,deficits[i]]};if(s===best.sum&&l===best.lin)best.ways+=prior.ways;}D.push(best);}
 return D.at(-1);
}
const classes=[], detail=[];
for(let j=0;j<3;j++){const h={};for(const w of M.out[2][j]){const d=pathTo(P[j],BigInt(w),benchmarks[j]);const key=d.sum+"/"+d.lin;h[key]=(h[key]||0)+1;detail.push({j,w,...d});}classes.push(h);}
if(JSON.stringify(classes)!=="[{\"9/3\":1,\"7/2\":1,\"5/1\":4,\"4/1\":1,\"3/1\":12},{\"3/1\":2,\"2/1\":5},{\"1/1\":1}]")throw Error("endpoint classes");
return {classes,detail};
```
