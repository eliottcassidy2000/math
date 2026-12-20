# The Gold32 reunion orders split into a cube and a pair of hexagons

[Euler counted](https://github.com/eliottcassidy2000/math/blob/ae78e8ccefe907d44ce77f3beb993e4cdb2589a8/research/euler-gold32-reunion-path-objective-joint-counts.md) 80 minimum-total orders from the 55 seed, of which eight also keep the peak regret at one, and 40 minimum-total orders from each later seed. These are not isolated permutations. At all three starts there are exactly **two** block schedules. Read brackets left to right and permute freely inside each bracket:

    Small: [340,543] [1564] [782] [603,1865] [tail]
    Large: [340,782,1564] [543,603,1865] [tail]

The tail is [144,393] from 55, [393] from 56, and empty from 57. Among minimum-total orders, the one comparison **543 before 1564** identifies the small schedule at all three starts. At 55 it is also exactly the test for peak regret one. All of the large schedule then incur a peak of two. At the later starts both schedules have peak one.

Connect orders by swapping adjacent names and keeping minimum total regret. Within a schedule the components are Cartesian products of the adjacent-swap graphs for the individual blocks. A two-name block gives an edge, and a three-name block gives a hexagon. From 55 the small component is the **3-cube**, the large is **two hexagons times an edge**. From 56 or 57 the small component is a square, the large is the product of two hexagons. There are no boundary edges: on the six core names every small order reverses at least two comparisons relative to every large order (among 543, 1564, and 782). This realizes the [order-hexagon/repeated-square distinction in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) without treating an unconstrained adjacent exchange as a legitimate gluing. The scope is the named common 63 endpoint.

The **sharp exchange barrier is one additional plane-step** at every start. At an optimal order you cannot cross between components by optimal adjacent transpositions. But move 543 two places right, starting from the core order (340,543,1564,782,603,1865), holding the tail fixed. The intermediate order (340,1564,543,782,603,1865) has total regret 4, 3, or 2 at the three starts. Its peak is two at the first start and one at the later two. The second move reaches (340,1564,782,543,603,1865), in the other component. In the certificate, assigning the indicated tail and reading successive masks for the middle core order gives the intermediate values. Thus two swaps are necessary and sufficient, and the same local bridge works in all three charts.

## Exact block certificate

Construct the deficit of every subset of the endpoint's remaining names from the named residual masks. Enumerate all permutations of those at most eight names and check both implications of the block rule, including the comparison test and peak profile. Counts then follow from block sizes; the graph assertions follow from adjacent swaps inside the blocks.

```js
const actual=(()=>{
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

const P=[c.masks[0],d.masks[0],e.masks[0]],ref=[[29,30,31,32,34,36,38,39,40],[30,31,31,33,35,37,39,40],[31,31,32,34,36,38,40]],w=climb(P[2],24).masks[0];
const rec=[];
function run(start,v,j){
 const ls=B.filter((_,i)=>((w&~start)>>BigInt(i)&1n)!==0n),bits=[];for(let x=w&~start;x;x&=x-1n)bits.push(x&-x);
 const Q=[start];for(const b of bits)Q.push(...Q.map(z=>z|b));
 const D=Q.map((z,i)=>v[pc(i)]-18-F(z).length),hist=[{},{}];
 const tail=[[144,393],[393],[]][j];
 const small=[[340,543],[1564],[782],[603,1865],tail],big=[[340,782,1564],[543,603,1865],tail];
 function block(S,BB){let i=0;for(const T of BB){if(!S.slice(i,i+T.length).every(s=>T.includes(s)))return false;i+=T.length;}return i===S.length;}
 function go(S,m,s,h){
 if(S.length===ls.length){
  const x=block(S,small),y=block(S,big);
  if(x&&y||((s===3-j)!==(x||y)))throw Error("block law "+S);
  if((S.indexOf(543)<S.indexOf(1564))!==x&&(x||y))throw Error("separator");
  if(x||y)hist[y?1:0][h]=(hist[y?1:0][h]||0)+1;
  if(s<3-j)throw Error("minimum");
  return;
 }
 for(let i=0;i<ls.length;i++)if(!(m>>i&1)){const a=m|1<<i;go([...S,ls[i]],a,s+D[a],Math.max(h,D[a]));}
 }
 go([],0,0,0);return hist;
}
return P.map((s,j)=>run(s,ref[j],j));
})();
if(JSON.stringify(actual)!=="[[{\"1\":8},{\"2\":72}],[{\"1\":4},{\"1\":36}],[{\"1\":4},{\"1\":36}]]")throw Error("block profiles");
console.log(actual);
```
