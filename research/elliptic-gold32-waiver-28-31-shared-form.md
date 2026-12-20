# The Gold32 shared-waiver frontier skips seven as well as five

[Euler's 27-waiver census](https://github.com/eliottcassidy2000/math/blob/bee43441b2c3053437597733a8e1573cd0223162/research/euler-elliptic-gold32-waiver-frontier-25-27.md) found the first six-plane families and a shared minimum-score form in every one. Extend the exact union search to 31 waived words:

| Waiver size | Maximum planes | Maximizing labeled plane families | Common forms used |
|---:|---:|---:|---:|
| 28 | 6 | 90 | 20 |
| 29 | 6 | 230 | 40 |
| 30 | 8 | 20 | 20 |
| 31 | 9 | 20 | 10 |

Every maximizing family in this table shares a single minimum-score form, again *not imposed in the search*. Every maximizing family has a free orbit under the [pinned cyclic stabilizer of order ten](https://github.com/eliottcassidy2000/math/blob/66804f667bf32e70ff97549b237446d8a9b025d9/research/elliptic-gold32-pinned-semiaffine-orbits.md). Thus the numbers of inequivalent optimal families are 9, 23, 2, 2 respectively. The jump from six to eight does not mean seven planes are impossible: it means no waiver budget in this interval has seven as its *maximum*.

At 30, each of 20 centers supports exactly one maximizing family. At 31, just ten centers survive, with two families each. For example the eight planes with low common form 1027 and other low forms 1062,1180,1202,1360,1476,1514,1556,1890 have union size 30.

## Fast exact union search

Compute the same named 90-bit bad sets as in [the 14–24 frontier](https://github.com/eliottcassidy2000/math/blob/0f592ed44ca1ca2aa0a14efd90b8e2390f078101/research/elliptic-gold32-optimal-plane-waiver-frontier.md). Store each set in three 32-bit blocks. When branching on the next plane, intersect the successor list with all planes individually feasible together with the new **entire** union. If a plane already violates the budget with the current union, it can never reenter. The size of that successor list is also an exact upper bound on how many more planes can be kept. Strictly inferior branches may be pruned; ties are retained to count the families. Orbit checks act on the resulting list, not on the branch search. This is a finite problem for the 410 optimal planes, not a bound on unrestricted six-erasure banks.

```js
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


const permute=(x,map)=>map.reduce((w,i,j)=>w|(((x>>>j)&1)<<i),0);
const index=new Map(W.map((w,i)=>[w,i])),ib=new Map(B.map((r,i)=>[r,i])),G0=[];
for(let j=0;j<5;j++)for(let c=1;c<32;c++)for(let d=0;d<32;d++){
 let map=Array.from({length:32},(_,x)=>{let z=x;for(let k=0;k<j;k++)z=mul(z,z);return mul(c,z)^d;});
 if(permute(a,map)!==a)continue;G0.push(B.map(u=>{let z=index.get(permute(W[u],map));return ib.get(Math.min(z,z^35));}));
}
const I=new Map(badset.map((x,i)=>[x,i]));const maps=G0.map(P=>badset.map(x=>I.get(P.reduce((s,j,i)=>s+((x>>BigInt(i)&1n)<<BigInt(j)),0n))));const U=badset.map(x=>[Number(x&0xffffffffn),Number(x>>32n&0xffffffffn),Number(x>>64n)]);
function bc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xF0F0F0F)*0x1010101)>>>24;}
const A=U.map(u=>u[0]),B1=U.map(u=>u[1]),C=U.map(u=>u[2]);
function run(K){
 let max=0,best=[],vis=0;
 function go(S,T,a,b,c){
  vis++;
  if(S.length>max){max=S.length;best=[];}
  if(S.length===max)best.push(S);
  for(let i=0;i<T.length;i++){
   if(S.length+T.length-i<max)break;
   let j=T[i],x=a|A[j],y=b|B1[j],z=c|C[j],R=[];
   for(let h=i+1;h<T.length;h++){let q=T[h];if(bc(x|A[q])+bc(y|B1[q])+bc(z|C[q])<=K)R.push(q);}
   if(S.length+1+R.length>=max)go([...S,j],R,x,y,z);
  }
 }
 go([],U.map((_,i)=>i),0,0,0);
 const common={};for(let I of best){let F=E[I[0]].filter(f=>I.every(i=>E[i].includes(f))),key=F.map(f=>score.get(f)).join(",");common[key]=(common[key]||0)+1;}
 return {K,max,count:best.length,vis,common,ex:best[0]?.map(i=>E[i]),best};
}


const expected=[[28,6,90,20],[29,6,230,40],[30,8,20,20],[31,9,20,10]];
for(const [K,M,N,C0] of expected){
 const R=run(K),key=L=>L.slice().sort((a,b)=>a-b).join(",");
 const F=new Map(R.best.map(L=>[key(L),L])),sizes={},cent={};
 for(const L of R.best){const h=E[L[0]].find(h=>L.every(i=>E[i].includes(h)));
  if(score.get(h)!==-12)throw Error("not a low star");
  cent[h]=(cent[h]||0)+1;
 }
 while(F.size){
  const L=F.values().next().value,A=new Set(maps.map(P=>key(L.map(i=>P[i]))));
  for(const a of A)if(!F.delete(a))throw Error("missing orbit");
  sizes[A.size]=(sizes[A.size]||0)+1;
 }
 if(R.max!==M||R.count!==N||Object.keys(cent).length!==C0||sizes[10]!==N/10)throw Error("frontier");
 console.log(K,M,N,C0,sizes);
}
```

The search transfers the [same-name retimed handoff](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) into a hereditary union filter, uses the [sharp Walsh margin](https://github.com/eliottcassidy2000/math/blob/1698d4d376245a9f2d8129acd836463c16d42b39/research/elliptic-six-erasure-gold32-walsh-blocking-margin.md) to restrict the plane class, and keeps the distinction between a symmetry orbit and a physical witness established by the [semiaffine decomposition](https://github.com/eliottcassidy2000/math/blob/66804f667bf32e70ff97549b237446d8a9b025d9/research/elliptic-gold32-pinned-semiaffine-orbits.md).
