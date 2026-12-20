# A count plateau need not preserve the best next state

Euler's [54-waiver tie census](https://github.com/eliottcassidy2000/math/blob/8a8d7cbe086d8bb49b219aadccacbdfd5e4bbb4b/research/euler-gold32-full-star-waiver-54-no-gain-fifteen-ties.md) leaves fifteen optimizers for the fixed full star. Rather than treating those as interchangeable, condition on each earlier unique optimum from the [49–53 replay](https://github.com/eliottcassidy2000/math/blob/0d30625907366a23054abcd5552a52885c5f5160/research/elliptic-gold32-full-star-forced-replacement-49-51.md) and keep every one of its named planes.

| Earlier optimum retained | Budget 54 | Budget 55 | Budget 56 |
| ---: | ---: | ---: | ---: |
| 49 | 27 | 27 | 29 |
| 50 | 27 | 28 | 29 |
| 51 | 27 | 27 | 29 |
| 52 | 27 | 29 | 30 |
| 53 | 27 | 28 | 30 |

Numbers in this table are the **exact conditional maxima**, including all 18 star planes. At 54 every route has the same maximum, 27. At 55 the route that keeps the budget-52 optimum reaches 29; the route that keeps the budget-53 optimum is stuck at 28. At 56 both routes reach 30, and one exact 30-plane witness keeps both earlier optima. Thus the comparison uses named persistence, not just the frontier's counts. This is the [A06 gluing-cost, C06 marked end state and C12 exact-face capacity principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) on a single finite union system: equal present capacity can hide different capacities after a further join.

For the 52→55 route the 29-plane witness is unique. Its 11 exterior planes all pass through 1480. Delete any one of its 16 exterior names and at most eight exterior planes remain. Hence **none** of Euler's 15 budget-54 optimizers nests in this particular budget-55 witness, even though the 52 optimizer does. At 56 add the one missing exterior plane (1470,1789,835) from the 53 optimizer. Of the 54 optima exactly one lies inside that 30-plane witness, namely the old 53 optimizer.

## Replay

Restrict to prefixes at one named full star. To extend a prefix with exact union P, replace each residual mask R by R outside P. Enumerate reachable unions up to the difference in budgets; select all planes whose residual is within the new union. This procedure is exact because the earlier planes survive iff their entire mask is included, and distinct added union names can be charged only once. The masks below use the ordering of the 90 names in the cited earlier replay.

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

const f=1141,I=E.map((e,i)=>e.includes(f)?i:-1).filter(i=>i>=0),Z=I.reduce((x,i)=>x|badset[i],0n);
const r={};for(let h=10;h<=14;h++){let mask=BigInt(old[h][0].u), out={};
 const all=E.map((e,i)=>[i,badset[i]&~(Z|mask)]).filter(([i])=>!E[i].includes(f));
 for(let k=15;k<=17;k++){
 const v=k-h,list=all.filter(([i,m])=>m&&pop(m)<=v), S=new Set([0n]),Q=[0n];let cap=0,n=0;
 for(let j=0;j<Q.length;j++){
 let w=Q[j],n1=all.filter(([i,m])=>(m&~w)===0n).length;
 if(n1>cap){cap=n1;n=0;}if(n1===cap)n++;
 for(const [,z] of list){let w1=w|z;if(pop(w1)<=v&&!S.has(w1)){S.add(w1);Q.push(w1);}}
 }
 out[k+39]=[18+cap,n];
 }r[h+39]=out;
}return r;
})();
if(JSON.stringify(t)!=="{\"49\":{\"54\":[27,3],\"55\":[27,50],\"56\":[29,2]},\"50\":{\"54\":[27,3],\"55\":[28,1],\"56\":[29,4]},\"51\":{\"54\":[27,3],\"55\":[27,32],\"56\":[29,2]},\"52\":{\"54\":[27,4],\"55\":[29,1],\"56\":[30,2]},\"53\":{\"54\":[27,1],\"55\":[28,3],\"56\":[30,1]}}")throw Error(JSON.stringify(t));
console.log(t);
```

The unconditional-in-the-fixed-star capacities at 55 and 56 are **at least** 29 and 30 respectively; the table alone is not an upper bound on unrelated families.

The distinct families and predecessor deletions can also be checked by appending these two suffixes separately inside the replay closure, in place of its previous suffix:

```js
const f=1141, Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n);
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const F=w=>R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);
function bridge(h,k){const a=BigInt(old[h][0].u),T=R.filter(([i,m])=>pop(m&~a)<=k-h),Q=[a],seen=new Set(Q);let top=0, best=[];
 for(let j=0;j<Q.length;j++){let w=Q[j],N=F(w);if(N.length>=top){if(N.length>top){top=N.length;best=[];}best.push([w,N]);}for(const [,m] of T){const u=w|m;if(pop(u)<=k&&!seen.has(u)){seen.add(u);Q.push(u);}}}
 return {top,rows:best.map(([w,N])=>({w:String(w),E:N.map(i=>E[i]),pre54:(()=>{let D={};for(let m=w;m;m&=m-1n){const b=m&-m,X=F(w^b).length;D[X]=(D[X]||0)+1;}return D;})()}))};}
const bb=[bridge(13,16),bridge(14,17)];
if (bb[0].top!==11||bb[0].rows.length!==1||bb[1].top!==12||bb[1].rows.length!==1||JSON.stringify(bb[0].rows[0].pre54)!=='{"4":2,"5":5,"6":2,"7":3,"8":4}') throw Error("bridge");
return bb;
```

```js
const f=1141, Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n), UU=155347212276008909999443522n;
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const O=new Set();let h={};for(let x=UU;x;x&=x-1n){const lo=x&-x;for(let y=x^lo;y;y&=y-1n){const w=UU^lo^(y&-y),J=R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);h[J.length]=(h[J.length]||0)+1;if(J.length===9)O.add(J.join(","));}}if(O.size!==1||h[9]!==3||Object.keys(h).some(k=>+k>9))throw Error("two-name deletion");
return {h,n:O.size};
```
