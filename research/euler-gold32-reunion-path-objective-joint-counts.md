# Total regret and worst regret are different objectives at the Gold32 reunion

The [persistent ladder result](https://github.com/eliottcassidy2000/math/blob/5bff451e76d20522f8f674191bc7aee2a7d4186c/research/elliptic-gold32-reunion-63-persistent-ladder-regret.md) minimizes total regret, then the maximum per-budget loss. Retain the whole distribution over named orders instead. For a subset S of the endpoint's newly waived words, the exact recurrence is to shift each predecessor's pair (total,worst) to (total+deficit(S), max(worst,deficit(S))), then sum multiplicities across all last insertions. Keeping all worst values matters: a later large loss can erase a prior advantage in the worst coordinate.

For the common 63-waiver endpoint:

    seed    all orders    min total    orders with that total by worst loss    max total
    55      40320         3            8 at worst 1; 72 at worst 2            34
    56       5040         2            40 at worst 1                          25
    57        720         1            40 at worst 1                          16

Thus 80 orders attain the minimum total from 55, but only 8 of them meet the sharper uniform one-plane guarantee. The other two starts do not exhibit this distinction at their minimal totals. This does not compare different terminal endpoints or unrestricted waiver routes.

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

const end=climb(P[2],24).masks[0],out=[];
for(let h=0;h<3;h++){
 const bits=[];for(let v=end&~P[h];v;v&=v-1n)bits.push(v&-v);
 const Q=[P[h]];for(const b of bits)Q.push(...Q.map(w=>w|b));let D=[new Map([['0,0',1]])];
 for(let i=1;i<Q.length;i++){
 const d=benchmarks[h][pc(i)]-18-F(Q[i]).length,A=new Map();
 for(let j=i;j;j&=j-1)
 for(const [g,n] of D[i^(j&-j)]){const [s,m]=g.split(',').map(Number),key=[s+d,Math.max(d,m)].join(',');A.set(key,(A.get(key)??0)+n);}
 D.push(A);
 }
 const H=[...D.at(-1)].map(([k,n])=>[...k.split(",").map(Number),n]),m=Math.min(...H.map(x=>x[0]));
 out.push([H.reduce((a,x)=>a+x[2],0),m,H.filter(x=>x[0]===m).sort((a,b)=>a[1]-b[1]).map(x=>x.slice(1)),Math.max(...H.map(x=>x[0]))]);
}
return out;})();
if(JSON.stringify(t)!=="[[40320,3,[[1,8],[2,72]],34],[5040,2,[[1,40]],25],[720,1,[[1,40]],16]]")throw Error("joint regret");
console.log(t);
```
