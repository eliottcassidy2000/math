# An integral period increment attains the widened Collatz center cut

The [common rational cut slope](https://github.com/eliottcassidy2000/math/blob/8b1e5483ed2eef643713810c314448be37e1fcb5/research/collatz-widened-center-cut-common-rational-slope.md) is attained asymptotically for the grouped CRT-center problem at optimal length 888D and distance 192D. More strongly, the **same integer increment** works on both rails. Take
```
P = 2,378,376 widths,
extra centers = 773,187,228 = (650831/2002) P.
```
For every positive D, each grouped inventory multiplicity at D+P equals its multiplicity at D plus its own limiting slope times P. The increment below fits in these additional inventories, uses exactly 888P reads and has distance 192P. Thus **every verified sharp inventory extends** from D to D+tP. This is about the full center types; the smaller period [12012 of the scalar cut correction](https://github.com/eliottcassidy2000/math/blob/43b9c94a7bc2a618fe456def7a0302dfac0249f3/research/collatz-widened-center-cut-period-12012.md) by itself does not imply a period for the inventories.

In particular, on genuine widths D=4^k, the exact cut values are attained for **k≡2 or 3 mod 990**, starting with the [verified widths D=16 and D=64](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md). This gives infinitely many genuine broadened merger progressions on each rail. No exact finite cut attainment for every other phase is asserted.

## Why the inventory, not only its price, adds

In center coordinate x=P_cell/n (n is 242 times the product slope), the half-open strip of scale i is [A_i D+B_i,A'_i D+B_i), independently of the wrap index. The exact A_i are (M a_i+d_i−s b_i)/(242a_i), with A'_i adding 12b_i/(242a_i), and B_i=s b_i/(242a_i). For the representative roots and both rails, endpoint order is stable for all D≥1. The lcm of the reduced denominators of the twenty A_i,A'_i is 2,378,376. The [absolute count and endpoints](https://github.com/eliottcassidy2000/math/blob/df0e97c074693e702a22f6a443a5d5b50fd693e5/research/fermat-collatz-center-cut-rational-growth-and-rail-period.md) verify these inputs.

On each interval between consecutive endpoints and for a fixed reduced denominator q, the complete multiset of available product masks is constant. For each slope n divisible by q there is one product at a center of denominator q, if that slope has a live nonzero mask. Passing from D to D+P changes both endpoints by integers; the number of q-centers therefore changes by phi(q) times the increase in interval length. This gives the full positive inventory increment, stratified by its multiset and by the presence of forced mask 584. Fixed-width intervals contribute no increment. Reflection makes the limiting multiplicities agree on both rails.

One can allocate two banks against the sum of their type inventories by choosing disjoint centers of each type. At mandatory centers add the available product counts by mask; every product is assigned to exactly one center, and increasing roots preserves the finite inventory. Thus the union of the two banks gives length 888(D+P) and distance at least 192(D+P) on the **one** new board. The cut rises by exactly 773187228, so a sharp input bank remains sharp. The [grouped CRT lift](https://github.com/eliottcassidy2000/math/blob/d4f61c71be68b98985ef3aad3f36d821d2497830/research/collatz-mask-584-forced-centers-cross-mask-reuse.md) produces distinct physical cells at that widened width. It does not give a square-root aperture. Since the odd part of P is 297297, 4^990≡1 mod 297297; k≥2 already absorbs the factor 8.

## Exact inventory certificate

A continuous solve suggested the increment; the following replay uses integer capacities and integer read counts only. Buy all inventory of price strictly above four; at price four buy the full type stock except for the explicitly omitted and partial entries. No lower-price type is needed. All 1023 nonzero input differences are checked.

```js
const inv=function area(s){
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const price=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;const G=new Map();for(let i=0;i<10;i++)for(let j=1;j<=30;j++){const n=j*Z[i][0]*242/Z[i][1];if(n>=31*242)continue;G.set(n,(G.get(n)??0)|(1<<i));}
const Q=[...new Set([...G.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(q=>!(n%q))))];const K=242n*Z.reduce((t,[a])=>t*BigInt(a)/gcd(t,BigInt(a)),1n);
const I=Z.map(([a,b,d])=>{if(s<0)d=12*(a-b)-d;return [BigInt(d-s*b)*(K/BigInt(a))/242n,BigInt(d+(12-s)*b)*(K/BigInt(a))/242n]});
if(Z.some(([a])=>K%BigInt(242*a)))throw Error("scale");
const X=[...new Set(I.flat())].sort((a,b)=>a<b?-1:a>b?1:0);let seeded=0n, bonus=0n;const types=new Map(),base=new Map();
for(const q of Q){
 const phi=Array.from({length:q},(_,i)=>i).filter(i=>gcd(i,q)===1).length;
 const J=[...G].filter(([n])=>n%q===0);let a=0n,b=0n;
 for(let k=0;k+1<X.length;k++){
  const l=X[k],c=X[k+1]-l;const window=I.reduce((m,[u,v],i)=>u<=l&&l<v?m|(1<<i):m,0);
  const N=J.map(([n,m])=>[n,m&window]); const p=N.reduce((t,[,m])=>t+(price.get(m)??0),0);
  
 const cell=BigInt(phi)*c;const III=N.map(x=>x[1]).filter(Boolean).sort((a,b)=>a-b);
 if(!III.length)continue;
 if(N.some(([n,m])=>n===4752&&m===584)){
  a+=BigInt(p*phi)*c;for(const i of III)base.set(i,(base.get(i)??0n)+cell);
 }else{
  b+=BigInt(Math.max(0,p-4)*phi)*c;
  if(p>=4){const key=III.join();types.set(key,(types.get(key)??0n)+cell);}
 }
 }
 seeded+=a;bonus+=b;
}
const fmt=(a,b)=>{const d=gcd(a,b);return `${a/d}/${b/d}`;};const den=K/2378376n; if([...types.values(),...base.values()].some(v=>v%den))throw Error('period counts noninteger');return {base:[...base].map(([a,b])=>[a,Number(b/den)]),types:[...types].map(([a,b])=>[a.split(',').map(Number),Number(b/den)]),prices:[...price],S:fmt(seeded,K),B:fmt(bonus,K),C:fmt(1872n*K-seeded-bonus,4n*K),num:[String(seeded),String(bonus),String(K)]};
};
const W={"A":[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768],"x":[80472744,57081024,114162048,0,147851352,33689304,80472744,57081024,0,0,0,228324096,171243072,0,57081024,0,57081024,57081024,57081024,171243072,0,33689304,0,80472744,171243072,0,57081024,57081024,171243072,171243072],"n":773187228,"zeros":[40,60,61,119,120,121,129,139,140,141,142,143,144,152,153,154,155,156,157],"partials":[[4,875952,10977120],[23,47165976,81544320],[69,107457768,131725440],[98,22445280,40772160],[125,2419956,23950080],[127,6735960,47900160],[136,2703096,10777536],[138,10697544,10810800],[151,1488168,158070528],[158,6054048,34594560]],"min":456648192,"len":2111997888};
const P=2378376;
const plus=inv(1),minus=inv(-1),base=new Map(plus.base),p=new Map(plus.prices);
const typeMap=new Map(minus.types.map(([T,k])=>[T.join(),k]));
if(plus.types.length!==338||minus.types.length!==338||plus.types.some(([T,k])=>typeMap.get(T.join())!==k))throw Error("reflection");
if(plus.base.some(([j,k])=>new Map(minus.base).get(j)!==k))throw Error("base");
const part=new Map(W.partials.map(([i,x,])=>[i,x]));let optional=0,n=0;
for(const [T,k] of plus.types){
 const c=T.reduce((s,j)=>s+(p.get(j)??0),0);
 let y=k;
 if(c===4){const i=optional++;y=W.zeros.includes(i)?0:part.get(i)??k;}
 if(c<4||!Number.isSafeInteger(y)||y<0||y>k)throw Error("type capacity");
 n+=y;for(const j of T)base.set(j,(base.get(j)??0)+y);
}
if(n!==773187228||W.x.reduce((s,t)=>s+t,0)!==888*P||
   W.x.some((x,i)=>!Number.isSafeInteger(x)||x<0||x>(base.get(W.A[i])??0)))throw Error("inventory");
if(W.x[W.A.indexOf(584)]!==72*P)throw Error("mandatory stock");
const odd=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
for(let v=1;v<1024;v++)if(W.x.reduce((s,x,i)=>s+x*odd(v&W.A[i]),0)<192*P)throw Error(v);
let r=1n;for(let i=0;i<990;i++)r=r*4n%297297n;
if(r!==1n)throw Error("width clock");
```

The result resolves the limiting continuous-feasibility question and gives an integral, physically realizable extension on two classes of genuine powers. An inventory on another width is a separate question, as is crediting calibration cells to already occupied centers.

The exact slope of the *true integer optimum* on **all** genuine widths is therefore 650831/2002, with a bounded error. For each of the finitely many width residues modulo P choose a feasible base of width on that residue; one may simply use the stock-dilation of the width-one read vector, since widening multiplies each mask stock. Those base inventories need not be sharp. Adding the period block gives the required upper bound with constant error, and the cut gives the lower bound. This supplies the exact common slope in the [eventual integer-period argument](https://github.com/eliottcassidy2000/math/blob/ebafc4d6d08b0d25d887a067c00698a7ab7e7e49/research/ramanujan_collatz_true_widened_center_optimum_eventual_period.md). It does not identify the ultimate minimal period of the true correction.

## Independent width-256 bank, and eleven exact exponent classes

The cut is attainable at D=256: 83,224 new centers on plus, 83,222 on minus, after the 18,432 forced centers. The independent verifier below buys every above-four center and uses every priced product on both rails. On plus the two units between the cut price required and the price purchased therefore do not come from throwing away a priced product. It does not pin the width-one mask vector.

[Scholze's new integer inventories](https://github.com/eliottcassidy2000/math/blob/3d645c531022052e41affeea50977c6351d403c7/research/collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md) establish sharp base widths through 4^12. Applying the exact period increment here to those base inventories proves cut attainment at **every exponent congruent to one of 2,3,…,12 modulo 990**, on both rails.

```js
const inventory=function boundary(s,D){
D=BigInt(D);
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const price=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const M=s>0?373421865n:1536n*242n*2000n-373421865n-12n;
const gcd=(a,b)=>b?gcd(b,a%b):a,K=242n*Z.reduce((t,[a])=>t*BigInt(a)/gcd(t,BigInt(a)),1n);
const G=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){const n=j*Z[i][0]*242/Z[i][1];if(n===31*242)throw Error("cap seam");if(n<31*242)G.set(n,(G.get(n)??0)|(1<<i));}
const Q=[...new Set([...G.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(q=>!(n%q))))];
const A=Z.map(([a,b,d])=>{if(s<0)d=12*(a-b)-d;const u=K/BigInt(242*a);return [[(M*BigInt(a)+BigInt(d-s*b))*u,BigInt(s*b)*u],[(M*BigInt(a)+BigInt(d+(12-s)*b))*u,BigInt(s*b)*u]];});
const I=A.map(row=>row.map(([a,b])=>a*D+b));const points=[...new Set(I.flat())].sort((a,b)=>a<b?-1:a>b?1:0);
let S=0n,B=0n;const types=new Map(),base=new Map();
const ce=(a,b)=>(a+b-1n)/b;
for(const q of Q){
const J=[...G].filter(([n])=>n%q===0),pre=[0];for(let i=0;i<q;i++)pre.push(pre.at(-1)+Number(gcd(i,q)===1));
const z=BigInt(q),rank=x=>(x/z)*BigInt(pre[q])+BigInt(pre[Number(x%z)]);
for(let j=0;j+1<points.length;j++){
 const l=points[j],u=points[j+1], mask=I.reduce((v,[x,y],i)=>x<=l&&l<y?v|(1<<i):v,0);
 const count=rank(ce(u*z,K))-rank(ce(l*z,K));if(!count)continue;
 const p=J.reduce((t,[,m])=>t+(price.get(m&mask)??0),0);
 
const T=J.map(([n,m])=>m&mask).filter(Boolean).sort((a,b)=>a-b);
if(!T.length)continue;
if(J.some(([n,m])=>n===4752&&(m&mask)===584)){S+=BigInt(p)*count;for(const m of T)base.set(m,(base.get(m)??0n)+count);}
else {B+=BigInt(Math.max(0,p-4))*count;if(p>=4){const k=T.join();types.set(k,(types.get(k)??0n)+count);}}

}}
const maxCross=A.flat().reduce((x,[a,b],i,arr)=>arr.reduce((y,[c,d])=>{if(a===c||!(a>c&&d>b))return y;const r=(d-b)/(a-c)+1n;return r>y?r:y;},x),1n);
return {base:[...base].map(([m,k])=>[m,Number(k)]),types:[...types].map(([t,k])=>[t.split(',').map(Number),Number(k)]),S:String(S),B:String(B),bound:String(ce(1872n*D-S-B,4n)),period:String(K),stable:String(maxCross)};
};
const W=[["minus",[8662,6144,12288,0,15914,3626,8662,6144,0,0,0,24576,18432,0,6144,0,6144,6144,6144,18432,0,3626,0,8662,18432,0,6144,6144,18432,18432],[[0,0],[4,93],[6,0],[9,0],[10,0],[11,0],[13,0],[14,0],[15,0],[16,0],[17,0],[18,0],[19,0],[20,0],[21,0],[22,0],[23,5575],[28,0],[29,0],[32,0],[34,0],[35,0],[36,0],[37,0],[38,0],[39,0],[40,11568],[41,0],[42,0],[43,0],[44,0],[45,0],[46,0],[48,0],[49,0],[50,0],[52,0],[53,0],[54,0],[55,0],[56,0],[57,0],[58,0],[59,0],[60,0],[61,0],[65,0],[66,0],[68,0],[69,0],[70,0],[71,0],[72,0],[74,0],[75,0],[76,0],[77,0],[78,0],[79,0],[80,0],[82,0],[83,0],[84,0],[85,0],[86,0],[87,0],[88,0],[90,0],[92,0],[93,0],[94,0],[95,0],[96,0],[97,0],[101,0],[102,0],[103,0],[104,0],[105,0],[107,0],[108,0],[109,0],[111,0],[114,0],[115,0],[117,0],[118,0],[120,3539],[121,0],[122,0],[123,0],[125,0],[126,0],[127,1241],[128,0],[129,2838],[130,0],[131,0],[134,0],[136,395],[138,0],[140,1604],[143,0],[144,0],[146,0],[151,11678],[153,1],[154,0],[155,0],[156,0],[157,0],[158,651]]],["plus",[8661,6144,12288,0,15915,3626,8662,6144,0,0,0,24576,18432,0,6144,1,6144,6143,6145,18431,0,3626,0,8661,18433,1,6144,6143,18432,18432],[[0,0],[4,94],[5,0],[9,0],[10,0],[11,0],[13,0],[14,0],[15,0],[16,0],[17,0],[18,0],[19,0],[20,0],[21,0],[22,0],[23,5576],[28,0],[29,0],[32,0],[34,0],[35,0],[36,0],[37,0],[38,0],[39,0],[40,11568],[41,0],[42,0],[43,0],[44,0],[45,0],[46,0],[48,0],[49,0],[50,0],[52,0],[53,0],[54,0],[55,0],[56,0],[57,0],[58,0],[59,0],[60,0],[61,0],[63,0],[65,0],[66,0],[68,0],[69,0],[70,0],[71,0],[72,0],[74,0],[75,0],[76,0],[77,0],[78,0],[79,0],[80,0],[82,0],[83,0],[84,0],[85,0],[86,0],[87,0],[88,0],[90,0],[92,0],[93,0],[94,0],[95,0],[96,0],[97,0],[101,0],[102,0],[103,0],[104,0],[105,0],[107,0],[108,0],[109,0],[111,0],[114,0],[115,0],[117,0],[118,0],[120,3540],[121,0],[122,0],[123,0],[125,0],[126,0],[127,1241],[128,0],[129,2838],[130,0],[131,0],[134,0],[136,415],[138,0],[140,1624],[143,0],[144,0],[146,0],[151,11658],[153,0],[154,0],[155,0],[156,0],[157,0],[158,651]]]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768],p=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
let test=0;
for(const [rail,x,alter] of W){
 const s=rail==="plus"?1:-1, I=inventory(s,256), base=new Map(I.base), mods=new Map(alter);
 let n=0,optional=0;
 for(const [T,k] of I.types){
  const c=T.reduce((s,j)=>s+(p.get(j)??0),0);
  const y=c>4?k:mods.get(optional++)??k;
  if(c<4||y<0||y>k||!Number.isInteger(y))throw Error("stock");
  n+=y;for(const j of T)base.set(j,(base.get(j)??0)+y);
 }
 const waste=A.reduce((s,j,i)=>s+(p.get(j)??0)*((base.get(j)??0)-x[i]),0);
 if(n!==+I.bound||n!==(s===1?83224:83222)||waste!==0||
 x.reduce((s,t)=>s+t,0)!==888*256||x.some((t,i)=>t<0||t>(base.get(A[i])??0)))throw Error("inventory");
 const odd=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
 for(let v=1;v<1024;v++)if(x.reduce((s,t,i)=>s+t*odd(A[i]&v),0)<192*256)throw Error(v);
 test++;
}
if(test!==2)throw Error(test);
```
