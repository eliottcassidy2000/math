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