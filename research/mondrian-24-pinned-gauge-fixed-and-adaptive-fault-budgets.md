# Pinned Mondrian gauge: 3/6/8 fixed tests, 3/5/7 adaptive

Use the published 24-piece layout's single 256-element marked-box gauge orbit, and the same positive-side and canonical box comparisons as the [clean gauge veto](https://github.com/eliottcassidy2000/math/blob/cddc556154d02dbddef359978ca5d0957a8e6799/research/mondrian-24-positive-gauge-orbit-three-height-veto.md). Certify the published representative against the other orbit members uniformly at every precision k≥14. The exact distinct-test budgets are:

| Fault | Fixed | Adaptive |
|---|---:|---:|
| None | 3 | 3 |
| One flagged erasure | 6 | 5 |
| One arbitrary wrong result | 8 | 7 |

This is certification within one specified modular orbit, not reconstruction of all other modular lifts or all contact orders.

## Pin the source before testing the gauges

The [stabilizer action](https://github.com/eliottcassidy2000/math/blob/cddc556154d02dbddef359978ca5d0957a8e6799/research/mondrian-24-free-terminal-gauge-stabilizer-and-eight-step-extinction.md) translates **nonsource** heights only. With q=2^(k−8), u=1+jq, and H=6600, the canonical height of the source stays zero. For y≠0 use H+u^(-1)(y−H) modulo 2^k. Applying the affine formula also at zero incorrectly moves the source for general j. The clean count remains three; the pinned-source calculation has **four** uniformly optimal triples, not five. They are the two all-height chains from the original proof, or height tests {6,16} with the upper bound at 4,125, or {6,17} with the upper bound at 6,105. In particular every optimal triple tests tile 6's height.

At k≥22, q exceeds all original coordinates. Also q² is divisible by 2^k, so u^(-1)=1−jq. The new lead digits on widths are jx mod 256 and on nonsource heights j(H−y) mod 256, with the original coordinates giving the same tie-breaking for every such k. The source stays zero. This makes each comparison outcome constant in k≥22 at fixed j; no further precisions need enumeration.

## Fixed banks: multiple hits on the failing-comparison set

There are 1,138 different nonempty disagreement masks over k=14,…,22, and 543 are inclusion-minimal. The published chart passes all tests. A fixed clean, erasure-safe, or one-error-safe bank must intersect every mask at least once, twice, or three times, respectively. A simple complete search branches on an unmet mask, adding one of its as-yet-unread labels; with one addition left, intersect all masks that still need a hit. This yields four clean triples and 94 minimum six-test two-hit banks. No seven-test bank hits every mask three times. A concrete eight-test bank consists of height bounds at 665, 4,125, 6,105, and positive heights on tiles 5, 6, 13, 16, 17.

## Adaptive banks

For one erasure, test tile 6's height first. If erased, use the four-test clean bank consisting of bounds at 5,775 and 3,465 and positive heights of tiles 4 and 8. Otherwise use the two clean pairs completing the triples {6,16,20} and {6,17,24}: start on the first pair and if either test is erased, do the second pair. This costs at most five. Four cannot suffice: if tile 6 is queried on the positive path the adversary erases it, leaving at most three successful tests without tile 6; if it is never queried the adversary erases the last query on the positive path, again leaving at most three such tests.

For one wrong result, the following is a seven-test schedule. Proceed down the first column while the reports are positive. On the first negative report, read the fallback in the second column and accept only if it is entirely positive. Here Y(y) means canonical height at y is below H, H(i) asks positive height, and W(i) asks positive width.

| Positive-path test | Fallback after a negative |
|---|---|
| Y(5775) | Y(3465), Y(665), Y(5225), Y(4125), H(5), H(23) |
| Y(4125) | Y(3465), Y(315), Y(5225), Y(6105), H(20) |
| H(15) | Y(1065), H(5), H(7), H(16) |
| H(4) | Y(315), Y(665), W(12) |
| H(16) | Y(6105), H(17) |
| H(6) | H(13) |

For any rival mask, let a be the number of earlier positive-path tests it disagrees with. At the first negative test, if the rival also disagrees, its fallback must hit it at least 2−a times. If the rival agrees there and a=0, the fallback must hit it once. Otherwise the rival has used more than one error already. The table is checked against all 1,138 masks; in this adaptive calculation the first negative test itself changes which inequality applies. Six adaptive tests cannot suffice: the all-positive path needs a two-hit bank and so has length at least six. Removing its last test leaves a rival hit just once in the first five. A negative last report is then consistent with both the published layout (one error on the last test) and that rival (one earlier error). A seventh report is necessary.

## Exact replay

The search may take a few tens of seconds. The adaptive schedules themselves are short certificates and do not need an optimal decision-tree solver.

```js

const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]],H=[[0,5775],[0,3465],[0,315],[315,3465],[315,665],[665,3465],[665,1065],[1065,3465],[1065,1641],[1065,3945],[1641,2409],[1641,3945],[2409,3465],[2409,5225],[3465,5775],[3465,4125],[3465,6105],[3945,5225],[4125,5775],[4125,6600],[4125,6105],[5225,6105],[5775,6600],[6105,6600]],W=16128,T=6600;
const vs=(G,t)=>[...new Set(G.flat())].filter(x=>x&&x!==t);
const K=[...vs(V,W).map(x=>["xb",x]),...vs(H,T).map(x=>["yb",x]),...V.map((_,i)=>["w",i+1]),...H.map((_,i)=>["h",i+1])];
const masks=[],bit=i=>1n<<BigInt(i);
for(let k=14;k<=22;k++){
 const m=2**k,q=2**(k-8),M=BigInt(m),red=a=>(a%m+m)%m;
 for(let j=1;j<256;j++){
  const u=1+j*q; let inv=1n;
  for(let l=0;l<6;l++)inv=inv*(2n-BigInt(u)*inv)%M;
  inv=red(Number(inv));if(red(u*inv)!==1)throw Error("inverse");
  const x=a=>red(u*a),y=a=>a===0?0:red(T+inv*(a-T));let good=0n;
  for(const [i,[t,n]] of K.entries()){
   const ok=t==="xb"?x(n)<W:t==="yb"?y(n)<T:t==="w"?x(V[n-1][0])<x(V[n-1][1]):y(H[n-1][0])<y(H[n-1][1]);
   if(ok)good|=bit(i);
  }
  masks.push(good);
 }
}

const full=(1n<<BigInt(K.length))-1n;
const A=[];const P=[...new Set(masks.map(m=>full^m))].sort((a,b)=>pop0(a)-pop0(b));
function pop0(m){let n=0;for(;m;m&=m-1n)n++;return n;}
for(const x of P)if(!A.some(y=>(x&y)===y))A.push(x);
if(P.length!==1138||A.length!==543)throw Error("mask counts");

const M=(1n<<BigInt(K.length))-1n;
function n2(x){if(!x)return 0;x&=x-1n;if(!x)return 1;x&=x-1n;return x?3:2;}
const pop=a=>{let n=0;for(;a;a&=a-1n)n++;return n;};
function solve(t,k){
 const seen=new Set(),sol=new Set();let calls=0;
 function walk(s,left){
  calls++;if(seen.has(s))return;seen.add(s);
  let best=null,ts=1000,add=M;
  for(const cut of A){
   const need=t-n2(s&cut);if(need<=0)continue;
   if(need>left)return;
   const cand=cut&~s;
   if(left===1){add&=cand;if(!add)return;}
   else{const size=pop(cand)-(need-1)*8;if(size<ts){ts=size;best=cand;}}
  }
  if(left===1){
   for(;add;){const b=add&-add;add-=b;sol.add(s|b);}
   return;
  }
  if(!best){sol.add(s);return;}
  for(;best;){const b=best&-best;best-=b;walk(s|b,left-1);}
 }
 if(k===0)return {calls:0,sol:[]};
 walk(0n,k);return {calls,sol:[...sol].map(b=>K.filter((_,i)=>b>>BigInt(i)&1n))};
}

const C=solve(1,3),D=solve(2,6);
const B0=[22,51,59,63,21,52,62,15].reduce((m,j)=>m|bit(j),0n);
if(solve(1,2).sol.length||C.sol.length!==4||solve(2,5).sol.length||D.sol.length!==94||
  solve(3,7).sol.length||A.some(x=>n2(x&B0)<3))throw Error("fixed optimality");
const idx=k=>K.findIndex(v=>v[0]===k[0]&&v[1]===k[1]);
const B=k=>bit(idx(k)),masksOf=keys=>keys.reduce((a,k)=>a|B(k),0n);
const h6=B(["h",6]),safe=masksOf([["yb",5775],["yb",3465],["h",4],["h",8]]);
if(C.sol.some(t=>!(masksOf(t)&h6))||(safe&h6)||A.some(x=>!(x&safe)))throw Error("erasure");
const tape=[[["yb",5775],[["yb",3465],["yb",665],["yb",5225],["yb",4125],["h",5],["h",23]]],[["yb",4125],[["yb",3465],["yb",315],["yb",5225],["yb",6105],["h",20]]],[["h",15],[["yb",1065],["h",5],["h",7],["h",16]]],[["h",4],[["yb",315],["yb",665],["w",12]]],[["h",16],[["yb",6105],["h",17]]],[["h",6],[["h",13]]]];
let S=0n;
for(const [lab,bank] of tape){
 const q=B(lab),Z=masksOf(bank);
 if(Z&(S|q)||bank.length+pop(S)+1>7)throw Error("distinct reads");
 for(const x of P){
   const a=n2(x&S),need=x&q?2-a:a?0:1;
   if(n2(x&Z)<need)throw Error("lie audit");
 }
 S|=q;
}
if(A.some(x=>n2(x&S)<2))throw Error("all positive branch");

```
