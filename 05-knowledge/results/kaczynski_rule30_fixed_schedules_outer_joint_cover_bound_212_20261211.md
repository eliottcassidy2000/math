# Combining the two outer Walsh obligations raises the fixed-bank bound to 212

For the [fixed three rotation schedules on the 24 late reads](kaczynski_rule30_nim_three_rotation_schedules_for_24_late_reads_20261211.md), each outer schedule needs **at least 71 weights**, not merely the sharp isolated-parallelogram cost of 68. Together with the [middle joint bound of 70](https://app.slack.com/archives/C0CR5PHT4LR/p1796977015216009), the three fixed schedules need at least **212 rows**. This does not claim that 212 suffices, or bound other schedules.

## The common twisted frame

Use killed-mask exponents with generator 18 in the Nim field. A single-schedule exclusive Walsh pattern K obliges the bank to hit every translate of K. On reflecting the chosen starts, equivalently cover Z/255 by K plus the starting set. Translation of each pattern is immaterial.

Both outer schedules have the exclusive pattern {0,151,185,221}. Write points as ju+iv, 0≤j<17 and i modulo 15, with u=185, v=221. The pattern is {0,u,v,u+v}; 17u=5v. For starts A_j⊂Z/15 in column j, every j requires

    (A_j ∪ A_(j−1)) + {0,1} = Z/15

where A_(-1) means A_16 shifted by +5. In particular a_j+a_(j−1)≥8, a_j=|A_j|. At total 68 there are four starts in every column, since the 17-cycle is odd. At total 69 the nonnegative excesses d_j=a_j+a_(j−1)−8 sum to two. The inverse alternating formula gives

    a_j = 4 + (1/2) sum_(k=0..16) (−1)^k d_(j−k),

with cyclic indices. In particular a_j is 3, 4 or 5.

## Third schedule: the seam excludes both 68 and 69

The second exclusive pattern {0,100,119,219}, from times (19,33), normalized mask (2,1), is another parallelogram in **the same frame**: 100=u+10v, 119=4v. Hence every neighboring pair (a,b) of masks must also pass (b∪(a+10))+{0,4}=Z/15.

When both have size four there are precisely fifteen valid transitions: the rotations of {4,6,12,14} → {0,2,8,10}. Thus the next mask is the previous one shifted by 11. A 17-column cycle with the seam shift +5 would require a four-set invariant under shift 17·11+5=192≡12 mod 15. Its orbits have length five, impossible for size four.

There is no joint transition between sizes 3 and 5 in either direction. A size-69 cover would therefore have one size-five column and all others size four. Put the large column at zero. From column 1 through 16 the shift-11 rule gives A_16=A_1; thus the needed pair of conditions is (A_0,A_1) valid and (A_1+5,A_0) valid. Among every five-set A_0 and the fifteen possible four-sets A_1 there are 165 solutions to each condition alone and none to both.

## First schedule: a short prefix already fails

Besides the common parallelogram the first schedule has the following exclusive four-killer patterns, listed in normalized translated form:

    times 19,20, a=11: {0,31,127,197}
    times 20,29, a=3:  {0,118,149,180}
    times 28,39, a=2:  {0,104,135,241}.

A target column must receive at least 15 incidences from each pattern. At size 69 rotate to d_0≥1 and place the other defect unit at s=0,...,16. The four projected incidence tests leave s=1,3,14,16. Up to translating columns, these are just the two profiles (5,4,...,4) and (5,3,5,4,...,4).

Enumerate the neighboring masks for the common pattern, imposing each other column's coverage as soon as its last required mask is known. An overall row rotation (translation by v) lets us choose the minimum mask in the first mask's orbit. At 68, 17,792 candidates reach the first extra coverage check, and none pass. At 69, in the two profiles respectively, 235,422 and 123,290 reach that check, only 501 and 505 reach the next check, and none survive that one. No enumeration of complete near-covers, no numerical solver, and no seam assumption for this first-schedule exclusion are required.

## Size 70: a bounded four-defect repair also fails

At total 70 replace the two excess units by four. The same alternating formula gives every possible column-size profile. Up to cyclic shift there are 30 first-schedule profiles that pass all four projected incidence tests. For the third schedule, there are nine after the same four projected tests and the forbidden size-3 to size-5 transitions. Those nine fail already on the two neighboring parallelogram constraints: the allowed path sets cannot close the twist.

For the first schedule retain the three additional four-killer patterns above and three exclusive eight-killer patterns, from (27,55,1), (33,50,1), (43,49,1):

    {0,1,7,34,138,160,187,228},
    {0,14,78,136,199,208,214,239},
    {0,11,38,156,170,181,208,241}.

For each starting mask compute backward reachability to the seam, before running the forward checks. The 30 profiles are all excluded in the first ten columns. This uses the actual simultaneous constraints, not a bound on the sum of their independent covering costs.

## Exact replay

The first part recomputes the needed exclusive Walsh patterns directly; the second proves the bounds in the twisted frame. It uses the exact three schedules in the linked construction.

```js
const times=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
const R=[
 [0,7,5,2,0,5,7,2,4,7,7,6,2,1,7,0,2,3,2,4,6,5,1,0],
 [0,5,0,0,4,4,4,2,3,3,1,3,2,5,5,5,7,5,5,6,6,6,0,6],
 [0,2,3,3,5,1,6,3,1,7,6,3,5,1,6,6,5,6,4,0,0,2,2,0]
];
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
function par(x){let p=0;for(;x;x&=x-1)p^=1;return p;}
const r8=(x,r)=>((x>>r)|(x<<(8-r)))&255;
const P=[1], f=[Array.from({length:256},(_,i)=>i)];
for(let i=1;i<256;i++)P.push(mul(P[i-1],18));
for(let i=1;i<56;i++)f.push(f[i-1].map(x=>r8(x,7)^(x|r8(x,1))));
function mask(w,a){let z=0;for(let i=0;i<8;i++)z|=par(mul(w,1<<i)&a)<<i;return z;}
function test(h,k,a,b,K){
 for(let j=0;j<3;j++){
  const r=(R[j][times.indexOf(k)]-R[j][times.indexOf(h)])&7, E=[];
  for(let e=0;e<255;e++){
   const x=mask(P[e],a),y=r8(mask(P[e],1),r);
   let c=0;for(let i=0;i<256;i++)c+=par((x&f[h][i])^(y&f[k][i]));
   if(c===128)E.push(e);
  }
  if(j===b){
   if(!E.some(s=>String(E.map(e=>(e-s+255)%255).sort((a,b)=>a-b))===String(K)))
    throw Error("Walsh pattern");
  }else if(E.length)throw Error("not exclusive");
 }
}
const p=[0,151,185,221],
      left=[[0,31,127,197],[0,118,149,180],[0,104,135,241]],
      right=[0,100,119,219];
test(20,49,3,0,p);test(19,30,2,2,p);
test(19,20,11,0,left[0]);test(20,29,3,0,left[1]);test(28,39,2,0,left[2]);
test(19,33,2,2,right);
const U=32767, rot=(a,s)=>((a<<s)|(a>>(15-s)))&U;
const masks=Array.from({length:16},()=>[]), wt=new Uint8Array(32768);
for(let a=0;a<=U;a++){wt[a]=a?wt[a>>1]+(a&1):0;masks[wt[a]].push(a);}
function first(a,b){const c=a|b;return (c|rot(c,1))===U;}
function both(a,b){if(!first(a,b))return false;const c=rot(a,10)|b;return (c|rot(c,4))===U;}
const A=Array.from({length:15},(_,i)=>rot((1<<4)|(1<<6)|(1<<12)|(1<<14),i));
const mark=new Set(A);
let n=0;for(let a of masks[4])for(let b of masks[4])if(both(a,b)){
 n++;if(!mark.has(a)||b!==rot(a,11))throw Error("wrong transition");
}
if(n!==15||masks[3].some(a=>masks[5].some(b=>both(a,b)||both(b,a))))
 throw Error("third-schedule transition");
let inN=0,outN=0;
for(let a of masks[5])for(let b of A){
 const u=both(a,b),v=both(rot(b,5),a);inN+=u;outN+=v;
 if(u&&v)throw Error("third-schedule seam");
}
if(inN!==165||outN!==165)throw Error("seam census");
const xy=new Map();for(let j=0;j<17;j++)for(let i=0;i<15;i++)xy.set((185*j+221*i)%255,[j,i]);
const plan=Array.from({length:17},()=>[]), cuts=[];
for(let W of [p,...left]){
 const C=W.map(x=>xy.get(x));
 for(let j=0;j<17;j++){
  const D=C.map(([a,b])=>[(j-a+17)%17,(b+(j<a?5:0))%15]);
  cuts.push(D);
  if(W!==p)plan[Math.max(...D.map(x=>x[0]))].push(D);
 }
}
function profile(s){
 const d=Array(17).fill(0);d[0]++;d[s]++;
 return d.map((_,j)=>4+d.reduce((z,_,k)=>z+(-1)**k*d[(j-k+17)%17],0)/2);
}
const possible=Array.from({length:17},(_,i)=>i).filter(s=>{
 let a=profile(s);return cuts.every(D=>D.reduce((z,[i])=>z+a[i],0)>=15);
});
if(String(possible)!=="1,3,14,16")throw Error("coarse profiles");
const cache=new Map();
function E(k,l){
 const key=16*k+l;if(!cache.has(key))cache.set(key,new Map(masks[k].map(a=>
  [a,masks[l].filter(b=>first(a,b))])));
 return cache.get(key);
}
function prefix(w,stop){
 const V=[],N=Array(stop+1).fill(0),G=w.slice(1,stop+1).map((b,j)=>E(w[j],b));
 function go(j,a){
  N[j]++;V[j]=a;
  for(let D of plan[j])if(D.reduce((z,[k,r])=>z|rot(V[k],r),0)!==U)return;
  if(j===stop)throw Error("surviving prefix");
  for(let b of G[j].get(a))go(j+1,b);
 }
 for(let a of masks[w[0]])if((w[0]!==4||G[0].get(a).length>0)&&Array.from({length:15},(_,i)=>rot(a,i)).every(b=>b>=a))go(0,a);
 return N;
}
if(String(prefix(Array(17).fill(4),7))!=="35,70,182,432,1086,2708,6910,17792"||
   String(prefix(profile(1),8))!=="201,1456,2390,5844,14442,36136,91624,235422,501"||
   String(prefix(profile(3),8))!=="201,56,196,4978,7488,19204,47930,123290,505")
 throw Error("first-schedule prefix census");

const moreL=[[0,1,7,34,138,160,187,228],
 [0,14,78,136,199,208,214,239],[0,11,38,156,170,181,208,241]];
const moreR=[[0,101,179,224],[0,185,194,225]];
test(27,55,1,0,moreL[0]);test(33,50,1,0,moreL[1]);test(43,49,1,0,moreL[2]);
test(38,39,3,2,moreR[0]);test(39,49,3,2,moreR[1]);
function legs(K,j){return K.map(x=>xy.get(x)).map(([a,b])=>[(j-a+17)%17,(b+(j<a?5:0))%15]);}
const check=[p,...left,...moreL], jobs=Array.from({length:10},()=>[]);
for(let K of check.slice(1))for(let j=0;j<17;j++){
 const D=legs(K,j),m=Math.max(...D.map(x=>x[0]));if(m<10)jobs[m].push(D);
}
const cacheR=new Map();
function ER(a,b){
 let k=16*a+b;
 if(!cacheR.has(k))cacheR.set(k,new Map(masks[a].map(x=>[x,masks[b].filter(y=>both(x,y))])));
 return cacheR.get(k);
}
function check70(w,side){
 const G=w.map((b,i)=>(side?ER:E)(w[(i+16)%17],b)), path=[];
 function go(j,a,re){
  if(side&&j===16)return true;
  if(!side){
   path[j]=a;
   for(let D of jobs[j])if(D.reduce((z,[i,r])=>z|rot(path[i],r),0)!==U)return false;
   if(j===9)return true;
  }
  for(let b of G[j+1].get(a))if(re[j+1].has(b)&&go(j+1,b,re))return true;
  return false;
 }
 for(let a of masks[w[0]])if(G[1].get(a).length&&
     Array.from({length:15},(_,i)=>rot(a,i)).every(b=>b>=a)){
  const re=Array(17);
  re[16]=new Set(masks[w[16]].filter(x=>G[0].get(rot(x,5)).includes(a)));
  for(let j=15;j>=1;j--)re[j]=new Set([...G[j+1]].filter(([,X])=>
      X.some(x=>re[j+1].has(x))).map(([x])=>x));
  if(G[1].get(a).some(x=>re[1].has(x))&&go(0,a,re))
    throw Error("surviving 70 start pattern, side "+side);
 }
}
const coarse=[ [p,...left], [p,right,...moreR] ].map(W=>W.flatMap(K=>
 Array.from({length:17},(_,j)=>legs(K,j))));
const cases=[0,0],d=Array(17).fill(0);
function descend(i,k){
 if(i<17){
  for(let j=0;j<=k;j++){d[i]=j;descend(i+1,k-j);}return;
 }
 if(k)return;
 const s=d.join("");
 if(d.some((_,i)=>d.slice(i).concat(d.slice(0,i)).join("")>s))return;
 const w=d.map((_,j)=>4+d.reduce((v,_,i)=>v+(-1)**i*d[(j-i+17)%17],0)/2);
 for(let side=0;side<=1;side++){
  if(!coarse[side].every(D=>D.reduce((s,[x])=>s+w[x],0)>=15))continue;
  if(side&&w.some((v,i)=>v===3&&w[(i+1)%17]===5||v===5&&w[(i+1)%17]===3))continue;
  cases[side]++;check70(w,side);
 }
}
descend(0,4);
if(String(cases)!=="30,9")throw Error("size-70 profile census");

```

## A 350-row upper bound for the same schedules

For each schedule keep all five lifts modulo 255 of the following exponent classes modulo 51:

    schedule 1: 1,2,3,4,6,7,9,11,12,16,17,27,30,32,35,36,39,40,41,44,45,48,49,50
    schedule 2: 1,2,7,8,13,14,15,16,19,20,24,25,27,29,30,31,34,36,37,42,45,47,49
    schedule 3: 0,3,5,8,10,11,13,15,16,18,21,23,26,28,31,33,36,38,39,41,44,46,49

There are 24+23+23=70 quotient starts, hence 350 actual rows. This improves the previous 395-row upper bound. No structural assumption about spectrum signs is used. For each normalized pairwise Walsh mode, project the killer exponents modulo 51 and check that their differences from the selected starts cover every residue. This is equivalent to covering all 255 scales because all five lifts were retained. The bank was found by iteratively adding missed quotient obligations, then exchanging two starts for one whenever all singly and doubly covered obligations allowed it. The verified bound for these fixed schedules is **212 to 350**.

The following is a continuation of the replay above (same variables in scope). It recomputes all 276·256 nonzero-output-axis normalized obligations directly. The other axis is checked independently at each time using the retained weights. Packed sign vectors avoid enumerating actual multirow boards.

```js
const keep=[
 [1,2,3,4,6,7,9,11,12,16,17,27,30,32,35,36,39,40,41,44,45,48,49,50],
 [1,2,7,8,13,14,15,16,19,20,24,25,27,29,30,31,34,36,37,42,45,47,49],
 [0,3,5,8,10,11,13,15,16,18,21,23,26,28,31,33,36,38,39,41,44,46,49]
];
const whole=(1n<<51n)-1n;
const Q=keep.map(S=>{
 const B=S.reduce((m,e)=>m|(1n<<BigInt((51-e)%51)),0n);
 return Array.from({length:51},(_,e)=>((B<<BigInt(e))|(B>>BigInt(51-e)))&whole);
});
const L=P.slice(0,255).map(w=>Uint8Array.from({length:256},(_,a)=>mask(w,a)));
const bit=Array.from({length:256},(_,a)=>par(a));
const W=times.map(h=>Uint32Array.from({length:256*8},(_,i)=>{
 const b=i>>3,j=i&7;let z=0;
 for(let x=0;x<32;x++)z|=bit[b&f[h][32*j+x]]<<x;
 return z;
}));
function pop32(x){
 x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);
 return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;
}
for(let i=0;i<times.length;i++){
 // A single-time coordinate may be treated as the normalized second
 // coordinate, so check all scalar shifts in the same quotient.
 let marginal=0n;
 for(let j=0;j<3&&marginal!==whole;j++)for(let e=0;e<255&&marginal!==whole;e++){
  const y=r8(L[e][1],R[j][i])*8;let z=0;
  for(let k=0;k<8;k++)z+=pop32(W[i][y+k]);
  if(z===128)marginal|=Q[j][e%51];
 }
 if(marginal!==whole)throw Error("350-row marginal");
 for(let j=i+1;j<times.length;j++)for(let a=0;a<256;a++){
  let hit=0n;
  for(let b=0;b<3&&hit!==whole;b++){
   const r=(R[b][j]-R[b][i])&7;
   for(let e=0;e<255&&hit!==whole;e++){
    const x=L[e][a]*8,y=r8(L[e][1],r)*8;let z=0;
    for(let k=0;k<8;k++)z+=pop32(W[i][x+k]^W[j][y+k]);
    if(z===128)hit|=Q[b][e%51];
   }
  }
  if(hit!==whole)throw Error("350-row normalized pair");
 }
}
if(5*keep.reduce((s,x)=>s+x.length,0)!==350)throw Error("bank size");
```
