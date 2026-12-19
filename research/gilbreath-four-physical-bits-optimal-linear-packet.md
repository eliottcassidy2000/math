# Gilbreath startup: four physical bits support the optimal two XOR reports

Use Cauchy's [1,179 startup discrepancies](https://github.com/eliottcassidy2000/math/blob/47aea69d7d7ddc5d6c0551e9eac7f50278305622/research/cauchy-gilbreath-five-primality-sites-two-linear-startup-reports.md) for the finite 8,192-half-gap panel: exactly eight supplied off-wall color rows, source cap 36, and any one omission from primality sites {8,14,16,17,19}. We keep the append-84 startup verifier and unchanged wheel-free bulk reset. The five physical read addresses in the previous optimal-transmission packet can be reduced to **four**, still transmitting only **two** XORs. In append/depth/mask notation take:

- A = (21,12,4), B = (22,13,2), C = (23,11,2), D = (29,13,4).
- Transmit u = A XOR B and v = A XOR C XOR D.
- No valid choice using the stated verifier touches fewer than four physical bits from rows 9–13. No four-bit two-report packet is available before append 29. This is when the addresses are available, not when the verifier must terminate.

## Fault extension

On the physical minimum of four, the exact transmission cost at required binary distance d is ceil(3d/2). A two-report separator as above sends every bad discrepancy to 01, 10 or 11. For d=2s repeat each of u, v, u XOR v s times. For d=2s+1 repeat them with multiplicities s+1,s+1,s. Thus three reports tolerate a flagged erasure, and five tolerate two flagged erasures or one wrong report, even alongside the single missing primality test. These are faults in the reports, not in the reused physical bit values.

Lower bound: every viable four-address panel contains projected discrepancies x,y,x XOR y. Any linear report is nonzero on zero or two of this triple. Requiring all three distances at least d forces 2m≥3d. This argument holds for all four-address choices in the menu, not just the exhibited packet. With more than four physical addresses we claim no distance-d lower bound here beyond the previously proved two reports at d=1.

## Replay

Use the JS in Cauchy's linked note to create the variables M and menu. Then append this code. Compress identical nonzero discrepancy columns (two equal columns can be replaced by one with their XOR coefficient on every report). A failed hit set must add a column from some missed discrepancy. Branching on just that discrepancy is exhaustive. The result counts support classes, not literal panels (different addresses can have the same column).
```js
const columns=new Map();
menu.forEach((_,j)=>{const s=M.map(m=>Number(m>>BigInt(j)&1n)).join("");if(s.includes("1")&&!columns.has(s))columns.set(s,j);});
function audit(I,M) {

const sig=I.map(i=>M.reduceRight((s,m)=>(s<<1n)|(m>>BigInt(i)&1n),0n)), U=(1n<<BigInt(M.length))-1n;
const edges=[...new Set(M.map(m=>sig.reduce((s,_,j)=>s|(m>>BigInt(I[j])&1n)<<BigInt(j),0n)))].sort((a,b)=>pc(a)-pc(b));
function pc(x){let k=0;for(;x;x&=x-1n)k++;return k}
const noTri=[];const hit=new Set(),seen=new Set(), ct=[0,0,0,0,0], good=[];
function search(T){
 if(seen.has(T))return;seen.add(T);
 let k=pc(T);const E=edges.find(e=>!(e&T));
 if(E===undefined){hit.add(T);return;}
 if(k===4)return;
 for(let a=E;a;a&=a-1n)search(T|(a&-a));
}
search(0n);
for(const h of hit){
 const J=I.map((_,i)=>i).filter(i=>(h>>BigInt(i)&1n)!==0n);ct[J.length]++;
 const P=new Set(edges.map(x=>J.reduce((z,u,i)=>z+Number(x>>BigInt(u)&1n)*(1<<i),0)));if(![...P].some(x=>[...P].some(y=>P.has(x^y))))noTri.push([J,P.size]); const A=Array(1<<J.length).fill(0n);
 for(let i=1;i<A.length;i++){const r=i&-i;A[i]=A[i^r]^sig[J[Math.log2(r)]];}
 for(let i=1;i<A.length;i++)for(let j=i+1;j<A.length;j++)if((i|j)===A.length-1&&j<(i^j)&&(A[i]|A[j])===U)good.push([J.map(j=>I[j]),i,j]);
}
return {ct,good,noTri,nodes:seen.size,edges:edges.length};
}
const result=audit([...columns.values()],M);
if(columns.size!==98 || result.ct.join()!=="0,0,0,0,1210" || result.noTri.length || result.good.length!==4)throw Error("support check");
if(result.good.some(([J])=>Math.max(...J.map(j=>menu[j][0]))!==29))throw Error("deadline");
console.log(result.good.map(([J,a,b])=>[J.map(j=>menu[j]),a,b]));
```

The physical minimum and timing are for this finite measured-input verifier. Neither claims an unconditional infinite prime-gap statement.


## Full-suffix lower bound

This distance lower bound survives later measured input. In Cauchy's find, replace the terminal filter with `live.filter(x=>x.bad&&x.d.every((v,j)=>v===data[j]))` and repeat the audit. There are 786 masks, 96 distinct nonzero columns, 1,210 covering support classes and four successful packet classes. Every covering support retains an additive triple. These are exact splices: after the common integer diagonal at append 84, every later true source can be appended unchanged. Distinct physical supports can give one compressed class, consistent with [Weil's nine literal optimal supports](https://github.com/eliottcassidy2000/math/blob/806d3311df4a867121db26fdfad735b808e6678e/research/weil-gilbreath-two-linear-reports-four-physical-bits.md).


## A fifth physical address does not improve the distance cost

All 118,464 covering five-column classes for the full startup masks still contain a projected additive triangle. The same is true of all 116,044 covering classes for the exact splices. In particular four reports cannot tolerate one arbitrary wrong report even if the packet is allowed to read five addresses. Five reports from the four-address construction still attain distance 3.

For replay, run `audit5([...columns.values()],M)` below, building columns separately for the full and splice mask families. The output field notri must be zero in each case.
```js
function audit5(I,M) {

const col=I.map(i=>M.reduceRight((s,m)=>(s<<1n)|(m>>BigInt(i)&1n),0n)), U=(1n<<BigInt(M.length))-1n;
const E=[...new Set(M.map(m=>I.reduce((s,j,i)=>s|((m>>BigInt(j)&1n)<<BigInt(i)),0n)))];
const pc=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};
E.sort((a,b)=>pc(a)-pc(b));const seen=new Set();let visits=0,notri=0;
function check(S){
 const J=[];for(let T=S;T;T&=T-1n)J.push(pos.get(T&-T));
 let B=[[0,U]];
 for(let i=0;i<J.length;i++){const c=col[J[i]], N=[];for(const [p,h] of B){let a=h&c,b=h^a;if(b)N.push([p,b]);if(a)N.push([p|(1<<i),a]);}B=N;}
 const P=B.map(x=>x[0]); let mask=0;
 for(const a of P)mask|=1<<a;
 if(P.some(x=>P.some(y=>mask&(1<<(x^y)))))return;
 notri++;

}
const pos=new Map(I.map((_,i)=>[1n<<BigInt(i),i])), A=(1n<<BigInt(I.length))-1n;
function f(S,k,C){
 if(seen.has(S))return;seen.add(S);
 if(k===5){if(C===U){visits++;return check(S);}return;}
 let edge=C===U?A^S:E.find(e=>!(e&S));
 for(let a=edge;a;a&=a-1n){const b=a&-a,r=f(S|b,k+1,C|col[pos.get(b)]);if(r)return r;}
}
const r=f(0n,0,0n);return {r:r??null,visits,notri,seen:seen.size};
}
```


## Up to six reads, including nonlinear translated-pair packets

All 5,547,735 covering six-column classes in the full append-84 model contain an additive triangle as well. Thus adding up to two reads to the four-read packet cannot improve the distance budget. At six this is claimed for the original finite startup mask family, not separately for the full-suffix splice subfamily.

The same triangle rules out nonlinear gains in the **translation-invariant pair-separation model**: take the three input words 0, x, y. Their reports must have all three mutual distances at least d since the three differences are x,y,x XOR y. Every binary coordinate contributes either zero or two to that distance sum, regardless of how the report is computed. A nonlinear classifier that is permitted to memorize the genuine transcript and is only required to separate it from bad ones is a different model.

Replay modification: in audit5 use k=6, replace the test for a triangle by a Set of the projected values (six bits no longer fit in a 32-bit membership mask), and replace its recursion by the following canonical branching. The first included address in an unhit edge owns the branch. Removing earlier addresses from the allowed set makes the enumeration duplicate-free.
```js
function g(S,k,C,R){
 if(k===6){if(C===U){visits++;check(S);}return;}
 const e=C===U?R:E.find(x=>!(x&S))&R;
 for(let a=e;a;a&=a-1n){const b=a&-a;R^=b;g(S|b,k+1,C|col[pos.get(b)],R);}
}
g(0n,0,0n,A);
if(visits!==5547735||notri!==0)throw Error("six-read audit");
```
