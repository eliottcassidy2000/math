# A four-hole octic witness with no reserved slots and 390 repair toggles

The [exact onset theorem](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) already supplies both four-hole shapes at width **1,048,576** with reserved repair banks. The [dithered in-place check](https://github.com/eliottcassidy2000/math/blob/4ad29175a0c0a7520ad5f9c0d8060ee94733d4a3/research/gilbreath-octic-1048576-dithered-in-place-repair.md) uses 486 extra suffix flips. Here is another exact witness for **(16,320)** at a=96,768: no repair positions are reserved before rounding, no suffix is used, and **390 pair slots are toggled**, once apiece. The final witness has the forced 45,070 flips. The count 390 is constructive, not a minimum. This is about frozen probes, not prime-tape realization.

## Round first; find the switch in the resulting board

Start with the unmodified [eight-slab fractional bank](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md), including every available slot in its fit. Keep cumulative rounding quotas at 32-slot boundaries, but choose the occupied slots within each group by a deterministic seeded shuffle. This retains the total rank and gives an exact binary board with no reservation or refit. Then scan that board for legal Prouhet switches in increasing grade: a positive signed position must be empty, a negative position occupied. Any slot used by a switch is excluded from every later switch. The large scaled switches reduce the defect; instead of asking a long unit gadget to occur somewhere, the last digits can be repaired by joining two already-present smaller patterns.

A grade-k switch with step list d₁,…,dₖ is the coefficient pattern of the product of (W^d−1) over its steps, translated to its start. It annihilates lower binomial moments and changes the grade-k moment by the signed product of the steps. To build a grade-(k+1) switch, find two legal opposite grade-k patterns at distance D: their union realizes the multiplied pattern with step D. For the last **two fourth-grade moves**, the existing third-grade patterns have step lists (1,3,5) and (1,2,4). Their coefficients 15 and 8 are coprime, so the two lags can solve a linear integer equation *and* be checked against the actual selected/unselected positions. The required final correction is exactly
```
15·4331 + 8·8015 = 129085.
```
The two physical supports are disjoint. The analogous two cubic moves pay −3·25−2·38=−151. In total the repair has 48 moves: one of grade one, 25 of grade two, eight of grade three and 14 of grade four. This is another use of the [joint integer moment ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-moment-curve-capacity-and-integral-support.md): here it controls actual occupied positions instead of just the linear relaxation.

The replay reconstructs the initial board from the seed and exact rational slab weights, then checks each toggle against the physical slot state. It checks all five binomial moments and independently evaluates the original two-stencil quotient through degree six. The published switch list is the certificate; repeating the search is unnecessary.

```js
// Case (16,320) at a=96768. All addresses below are pair slots.
const b=131072, h=48384, H=[0,16,320,336].map(i=>2*h+i);
const off=new Set(H.map(i=>i>>1));
const D=663467437511910276196883574407123723609039101023459400902159158476800n;
const W=[
185694815121547858337543347652380413172306015311312379816034539929600n,
-504263008969702330106146447412823502694668235892392595202264321228800n,
-3n*D/4n,-3n*D/4n,-3n*D/4n,
-143077442777215916210395567267523479875690482568522730104881676288000n,
455180181864474889389941185023867682878216097146565845535975224115200n,
-158227054294337600366797345700599122752499943304971285266365310566400n
];
const S=new Uint8Array(b);
let st=777, acc=D;
const rr=()=>((st=(Math.imul(st,1664525)+1013904223)|0)>>>0)/4294967296;
for(let j=0;j<b;j+=32){
 const ids=[];
 for(let k=j;k<j+32;k++)if(!off.has(k))ids.push(k);
 const v=acc+BigInt(ids.length)*(D+W[j>>14]),k=Number(v/(2n*D));acc=v%(2n*D);
 for(let i=0;i<k;i++){
  let t=i+Math.floor((ids.length-i)*rr()),p=ids[t];ids[t]=ids[i];S[p]=1;
 }
}
const moves = [[1,30607,[4395],1],
[2,31,[246,492],1],
[2,7,[17,34],1],
[2,25,[1,3],1],
[2,69,[1,3],1],
[2,46,[1,2],1],
[2,60,[1,2],1],
[2,65,[1,2],1],
[2,75,[1,2],1],
[2,80,[1,2],1],
[2,90,[1,2],1],
[2,111,[1,2],1],
[2,116,[1,2],1],
[2,140,[1,2],1],
[2,154,[1,2],1],
[2,162,[1,2],1],
[2,170,[1,2],1],
[2,190,[1,2],1],
[2,66522,[1,2],1],
[2,195,[1,2],1],
[2,229,[1,2],1],
[2,238,[1,2],1],
[2,269,[1,2],1],
[2,46850,[1,2],1],
[2,273,[1,2],1],
[2,337,[1,2],1],
[3,32234,[7099,14198,28396],-1],
[3,906,[459,918,1836],-1],
[3,184,[71,142,284],-1],
[3,1088,[14,28,56],-1],
[3,413,[7,14,28],-1],
[3,715,[4,8,16],-1],
[3,287,[1,3,25],-1],
[3,343,[1,2,38],-1],
[4,79678,[2693,5386,10772,21544],1],
[4,86259,[1170,2340,4680,9360],1],
[4,84691,[385,770,1540,3080],1],
[4,115627,[142,284,568,1136],1],
[4,123404,[62,124,248,496],1],
[4,89367,[39,78,156,312],1],
[4,85344,[25,50,100,200],1],
[4,130441,[14,28,56,112],1],
[4,91097,[13,26,52,104],1],
[4,92528,[10,20,40,80],1],
[4,127997,[4,8,16,32],1],
[4,1460,[1,2,4,8],1],
[4,84901,[1,3,5,4331],1],
[4,3501,[1,2,4,8015],1]];
const touched=new Set();
for(const [k,j,ds,sgn] of moves){
 let terms=[[j,sgn]];
 for(const d of ds)terms=[...terms.map(([p,v])=>[p,-v]),...terms.map(([p,v])=>[p+d,v])];
 if(ds.length!==k)throw Error("grade");
 for(const [p,v] of terms){
  if(p<0||p>=b||off.has(p)||touched.has(p)||S[p]!==Number(v<0))throw Error("unavailable toggle");
  touched.add(p); S[p]^=1;
 }
}
if(touched.size!==390)throw Error("toggle count");
function C(x,k){
 x=BigInt(x); let v=1n;
 for(let s=1n;s<=k;s++)v=v*(x+1n-s)/s;
 return v;
}
// Two independent targets: the integral Newton jet, and the original stencils.
let J=Array(5).fill(0n), R=Array(5).fill(0n);
for(let j=0;j<b;j++)if(!off.has(j))for(let k=0;k<5;k++){
 if(S[j])J[k]+=C(j,k);
 R[k]+=(S[j]?-1n:1n)*C(8*j,k);
}
if(J.join()!=="45070,3302993564,163607590496669,5760291017586509441,156472572041084217694238")throw Error("Newton jet");
const A=k=>k<0?0n:H.reduce((v,j,i)=>v+BigInt([1,-1,-1,1][i])*C(4*j,k),0n);
const L=k=>k<0?0n:H.reduce((v,j,i)=>v+BigInt((10>>i&1)*2-1)*C(4*(j^1),k),0n);
for(let k=0;k<=6;k++){
 let q=2n*A(k)+A(k-1)-L(k-1);
 for(let r=1;r<=4&&r<k;r++)q-=C(4,r)*R[k-r-1];
 if(q)throw Error("original probe quotient");
}
```

## Second witness: (32,192) with 302 unreserved toggles

The same method works for (32,192) at the same translation and width, using 34 disjoint moves touching 302 physical slots. The final subset contains 40,926 flips. The last pair of moves pays −(15·7969+8·14807)=−237991 at grade four. This second replay also verifies both the full target jet and the original probe quotient.

```js
// Case (32,192) at a=96768. All addresses below are pair slots.
const b=131072, h=48384, H=[0,32,192,224].map(i=>2*h+i);
const off=new Set(H.map(i=>i>>1));
const D=663238356278803721811604712862049617655932363194096282565120381419520n;
const W=[
224947838755738688956270753572260409346317802765213862351957391310848n,
-607473147190475973513040125644303535459356131936696442956917327790080n,
-612570489541349540021071282302338375713955959735480162093810046730240n,
-7n*D/8n,-7n*D/8n,
-218773584580572081033311819264593053988502531633997536700817251237888n,
7n*D/8n,
-198252452707186261316878328958529107352336227069453554616512261652480n
];
const S=new Uint8Array(b);
let st=9351, acc=D;
const rr=()=>((st=(Math.imul(st,1664525)+1013904223)|0)>>>0)/4294967296;
for(let j=0;j<b;j+=32){
 const ids=[];
 for(let k=j;k<j+32;k++)if(!off.has(k))ids.push(k);
 const v=acc+BigInt(ids.length)*(D+W[j>>14]),k=Number(v/(2n*D));acc=v%(2n*D);
 for(let i=0;i<k;i++){
  let t=i+Math.floor((ids.length-i)*rr()),p=ids[t];ids[t]=ids[i];S[p]=1;
 }
}
const moves = [[1,99497,[5496],1],
[2,129712,[450,900],-1],
[2,130965,[23,46],-1],
[2,367,[1,3],-1],
[2,131012,[1,3],-1],
[2,131043,[1,2],-1],
[2,130979,[1,2],-1],
[2,58162,[1,2],-1],
[2,130975,[1,2],-1],
[2,130950,[1,2],-1],
[2,130936,[1,2],-1],
[2,130931,[1,2],-1],
[2,60735,[1,2],-1],
[2,74154,[1,2],-1],
[3,40039,[6645,13290,26580],-1],
[3,128993,[232,464,928],-1],
[3,130361,[46,92,184],-1],
[3,130777,[18,36,72],-1],
[3,130711,[7,14,28],-1],
[3,128947,[4,8,16],-1],
[3,130830,[3,6,12],-1],
[3,1936,[1,3,19],-1],
[3,314,[1,2,29],-1],
[4,82337,[3063,6126,12252,24504],-1],
[4,82858,[1188,2376,4752,9504],-1],
[4,7176,[359,718,1436,2872],-1],
[4,9254,[42,84,168,336],-1],
[4,123321,[28,56,112,224],-1],
[4,125561,[22,44,88,176],-1],
[4,2839,[18,36,72,144],-1],
[4,129729,[9,18,36,72],-1],
[4,82194,[6,12,24,48],-1],
[4,86316,[1,3,5,7969],-1],
[4,115182,[1,2,4,14807],-1]];
const touched=new Set();
for(const [k,j,ds,sgn] of moves){
 let terms=[[j,sgn]];
 for(const d of ds)terms=[...terms.map(([p,v])=>[p,-v]),...terms.map(([p,v])=>[p+d,v])];
 if(ds.length!==k)throw Error("grade");
 for(const [p,v] of terms){
  if(p<0||p>=b||off.has(p)||touched.has(p)||S[p]!==Number(v<0))throw Error("unavailable toggle");
  touched.add(p); S[p]^=1;
 }
}
if(touched.size!==302)throw Error("toggle count");
function C(x,k){
 x=BigInt(x); let v=1n;
 for(let s=1n;s<=k;s++)v=v*(x+1n-s)/s;
 return v;
}
// Two independent targets: the integral Newton jet, and the original stencils.
let J=Array(5).fill(0n), R=Array(5).fill(0n);
for(let j=0;j<b;j++)if(!off.has(j))for(let k=0;k<5;k++){
 if(S[j])J[k]+=C(j,k);
 R[k]+=(S[j]?-1n:1n)*C(8*j,k);
}
if(J.join()!=="40926,3102832264,158773707619846,5682468285358998470,155532927388439999282005")throw Error("Newton jet");
const A=k=>k<0?0n:H.reduce((v,j,i)=>v+BigInt([1,-1,-1,1][i])*C(4*j,k),0n);
const L=k=>k<0?0n:H.reduce((v,j,i)=>v+BigInt((5>>i&1)*2-1)*C(4*(j^1),k),0n);
for(let k=0;k<=6;k++){
 let q=2n*A(k)+A(k-1)-L(k-1);
 for(let r=1;r<=4&&r<k;r++)q-=C(4,r)*R[k-r-1];
 if(q)throw Error("original probe quotient");
}
```
