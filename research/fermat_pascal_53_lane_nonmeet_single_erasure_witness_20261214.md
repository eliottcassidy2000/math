# A non-meet-closed 53-lane fixed extension survives one erasure

The existing [54-lane meet-closed witness](https://github.com/eliottcassidy2000/math/blob/03e506900366b8f642f25e9299bdf5b454d0729d/research/fermat_pascal_paired_erasure_extension_51_to_54_20261214.md) is [locally minimal among meet-closed repairs](https://github.com/eliottcassidy2000/math/blob/a4128672ce5256963cba108f21f3b9f60a4466ce/research/hardy_gilbreath_pascal_54_lane_fixed_extension_local_53_obstruction_20261214.md). Drop that restriction: **remove 376, 378, 121 and add 90, 94**. The new layout keeps all of the original 35, has 53 distinct raw reads, and guarantees 41 paid outputs intact and at least 35 under one erasure. More precisely the erasure census is 35 (7 losses), 37 (11), 39 (25), 40 (1), and 41 (9). Its missing pairwise meets are 24,26,88,92. This narrows the fixed-extension bracket to **51–53** lanes, or 816–848 raw bits, not the generic redesign or adaptive-repair bracket.

## Why the verifier handles broken closure

Keep the old meet-closed 54-lane chart only as a coordinate system. Its fibers partition the 512 Pascal outputs. For each possible assignment to the deleted old reads, and to the erased report if it was an old read, restricted zeta inversion fixes the old fiber parities. The stable part of each possible new answer is the sum of the parity vector against a chosen representative in each fiber. After subtracting it, each site in that fiber has a relative two-bit signature. The new read residual is the XOR of the selected signatures.

A fiber with even parity can contribute zero at cost zero, or a pair difference at cost two. Any even choice can be shortened to use each of its four signatures no more than once; four distinct signatures XOR to zero. In an odd fiber, either one site suffices for a signature, or the missing signature needs three distinct types (two extra payments). Thus min-plus XOR convolution over four states takes the exact minimum over all the unseen outputs; when there is only one surviving new read, the analogous test has two states. For the two-bit verifier below, 0 and 2 added payments are tracked explicitly. If neither reaches the target, the exact cost is 4: the two new rows are independent on the old kernel, so two basis pair moves always suffice.

The search found no solution after any single deletion or after any two deletions and one new lane; the latter family has 171·458=78,318 distinct candidates (not imposing meet closure). On three deletions and two new reads, discard a deletion triple if some old loss yields an allowed old fiber vector of weight below 31: the two new reads can add at most four. If that weight is 31 and either new lane splits an odd old fiber, the gain is at most two: use the corresponding odd-bucket swap as a free basis direction and pay for only the other direction. This filter does not require the two measured bits individually to differ from their baseline. Then test the remaining two-read candidates exactly over every old-erasure scenario. There is one passing pair in this local search, the one above. The final verifier separately tests the two new-read erasures too. This is a certificate at one true prime prefix, not an all-depth Gilbreath argument.

## Exact witness verifier

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const S=40,T=208,Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;

const sub=(a,b)=>(a&b)===a;

const ext=[360,232,8,10,72,297,9,73,105,361,76,108,362,376,378,74,78,236,121],J=Q.concat(ext).sort((a,b)=>a-b),idx=new Map(J.map((j,i)=>[j,i])),set=new Set(J);
const [lo,hi]=[0,1];
function mask(arr){let a=0,b=0;for(const i of arr){if(i<32)a|=1<<i;else b|=1<<(i-32);}return [a,b];}
function pc(x){x>>>=0;x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
const weight=(a,b)=>pc(a)+pc(b);
const xor=([a,b],[c,d])=>[a^c,b^d];
function inv(e=-1){const r=[];for(let i=0;i<J.length;i++){let z=e===-1?lane[J[i]]:+(i===e);for(const j of r)if(sub(J[j],J[i]))z^=1;if(z)r.push(i);}return mask(r);}
const W=inv(), C=J.map((_,i)=>inv(i)), fb=J.map(()=>[]);
for(let x=0;x<L;x++){const m=J.filter(q=>sub(x,q)).reduce((a,b)=>a&b);fb[idx.get(m)].push(x);}
const avail=Array.from({length:L},(_,i)=>i).filter(x=>!set.has(x));
const bank=avail.map(v=>({v,cent:mask(fb.flatMap((B,i)=>sub(B[0],v)?[i]:[])),split:mask(fb.flatMap((B,i)=>B.some(x=>sub(x,v)!==sub(B[0],v))?[i]:[]))}));
const pcMod=(a,b)=>(pc(a)+pc(b))&1;
function extra([a,b],{v,cent:[ca,cb],split:[sa,sb]}){
 if((a&sa)||(b&sb))return 0;
 return (pcMod(a&ca,b&cb)^lane[v])*2;
}
function states(D){
 let S=[W];for(const e of D){const c=C[idx.get(e)];S=S.concat(S.map(m=>xor(m,c)));}return S;
}
function failset(D,th=35,old=Q){
 const Z=states(D),fail=new Map;
 for(const q of old){const c=C[idx.get(q)];
  for(const u of Z.concat(Z.map(m=>xor(m,c))))if(weight(...u)<th)fail.set(u.map(z=>z>>>0).join(),u);
 }return [...fail.values()];
}

function currentSig(B,v,u){let t=0;for(const x of B)t|=1<<(+(sub(x,v))+2*+(sub(x,u)));return t;}
const sig=(a,b)=>fb.map(B=>currentSig(B,a,b));
function exact2([a,b],V,U,sig){
 const [ca,cb]=V.cent,[da,db]=U.cent;
 const target=(pcMod(a&ca,b&cb)^V.vv)+2*(pcMod(a&da,b&db)^U.vv);
 if(!target)return 0;
 let e=1; // offsets attainable at zero added weight
 let can=0; // offsets attainable at two added weight
 for(let i=0;i<J.length;i++){
  const m=sig[i];if((m&(m-1))===0)continue;
  const odd=i<32?(a>>>i)&1:(b>>>(i-32))&1;
  const c=(V.cent[i>=32?1:0]>>>(i%32)&1)+2*(U.cent[i>=32?1:0]>>>(i%32)&1);
  let zero=0,two=0;
  if(odd){
   for(let h=0;h<4;h++)if(m>>h&1)zero|=1<<(h^c);
   for(let h=0;h<4;h++)if((m&15)===(15^(1<<h)))two|=1<<(h^c);
  }else{zero=1;for(let h=0;h<4;h++)if(m>>h&1)for(let j=h+1;j<4;j++)if(m>>j&1)two|=1<<(h^j);}
  let v=0,u=0;
  for(let h=0;h<4;h++)for(let j=0;j<4;j++){
   if((e>>h&1)&&(zero>>j&1))v|=1<<(h^j);
   if(((e>>h&1)&&(two>>j&1))||((can>>h&1)&&(zero>>j&1)))u|=1<<(h^j);
  }
  e=v;can=u;if(e>>target&1)return 0;
 }
 return (can>>target&1)?2:4;
}

for(const v of bank)v.vv=lane[v.v];
const D=[376,378,121], [V,U]=[90,94].map(v=>bank.find(x=>x.v===v)), g=sig(V.v,U.v),Z=states(D);
const R=J.filter(x=>!D.includes(x)).concat([90,94]),rs=new Set(R);
const erased=R.map(q=>{
 if(q===90||q===94)return [q,Math.min(...Z.map(z=>weight(...z)+extra(z,q===90?U:V)))];
 const c=C[idx.get(q)],ys=Z.concat(Z.map(z=>xor(z,c)));
 return [q,Math.min(...ys.map(z=>weight(...z)+exact2(z,V,U,g)))];
});
let wm=Math.min(...erased.map(x=>x[1]));
if(R.length!==53||rs.size!==53||wm!==35||R.every(x=>R.every(y=>rs.has(x&y))))throw Error("fixture");
console.log({wm,full:Math.min(...Z.map(z=>weight(...z)+exact2(z,V,U,g))),hist:erased.reduce((r,[_,v])=>(r[v]=(r[v]||0)+1,r),{}),oldWorst:erased.filter(x=>Q.includes(x[0])&&x[1]===35),closureDefect:R.flatMap(x=>R.filter(y=>!rs.has(x&y)).map(y=>x&y)).filter((v,i,l)=>l.indexOf(v)===i).sort((a,b)=>a-b)});
```

## Local search replay

Use the verifier definitions above through `exact2`, then run these loops. The one-replacement census has best floor 33; the two-replacement search retains 319,465 pairs after the cheap filter. When seeking floor 35 the scan need only check old calibrated erasures: every new-report erasure leaves the unchanged 35-lane certificate available.

```js
let worst1=0,one=[],pstats={minImpossible:0,near:0,success:0,best:0},best=[];
for(const e of ext){const v=Math.min(...failset([e]).map(x=>weight(...x)),35);worst1=Math.max(worst1,v);one.push(v);}
for(let i=0;i<ext.length;i++)for(let j=i+1;j<ext.length;j++){
 const d=[ext[i],ext[j]], F=failset(d,35),m=Math.min(...F.map(x=>weight(...x)),35);
 if(m<=32)pstats.minImpossible++;else pstats.near++;
 for(const v of bank){
    let g=35;
    for(const f of F){g=Math.min(g,weight(...f)+extra(f,v));if(g<pstats.best)break;}
    if(g>pstats.best){pstats.best=g;best=[d,v.v];}
    if(g>=35)pstats.success++;
 }
}
console.log({worst1,one,pstats,best,checks:ext.length,novel:avail.length});
const near=[];let far=0;
for(let i=0;i<ext.length;i++)for(let j=i+1;j<ext.length;j++)for(let k=j+1;k<ext.length;k++){
 const D=[ext[i],ext[j],ext[k]],F=failset(D).sort((x,y)=>weight(...x)-weight(...y)),m=Math.min(...F.map(x=>weight(...x)),35);
 if(m>=31)near.push([D,F]);else far++;
}

let kept=0,tests=0,sols=[];
for(const v of bank)v.vv=lane[v.v];
for(const [D,F] of near){
 let K=bank;
 for(const f of F){if(weight(...f)>31)break;if(weight(...f)!==31)throw Error("ordering");K=K.filter(W=>!((f[0]&W.split[0])||(f[1]&W.split[1])));}
 for(let i=0;i<K.length;i++)for(let j=i+1;j<K.length;j++){
   kept++;const V=K[i],U=K[j],g=sig(V.v,U.v);
   if(F.every(f=>{tests++;return weight(...f)+exact2(f,V,U,g)>=35;})){sols.push([D,V.v,U.v]);console.log(sols.at(-1));}
 }
}
console.log({far,near:near.length,kept,tests,sols});
```

## 52-lane local obstruction, with arbitrary meet defects

There is **no** 52-lane solution keeping the original 35 and introducing at most two addresses outside the 54-lane scaffold. Zero new addresses is ruled out by the single-deletion obstruction, since adding back one deleted lane cannot make the guarantee worse. One new address is ruled out by the two-delete/one-add obstruction, by the same monotonicity. For two new addresses, enumerate every four-element deletion from the original 19 extras. Of the 3,876 deletions, 3,750 have a compatible old-erasure fiber choice of weight at most 29 and fail before inspecting new lanes. The odd-fiber filter leaves only 841 two-lane candidates over the remaining 126 deletion sets. The exact check uses 3,538 fiber assignments and rejects all of them. A 52-lane solution must introduce at least three addresses outside this 54, or drop some of the original 35. The conclusion is local: 51–53 remains the global fixed-extension bracket.

To reproduce from the local-search code above, replace the triple loop by the quadruple loop (add `for(let l=k+1;l<ext.length;l++)` and include `ext[l]` in D). No other change is needed.
