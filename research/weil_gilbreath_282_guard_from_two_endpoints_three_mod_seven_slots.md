# The 282-gap guard needs three named mod-seven checks in a two-endpoint chart

Use actual consecutive prime labels at offsets −22 through +246 around (P_0=436273291), the right endpoint of the 282 gap. This covers the full source dependence of the depth-235 row at +213…+246. Retain only the two outer prime labels exactly, preserve the ordered residue word modulo 62, require strict increase and exclude multiples of 3 and 5. The 2,880 lifts are integer candidates, not asserted prime windows. The gap itself is not fixed.

**Exactly three named mod-seven checks suffice and are necessary** to certify the [original 30-cell return guard](https://github.com/eliottcassidy2000/math/blob/21b2dafc8fe6e33ab618a61ee18dfd10a0b3b284/research/gilbreath_282_gap_exact_local_guard_and_two_marks.md) on this local band: at raw offsets **+56, +205 and +229**. The bank is unique. Among the 19 counterexamples before the checks are imposed, each of these positions occurs as the *only* multiple-of-seven slot in at least one failing tape. Every counterexample has a multiple of seven at one or more of the three positions. The sparse bank leaves 180 lifts. It preserves not just the original guard, but the entire maximum-by-column hot-depth word. Consequently **all 6,600 minimum 30-cell profiles** from the [actual profile count](https://github.com/eliottcassidy2000/math/blob/5bfe8c31caeadbe42637ead4a298fdefcfab7ca2/research/heraclitus_gilbreath_raw_residue_guard_and_282_optimal_profile_20261215.md) remain exactly optimal on the joint family. With no exclusions mod seven, the joint columnwise cover instead costs 37.

This is not a reconstruction of the two folded marks. As a transparent stronger subfamily, excluding all multiples of seven leaves 90 lifts, 47 distinct depth-235 rows, and marked values at (+220,+224) of (2,0), (2,2), (6,4) in 59, 30 and 1 lifts, respectively. These 90 lifts still allow the raw marked gap to be 34, 158 or 282. Thus fixing the local 30-cell guard can require substantially less information than recovering its two folded marks, even when each proof must respect the same source in both parents.

## Proof and replay

Use the nondecreasing residue-lift register from the [248 two-endpoint certificate](https://github.com/eliottcassidy2000/math/blob/9c603590e57680eef0aa015554c3537077b2a9d9/research/weil_gilbreath_248_guard_from_raw_span_one_gap_bit.md). Fold every candidate until an entire local row is cold; by the absolute-difference maximum inequality, all its descendants inside the shrinking strip stay cold. Compare the resulting columnwise hot-depth word (b) with the actual one. In this fixture exactly the same 19 lifts violate the original chosen profile and exceed (b) somewhere, though these tests are different in general. A named check bank must hit every set of divisible slots in a violating tape. Deleting supersets from the 19 constraints produces precisely the three singleton supports above. This is the same singleton-witness test as in the [248 two-wheel substitution](https://github.com/eliottcassidy2000/math/blob/aa2e629f63dead6546de18e9225c3ca469726db4/research/gilbreath_248_raw_span_two_wheel_checks_replace_gap_bit.md). The [fixed-endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) distinguishes a source-consistent certificate from a product of independent folded ranges.

The profile count uses an integer height (g_j\ge b_j) at each column. The transition from (h) to (g) costs (1_{g>0}+\max(0,h-g)), including the last return to zero. Taking the same columnwise maximum leaves exactly the same admissible profiles and costs. The observed consecutive-prime band far to the right is not recovered from these local observations, and no uniform prime bound is inferred.

```js
function lift(A,M,Q,fixed=[],signprefix=0,G=null){
 const n=A.length-1,R=[A[0]],S=A.slice(2).map((x,i)=>Math.sign(x-2*A[i+1]+A[i]));
 for(let i=1;i<=n;i++) R.push(R.at(-1)+1+(A[i]-A[i-1]-1)%M);
 const K=(A[n]-R[n])/M,C=Array.from({length:n+1},()=>Array(K+1).fill(false));
 const ok=(i,x)=>Q.every(q=>x%q)&&(!fixed.includes(i-22)||x===A[i]);
 C[n][K]=true;
 for(let i=n-1;i>=0;i--)for(let k=K,s=false;k>=0;k--){s=s||C[i+1][k];C[i][k]=s&&ok(i,R[i]+M*k);}
 const T=[A[0]],out=[];
 function rec(i,k){if(i>n){out.push(T.slice());return;}
  for(let b=k;b<=K;b++)if(C[i][b]){
   const x=R[i]+M*b;
   if(i===22 && G!==null && (typeof G==='function'?!G(x-T.at(-1)):x-T.at(-1)!==G))continue;
   if((signprefix===1 || Array.isArray(signprefix)&&signprefix.includes(i-22)) && i>=2 && Math.sign(x-2*T[i-1]+T[i-2])!==S[i-2])continue;
   T.push(x);rec(i+1,b);T.pop();
  }
 }rec(1,0);return out;
}



const G=j=>j===220?1:j>=222&&j<=223?2:j>=226&&j<=228?2:j>=232&&j<=240?10:0;
function profile(T){
 const a=Int32Array.from(T),H=Array(34).fill(0),F=[];let n=a.length;
 for(let d=0;d<235;d++){--n;for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);}
 const raw=Array.from(a.slice(0,n));for(let d=0;n;d++){let hot=false;
  for(let i=0;i<n;i++)if(a[i]>4){hot=true;const j=i+213+d;H[j-213]=d+1;if(d>=G(j)&&d<=Math.max(G(j),G(j-1)))F.push([j,d,a[i]]);}
  if(!hot)break;--n;for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);
 }
 return {raw,H,F};
}
function audit(A){
 const L=lift(A,62,[3,5]), B=profile(A).H;let bad=[],hot=[],All=[];
 for(const T of L){const b=profile(T),q=T.flatMap((x,i)=>x%7===0?[i-22]:[]), ex=b.H.some((x,i)=>x>B[i]);
  if(ex)hot.push(q);if(b.F.length)bad.push(q);All.push({b,q});
 }
 return {L,All,hot,bad,B};
}
function bank(R){
 const key=[...new Set(R.flatMap(x=>x.join(",")))].map(x=>x?x.split(",").map(Number):[]);
 let Q=key.filter(x=>!key.some(y=>y.length<x.length&&y.every(z=>x.includes(z))));
 let size=Infinity,sol=new Set;
 function go(S,R){if(!R.length){if(S.length<size){size=S.length;sol.clear();}if(S.length===size)sol.add(S.slice().sort((a,b)=>a-b).join());return;}if(S.length>=size)return;
  const t=R.reduce((a,b)=>a.length<=b.length?a:b);
  for(const x of t)go([...S,x],R.filter(y=>!y.includes(x)));
 }go([],Q);
 return {size,sol:[...sol].sort(),witness:Q};
}

const p=[];for(let x=436263291;x<=436283291;x+=2){
 let q=3;while(q*q<=x&&x%q)q+=2;if(q*q>x)p.push(x);
}
const k=p.indexOf(436273291),A=p.slice(k-22,k+247);
const assert=x=>{if(!x)throw Error("replay failure");};
assert(A.length===269&&A[22]-A[21]===282);
const {L,All,hot,bad,B}=audit(A);
assert(L.length===2880&&hot.length===19&&bad.length===19);
for(const i of [hot,bad]){
 const r=bank(i);
 assert(r.size===3&&r.sol.join(";")==="56,205,229");
 assert(r.witness.map(x=>x.join()).sort().join(";")==="205;229;56");
}
const S=All.filter(x=>[56,205,229].every(j=>!x.q.includes(j)));
assert(S.length===180&&S.every(x=>!x.b.F.length&&x.b.H.every((v,i)=>v<=B[i])));
assert(B.slice(7,28).join()==="1,0,2,2,0,0,2,2,2,0,0,0,5,6,6,2,6,6,6,6,10");
const R=All.filter(x=>x.q.length===0);
assert(R.length===90&&new Set(R.map(x=>x.b.raw.join())).size===47);
const mark=R.map(x=>[x.b.raw[7],x.b.raw[11]].join());
assert(mark.filter(x=>x==="2,0").length===59&&mark.filter(x=>x==="2,2").length===30&&mark.filter(x=>x==="6,4").length===1);
const W=B.map((_,i)=>Math.max(...All.map(x=>x.b.H[i])));
function price(w){
 let S=new Map([[0,[0,1n]]]);const M=Math.max(...w);
 for(let i=0;i<=w.length;i++){
  const R=new Map;for(let g=w[i]??0;g<=(i===w.length?0:M);g++)for(const [h,[cost,n]] of S){
   const c=cost+ +(g>0)+Math.max(0,h-g),v=R.get(g);
   if(!v||v[0]>c)R.set(g,[c,n]);else if(v[0]===c)v[1]+=n;
  }S=R;
 }return S.get(0);
}
const x=price(B),y=price(W);
assert(x[0]===30&&x[1]===6600n&&y[0]===37);
```
