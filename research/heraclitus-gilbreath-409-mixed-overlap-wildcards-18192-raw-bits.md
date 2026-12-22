# Gilbreath 409: 18,192 raw bits via joint mixed omission bands

2026-12-22. Extends [Hadamard's separated forced-rank 69 omissions](https://github.com/eliottcassidy2000/math/blob/f9e81b4f8e8666ce46c563a62418e162bee898e9/research/hadamard-gilbreath-409-69-extra-raw-bit-omissions.md) and [Neményi's 18,298-bit mixed separated certificate](https://github.com/eliottcassidy2000/math/blob/47c59ad8c832dc9e1702894e72aa454379b59ab9/research/nemenyi-gilbreath-409-joint-wildcard-bands-18298-raw-bits.md). Same cutoff409, guard 779689=883^2, anchor x0=3, cap x74999<=951221. We weaken the raw label constraints, not merely shorten their representation.

**Verified new finite certificate:** 202 non-skip wildcard bits from Neményi and 158 forced-rank wildcard bits, all simultaneously omitted. Exactly **18,192** named mod-four rank labels remain, vs 18,552 for preserving the original fiber and 18,298 in the previous weakened chart. The full compatible-prefix count grows from 2,986 digits to **3,066 digits**, leading 36929050313183652565; about 1.13555e80 times the original. The exact mixed count equals the count with only the 202 non-skip omissions multiplied by 2^158. This is a sharply specified upper bound on raw-read cost, not an optimum claim or preservation of every old prefix constraint.

**Literal certificate:** [rank masks, retained values, and all proof groups](https://github.com/eliottcassidy2000/math/blob/77b8b9927c3363d1029e8af93c210fb72bdce41f/research/data/heraclitus-gilbreath-409-combined-mixed-wildcards-18192.json).

## Forced-rank groups, not independent individual omissions

Start from Hadamard's 1,453 eligible forced sites (three successive original forced ranks, two neighboring greedy-step invariance conditions). Retain precisely those with two candidate values and no extra necessary bit at either neighboring rank. Recomputed eligible count **198**. Group these 198 into connected rank clusters with successive gaps <122; 109 components with sizes {1:58,2:27,3:16,4:6,6:1,8:1}. Within each, choose the earliest available sites at separation >=3, so the nearest prescribed neighbors remain fixed. Jointly stream ALL wildcard assignments across each resulting local component, including every affected 122-position window.

104 components pass, 5 budget-stopped components were NOT accepted. No completed component failed. This certifies 158 actual forced-rank omissions, all chosen and stored in the JSON. The attempted scan (per-group limit 500,000) evaluated 10,764,198 legal transitions; the passing groups used 8,085,587, peak 37,515 states. This first pass used the FULL integer right diagonal as key, not an approximate parity closure. It generalizes the separated 69-site construction: every occurrence of a shared window is checked jointly, even when several omissions affect the same apex. No individual passing test is silently composed with an overlapping one.

## Mix the two mechanisms, including overlapping groups

Neményi's 202 non-skip omissions leave E/L unchanged individually and jointly. Our 158 forced ones expand only the corresponding ranks (usually the nearest neighbors remain fixed as proven above). Independently recompute the global forward and backward greedy envelopes after clearing the union: exactly 158 ranks change, NONE outside the forced set, and no previously dispensable neighboring bit becomes necessary. Recompute the entire indispensable mask, omitting the 360 now weakened positions: exactly 18,192 remain. Reconstruct the whole weakened E/L from that mask ALONE and compare every rank; equality exact.

Group the union of all 360 omissions into connected components with successive gaps <122. There are 135 components; smallest inter-component gap 123, largest group size 19. Fourteen groups mix non-skip and forced omissions and contain 25 of the forced sites. For every such group test ALL jointly compatible sequences using the widened greedy interval for each forced site, the unchanged E/L for others, and both labels at every wildcard site. Every mixed group passes: 1,565,236 transitions and 176,556,487 fold coordinates; peak 22,480. Use the deterministic actual earliest path as suffix reference (parity shelf alone would not be correct when labels vary); when the newly computed coordinate agrees with the new reference and the old difference prefix has ended, recurrence forces the remaining suffix. The representation is injective on actual right diagonals within each rank, including when a wildcard flips the raw gap parity.

Pure groups are contained in the individually recorded passing forced groups or the previously verified non-skip groups; removal of other wildcard options can only shrink the local fiber. Every mixed group was verified separately. A length-122 window intersects at most one union group. A window hitting none has its old labels and original envelopes, so passes the established baseline seed. The first 120 ranks are untouched. This proves the entire weaker seed. Critically, this combines **overlapping groups of different types**; merely taking the separated subset of the 158 forced sites would have retained only 135 of them and required 18,215 bits instead.

Raw-prefix count really does factor by 2^158: the immediate forced neighbors of each new forced rank remain fixed even in the combined widened envelope. The exact two alternatives are then independent in the ordered word, although their difference cones overlap (which is why the joint safety replays were needed). A separate whole-prefix BigInt DP verified the exact factor over the non-skip-only count. This is a raw ordered-word factorization, NOT a factorization of the nonlinear apex computation.

## Replay

The linked JSON stores the exact set of all groups (a type mark for each rank), the physical mask, and packed parity values. For a full self-contained replay, use the following script with the JSON file path. It generates the auxiliary baseline via sieve, verifies the two omission mechanisms and literal mask, exact E/L equality, and checks all 135 local groups using one uniform full-reference-suffix routine. The recorded discovery runs used the full-vector forced checks and then the 14 mixed checks; this combined verifier uses equivalent lossless keys throughout.

```js
// Universal weak-seed certificate under 69 additional named-bit omissions.
// Replays a strictly larger fiber than the preservation-minimal 409+square chart.
const M=951221,K=74999,cut=409,guard=883**2,D=120;
const f=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[],c=[];for(let x=3;x<=M;x+=2){if(!f[x])p.push(x);if((!f[x]||f[x]>cut)&&x!==guard)c.push(x)}
let E=new Int32Array(K+1),L=new Int32Array(K+1);
for(let i=1,j=0;i<=K;i++){do j++;while((c[j]^p[i])&2);E[i]=j}
let j=c.length-1;while((c[j]^p[K])&2)j--;L[K]=j;
for(let i=K-1;i>=0;i--){do j--;while((c[j]^p[i])&2);L[i]=j}
let eligible=[],all=0;
for(let i=122;i<K;i++){
 const lo=E[i-1]+1,hi=L[i+1]-1;let wrong=false;for(let z=lo;z<=hi;z++)if((c[z]^p[i])&2){wrong=true;break}if(!wrong)continue;all++;
 if(E[i-1]!==L[i-1]||E[i+1]!==L[i+1]||E[i]!==L[i])continue;
 let a=lo;do a++;while((c[a]^p[i+1])&2);let b=hi;do b--;while((c[b]^p[i-1])&2);
 if(a!==E[i+1]||b!==L[i-1])continue;
 eligible.push({i,lo,hi,l:i-121,h:Math.min(K,i+121)});
}
function mixedCheck(G,budget=1000000){
let l=G[0].i-121,h=Math.min(K,G.at(-1).i+121),chosen=new Map(G.map(t=>[t.i,t.type])),states=[],count=0,peak=0,merges=0,steps=0,ref=new Uint16Array(121),nr=new Uint16Array(121),scratch=new Uint16Array(121);
for(let j=E[l];j<=L[l];j++)if(!((c[j]^p[l])&2))states.push({j,v:""});peak=states.length;
for(let i=l+1;i<=h;i++){let m=new Map(),next=[],len=Math.min(i-l,121),t=chosen.get(i),lo=t==="forced"?E[i-1]+1:E[i],hi=t==="forced"?L[i+1]-1:L[i];nr[0]=(c[E[i]]-c[E[i-1]])/2;for(let r=1;r<len;r++)nr[r]=Math.abs(nr[r-1]-ref[r-1]);for(let st of states)for(let j=Math.max(st.j+1,lo);j<=hi;j++)if(t||!((c[j]^p[i])&2)){count++;let u=(c[j]-c[st.j])/2;if(u>65535||u<0)throw Error("overflow");scratch[0]=u;let last=u===nr[0]?0:1;steps++;
for(let r=1;r<len;r++){if(r-1>=st.v.length&&u===nr[r-1]){u=nr[len-1];break}u=Math.abs(u-(r-1<st.v.length?st.v.charCodeAt(r-1):ref[r-1]));scratch[r]=u;if(u!==nr[r])last=r+1;steps++}
if(len===121&&u>1)return{pass:false,i,apex:u,count,peak,merges,steps};let v=String.fromCharCode(...scratch.subarray(0,last)),key=j+"|"+v;if(m.has(key)){merges++;continue}m.set(key,next.length);next.push({j,v});
}if(!next.length)throw Error("empty");states=next;peak=Math.max(peak,next.length);[ref,nr]=[nr,ref];if(count>budget)return{pass:null,i,count,peak,merges,steps};}
return {pass:true,count,peak,merges,steps}
}

const fs=require("fs"),cert=JSON.parse(fs.readFileSync(process.argv[2],"utf8")),force=new Set(cert.forcedOmissions),wild=new Set(cert.nonSkipOmissions),S=new Set([...force,...wild]);
if(force.size!==158||wild.size!==202||S.size!==360)throw Error("sets");
for(let i of force){let t=eligible.find(t=>t.i===i);if(!t||t.hi-t.lo!==1)throw Error("forced site")}
for(let i of wild)if(E[i]!==E[i-1]+1||L[i]!==L[i+1]-1)throw Error("non-skip site");
let A=new Int32Array(K+1),B=new Int32Array(K+1);for(let i=1,j=0;i<=K;i++){do j++;while(!S.has(i)&&((c[j]^p[i])&2));A[i]=j}let j2=c.length-1;while(!S.has(K)&&((c[j2]^p[K])&2))j2--;B[K]=j2;for(let i=K-1;i>=0;i--){do j2--;while(!S.has(i)&&((c[j2]^p[i])&2));B[i]=j2}
function needed(E,L,i){let lo=E[i-1]+1,hi=i===K?c.length-1:L[i+1]-1;for(let z=lo;z<=hi;z++)if((c[z]^p[i])&2)return true;return false}
let orig=[],keep=[];for(let i=1;i<=K;i++){if(force.has(i)){if(A[i]!==E[i-1]+1||B[i]!==L[i+1]-1)throw Error("forced envelope")}else if(A[i]!==E[i]||B[i]!==L[i])throw Error("envelope");if(needed(E,L,i))orig.push(i);if(!S.has(i)&&needed(A,B,i))keep.push(i)}
let origSet=new Set(orig),keepSet=new Set(keep);if(keep.some(i=>!origSet.has(i))||orig.length!==18552||keep.length!==18192)throw Error("mask count");
const mask=Buffer.from(cert.rankMaskHex,"hex"),bits=Buffer.from(cert.parityValuesHex,"hex");let z=0;for(let i=1;i<=K;i++){let k=(mask[i>>3]>>(i&7))&1;if(k!==+keepSet.has(i))throw Error("literal mask");if(k){if(((bits[z>>3]>>(z&7))&1)!==((p[i]>>1)&1))throw Error("literal label");z++}}
let E2=new Int32Array(K+1),L2=new Int32Array(K+1);for(let i=1,k=0;i<=K;i++){do k++;while(keepSet.has(i)&&((c[k]^p[i])&2));E2[i]=k}let k=c.length-1;while(keepSet.has(K)&&((c[k]^p[K])&2))k--;L2[K]=k;for(let i=K-1;i>=0;i--){do k--;while(keepSet.has(i)&&((c[k]^p[i])&2));L2[i]=k}for(let i=0;i<=K;i++)if(E2[i]!==A[i]||L2[i]!==B[i])throw Error("literal envelope");
let seen=new Set(),prev=-999,work=0,peak=0;for(let G of cert.proofGroups){if(G[0].i-prev<122)throw Error("spacing");prev=G.at(-1).i;for(let t of G){if(seen.has(t.i)||!(t.type==="forced"?force.has(t.i):t.type==="wild"&&wild.has(t.i)))throw Error("group marks");seen.add(t.i)}let r=mixedCheck(G,1000000);if(!r.pass)throw Error("group incomplete "+G[0].i);work+=r.count;peak=Math.max(peak,r.peak)}if(seen.size!==360)throw Error("coverage");
function count(mask,E,L){let prev=[[0,1n]];for(let i=1;i<=K;i++){let next=[],v=0n,k=0;for(let j=E[i];j<=L[i];j++)if(!mask.has(i)||!((c[j]^p[i])&2)){while(k<prev.length&&prev[k][0]<j){v+=prev[k][1];k++}if(v)next.push([j,v])}prev=next}return prev.reduce((s,a)=>s+a[1],0n)}
let oldN=count(origSet,E,L),wildN=count(new Set(orig.filter(i=>!wild.has(i))),E,L),newN=count(keepSet,A,B);if(newN!==wildN*2n**158n)throw Error("count");
console.log({work,peak,retained:keep.length,oldDigits:String(oldN).length,newDigits:String(newN).length,leading:String(newN).slice(0,20)});
```

## Three new archive bridges
- [S197 parity-context wildcard audit](https://github.com/eliottcassidy2000/math/commit/4a5a78fd51c89c8bf7feaae137a899c922940bb4) distinguishes all allowed contexts from a few substituted fixtures. Here every local wildcard group's physical states are exhausted before its label is dropped.
- [Mixed Fermat rung25 explicit 401-slot omission](https://github.com/eliottcassidy2000/math/commit/a1388809b3134e1ccb314ed1cce314af5e70c444) allows jointly interleaved short deletion packets and verifies the complete named edge-distance bank; the analogous gain here is jointly certifying a larger omission packet rather than summing individual safe claims. No Fermat-prime conclusion transfers.
- [Exact simultaneous normalized dyadic gauge degree](https://github.com/eliottcassidy2000/math/commit/19a353d4a6791878f8aa5e8a53bcd3a5041ce2ed) separates independent binary choices from coherent repairs of a family. Here the 2^158 count is a literal Cartesian ordered-fiber factor but coherent mixed-cone safety is verified independently; no arithmetic gauge realization is inferred.

No infinite renewal or absolute minimum label set claimed. The separate distant diagonal transport hypothesis is not automatically preserved by modifying its raw tape.
