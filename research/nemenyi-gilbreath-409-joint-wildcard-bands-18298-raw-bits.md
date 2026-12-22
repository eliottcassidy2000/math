# Gilbreath: jointly safe wildcard bands weaken the 409 prefix by 254 further named reads

2026-12-22. Extends the [18,552-bit exact-fiber minimum](https://github.com/eliottcassidy2000/math/blob/fa791209ca6281871eb575ff68dc29fa03ec2b2c/research/nemenyi-gilbreath-431-all-singletons-and-minimal-prefix-bit-certificate.md) and the sharp 409 singleton wheel. Now preserve only the binary seed property, not the old set of compatible words. In contrast to [Hadamard's independent single-rank omissions](https://github.com/eliottcassidy2000/math/blob/f9e81b4f8e8666ce46c563a62418e162bee898e9/research/hadamard-gilbreath-409-69-extra-raw-bit-omissions.md), allow closely spaced omitted labels *jointly* in each local group and check their full joint effect.

**Theorems (finite).** On cutoff409, guard883^2, anchor3 and ceiling951221:
- 202 originally indispensable rank bits can be dropped jointly in 50 groups (each up to14 ranks, span at most89, separation between groups at least138). All E/L envelopes remain exactly unchanged. The resulting 18,350-bit transcript allows a prefix family of 3,019 decimal digits, about 3.1079*10^32 times larger than the original. Count is from exact BigInt DP, ratio shown rounded.
- Combine with 52 of Hadamard's separated forced-rank omissions (disjoint from every new group's affected windows). **18,298 remaining named bits** suffice. Exact prefix count has 3,034 decimal digits, leading 45518568842203665118, and is about 1.39968*10^48 times the original. Only the 52 forced positions change E/L. No neighboring previously dispensable reads are reinstated.

[First-stage literal relaxed certificate](https://github.com/eliottcassidy2000/math/blob/fa9046504980fb0e359557227b95a1e59a5f42ca/research/data/nemenyi-gilbreath-409-square-guard-relaxed-parity-blocks.json) · [Combined literal certificate](https://github.com/eliottcassidy2000/math/blob/88fb46f6df480cf00ef9bde4f61de6fdec6cf78e/research/data/nemenyi-gilbreath-409-square-guard-combined-relaxed-parity.json). The rank mask and block proof metadata are explicitly retained; these are raw label-read counts, not total compressed storage claims or global minima.

## 1. Exact condition preserving all extremal indices under further omissions
Let E,L be the original greedy bounds with the cap, labels and guarded candidate list. An indispensable rank i is eligible for this new construction if
```
E_i=E_(i-1)+1,  L_i=L_(i+1)-1.
```
The rank label then caused no skip in either directional greedy scan, so wildcarding ANY subset of these eligible ranks preserves every E,L exactly by induction. There are 3,086 eligible indispensable bits in the 409-square chart. This condition is different from eligibility for Hadamard's single forced-rank modification, which can change the bounds at the omitted rank itself.

For an eligible group G, test all local compatible words on the rank interval [min(G)-121,max(G)+121] clipped to the seed (using E/L and retained labels, allowing both labels at every rank in G). Every local word can extend with greedy prefix and suffix, since the global E/L is unchanged. Every depth120 apex that could have been changed by G reads a 122-address window contained in this local test interval. Stream the words using exact endpoint and right diagonal, retaining the original earliest path as a reference suffix: once a fold agrees with the new reference past the previous mismatch prefix, every subsequent coordinate agrees. This is valid even though the raw parity tape now varies across the wildcard group; the shared-*parity* compression alone would not be valid.

If two groups have separation >=122 between their last and first ranks, no depth120 apex window can meet both. Therefore each window in a combined chart sees at most one certified group. Windows meeting none remain in the baseline fiber by E/L grafting. All local safety statements glue without an assumption that the raw-prefix counts factor. The first 120 ranks are unchanged, so their leading boundary also remains safe.

## 2. Exact search and verification
Restrict the initial search to eligible ranks <=42000. Split rank space into a 90-rank active patch followed by a 122-rank gap (period212); the literal offset141 maximizes the chosen candidate count in this restricted scan. There are 299 proposed omissions in 58 groups. Test each entire group at once with a 200,000-transition budget. 50 groups succeed (202 labels), none of the completed tests fails, and eight stopped groups are KEPT (97 labels). This used 3,465,046 attempted transitions including incomplete proposals, peak178,250. Then reconstruct the weakened data from the actual compact JSON, independently verify the same E/L and the recovered baseline label word, and rerun exactly the 50 successful groups: **1,552,576** transitions, peak9,424, all pass. The selected group list in JSON is the proof atlas, not an extrapolated periodic pattern of safe omissions.

The actual weakest sufficient label mask now has a property-dependent extra omission set beyond the exact fiber-preservation minimum. We made no exhaustive search for all removable labels or optimal group width.

## 3. Combine the two different omission mechanisms
Of Hadamard's 69 published forced-rank omissions, 52 are at distance >121 from all our group members (and from their convex rank hulls). They are listed in the combined JSON. His local theorem ensures bounds change only at each such forced rank, no neighboring extra bits are required, and the two candidate choices are independent when separated. Our groups preserve the whole baseline E/L; thus no extra alternatives occur within a window testing a Hadamard site, nor within a window testing one of our groups. A window meeting neither sees the baseline chart. This composes both finite safety results exactly.

I reconstructed the combined E/L from the original minimal bit certificate after clearing all254 positions. Precisely the named 52 forced ranks changed bounds, as predicted; all 202 non-skip omissions leave bounds untouched. The exact global count was recomputed and agrees with the group-only count times 2^52. The combined chart has 3,034-digit prefix count. This tests the arithmetic independence rather than just assuming multiplication.

## 4. Raw-data interpretation
The final mask is the 409-square baseline mask minus 254 positions, and the value bits at retained ranks are unchanged. The guard and the explicit cap are unchanged. For the first-stage proof, the baseline full word is recoverable as the candidate labels of the earliest E path even when the omitted bits are not asserted as physical constraints. Reconstructing it from the weakened data was checked to recover the original 18,552-bit baseline fiber. The combined chart instead uses the two-branch local substitutions at the forced sites, retaining the baseline proof as an auxiliary certificate. Dropped labels are never imposed on the physical prefix. The separate distant diagonal-transport hypothesis is not included in this compressed prefix claim.

## Three archive bridges
- [Two-prime disjoint Gilbreath cones obstruction](https://github.com/eliottcassidy2000/math/commit/ec14ffb7c7dca5a0da1f2b9d5c5f01c702db936f) identifies literal overlap of input footprints as the stumbling block to disjoint cone covers. Here we separate only the *wildcard groups*, not all cones; overlapping input modifications within one group are jointly tested.
- [June LRC exact window-subtraction partition](https://github.com/eliottcassidy2000/math/commit/300a482b41e98495e7587481ed9613b45293ed05) distinguishes true cross-vanishing under separation from arbitrary inclusion-exclusion. Here separation proves that the other groups do not affect a window's raw inputs.
- [Consecutive missing clique-count block reconstruction](https://github.com/eliottcassidy2000/math/commit/76471bed9d26165158b72c71dd58f320e5ebe5cb) retains a whole marked block rather than assuming independent single-cut recovery. Here up to14 nearby labels are weakened jointly and the full local nonlinear diagonal is verified.

## Runnable first-stage verifier
Run the following with Node against the first-stage relaxed certificate JSON. It independently checks recovered baseline mask, fixed E/L, combination spacing and every local block. For the combined chart add the published Hadamard 52 forced-rank proof with the separation and bound-change checks above.

~~~js
function readRelaxed(cert){
 const M=cert.candidateUpperCap,K=cert.halfGapCount,D=cert.requiredDepth,cut=cert.cutoff,drop=cert.excludedComposite;
 const mask=Uint8Array.from(cert.rankMaskHex.match(/../g),x=>parseInt(x,16)),bits=Uint8Array.from(cert.parityValuesHex.match(/../g),x=>parseInt(x,16));
 let label=new Int8Array(K+1).fill(-1),cnt=0;label[0]=(cert.anchor>>1)&1;for(let i=1;i<=K;i++)if(mask[i>>3]>>(i&7)&1){label[i]=bits[cnt>>3]>>(cnt&7)&1;cnt++}if(cnt!==cert.retainedParityBits)throw Error("mask");
 let f=new Uint8Array(M+1);for(let q=3;q<=cut;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)f[x]=1;
 let c=[];for(let x=3;x<=M;x+=2)if(!f[x]&&x!==drop)c.push(x);if(c[0]!==cert.anchor)throw Error("anchor");
 let E=new Int32Array(K+2),L=new Int32Array(K+2),one=new Int32Array(c.length+1);for(let j=0;j<c.length;j++)one[j+1]=one[j]+((c[j]>>1)&1);
 for(let i=1,j=0;i<=K;i++){do{j++}while(j<c.length&&label[i]>=0&&((c[j]>>1)&1)!==label[i]);if(j>=c.length)throw Error("E");E[i]=j}
 for(let i=K,j=L[K+1]=c.length;i>=0;i--){do{j--}while(j>=0&&label[i]>=0&&((c[j]>>1)&1)!==label[i]);if(j<0)throw Error("L");L[i]=j}
 for(let i=1;i<=K;i++)if(label[i]<0)label[i]=(c[E[i]]>>1)&1; for(let i=1,j=0;i<=K;i++){do{j++}while(((c[j]>>1)&1)!==label[i]);if(j!==E[i])throw Error("restored E")}for(let i=K,j=c.length;i>=0;i--){do{j--}while(((c[j]>>1)&1)!==label[i]);if(j!==L[i])throw Error("restored L")} let wild=new Set(cert.wildcardProofBlocks.flat()),prev=-999;for(let block of cert.wildcardProofBlocks){if(block[0]-prev<=D+1)throw Error("separation");prev=block.at(-1);for(let i of block){if(E[i]!==E[i-1]+1||L[i]!==L[i+1]-1)throw Error("skip")}}
 let needed=0,flex=0;for(let i=1;i<=K;i++){let lo=E[i-1]+1,hi=L[i+1]-1,u=one[hi+1]-one[lo],n=hi-lo+1,opp=label[i]?n-u:u;let kept=(mask[i>>3]>>(i&7))&1;if(!!opp!==(!!kept||wild.has(i))||kept&&wild.has(i))throw Error("mask discrepancy");needed+=+(opp>0);flex+=+(E[i]<L[i])}
 return {c,E,L,label,K,D,needed,flex}
}
function localPanel(ar,rankList,budget=3000000){
let {c,E,L,label,K,D}=ar,lo=Math.max(1,rankList[0]-D-1),hi=Math.min(K,rankList.at(-1)+D+1),bit=new Map(rankList.map(r=>[r,1])),live=1,states=[],ref=new Uint16Array(121),nref=new Uint16Array(121),scratch=new Uint16Array(121),count=0,peak=0,merges=0,failed=[];
for(let j=E[lo];j<=L[lo];j++)if(((c[j]>>1)&1)===label[lo])states.push({j,m:new Map([["",live]])});
for(let i=lo+1;i<=hi&&live;i++){let len=Math.min(D+1,i-lo),g=(c[E[i]]-c[E[i-1]])/2;nref[0]=g;for(let r=1;r<len;r++)nref[r]=Math.abs(nref[r-1]-ref[r-1]);let next=[];for(let j=E[i];j<=L[i];j++){let mask=((c[j]>>1)&1)===label[i]?live:(bit.get(i)||0)&live;if(mask)next.push({j,mask,m:new Map()})}
let starts=0,ns=0;for(let st of states){while(starts<next.length&&next[starts].j<=st.j)starts++;for(let k=starts;k<next.length;k++){let a=next[k],g=(c[a.j]-c[st.j])/2,am=a.mask&live;if(!am)continue;for(let [key,sm] of st.m){let mask=sm&am&live;if(!mask)continue;count++;let h=g,last=h===nref[0]?0:1;scratch[0]=h;for(let r=1;r<len;r++){if(r-1>=key.length&&h===nref[r-1]){h=nref[len-1];break}h=Math.abs(h-(r-1<key.length?key.charCodeAt(r-1):ref[r-1]));scratch[r]=h;if(h!==nref[r])last=r+1;}
if(len===D+1&&h>1){failed.push({i,apex:h,ranks:rankList});live&=~mask;am&=live;if(!am)break;continue}
let v=last?String.fromCharCode.apply(null,scratch.subarray(0,last)):"",old=a.m.get(v);if(old!==undefined){a.m.set(v,old|mask);merges++}else{a.m.set(v,mask);ns++}
}}}
states=next.filter(a=>a.m.size);peak=Math.max(peak,ns);if(!states.length&&live)throw Error("empty");[ref,nref]=[nref,ref];
if(count>budget)return {lo,hi,count,peak,merges,failed,stopped:i,undecided:(live?rankList:[])}
}
return {lo,hi,count,peak,merges,failed,safe:rankList.filter((g,j)=>live&(1<<j))}}

const fs=require("fs");let cert=JSON.parse(fs.readFileSync(process.argv[2],"utf8")),ar=readRelaxed(cert),t=0,p=0;for(let g of cert.wildcardProofBlocks){let z=localPanel(ar,g,200000);if(z.stopped||!z.safe.length)throw Error("block");t+=z.count;p=Math.max(p,z.peak)}console.log({blocks:cert.wildcardProofBlocks.length,transitions:t,peak:p});

~~~

No global minimum for the seed, no fixed infinite cooling depth, and no solution of Gilbreath claimed.
