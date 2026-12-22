# Influence intervals and exact weighted band packing: 18,219 raw parity labels suffice at wheel409
2026-12-22. Extends [Neményi's preservation minimum 18,552](https://github.com/eliottcassidy2000/math/blob/fa791209ca6281871eb575ff68dc29fa03ec2b2c/research/nemenyi-gilbreath-431-all-singletons-and-minimal-prefix-bit-certificate.md) and [the joint 18,298-label weaker certificate](https://github.com/eliottcassidy2000/math/blob/47c59ad8c832dc9e1702894e72aa454379b59ab9/research/nemenyi-gilbreath-409-joint-wildcard-bands-18298-raw-bits.md). The wheel409, square guard 779689, anchor3, 74,999 gaps, depth120, and ceiling951221 are unchanged. We enlarge the physical set of compatible tapes, not just compress the storage.

**Literal result:** [18,219-bit weaker certificate JSON](https://github.com/eliottcassidy2000/math/blob/a644352b5833e2d07a3153b0717cff5b8a7b1858/research/data/erdos-gilbreath-409-square-guard-18219-influence-packed-parity.json). It has 333 fewer named parity queries than the preservation certificate. The distinct compatible-prefix count has **3,079 decimal digits**, leading 21112730326036405633, about 6.49×10^92 times the baseline count (exact BigInt DP). The supplied mask metadata is separate. The old distant diagonal extension still needs its own conditional hypothesis, and no globally minimal safety mask is asserted.

## 1. Relaxing a label is allowed to move BOTH greedy envelopes
A raw chart has a sorted candidate list c, fixed anchor and cap, and at each rank a label test or a wildcard. Let E_i,L_i be earliest and latest compatible candidate indices. On relaxing a set S of labels within a finite group, only the forward greedy scan from the first rank in S and the backward greedy scan from the last rank in S need to be changed. Stop each once past S and rejoined the original corresponding envelope. This gives exact new arrays E',L' and an influence interval [a,b] containing every changed bound and every omitted label.

This definition is on the **literal raw mask**, treating previously dispensable bits as wildcards too. Replacing them by their originally inferred actual labels before testing a newly weakened chart is not valid: some may cease to be forced. The early example has influence length 15,951 under the raw mask, even though the fully labeled version changes far fewer indices. We restrict the new single-rank search here to influence length ≤16.

Given the changed bounds and relaxed label tests, every feasible ordered local word between ranks s and t extends by the new earliest prefix and latest suffix, because their E/L inequalities are strict and all dropped labels are tail-independent rank predicates. Thus for a group whose influence is [a,b], to assess its effect on depth D it suffices to stream all local words in [a−(D+1),b+(D+1)] (clipped at the two anchors). This includes all D+2-position source windows intersecting the influence interval. Check every full D-th cell there, and the early leading cells if the region touches the initial anchor. The local checker uses the literal *old wildcard* mask plus the new omission, not an assumed full bit tape. It retains the complete marked endpoint and exact reference-suffix-compressed diagonal.

## 2. Separated influences glue even when greedy bounds change
For groups G_j computed against the same baseline, suppose a_(j+1)−b_j≥D+2. Then when the full set of omissions is made at once, the two global greedy arrays are exactly the piecewise local changed arrays: the earlier group's forward scan has rejoined before the next group's first changed cell; the reverse scans satisfy the analogous property. This is inductive in the order of groups. Every D+2-position source window meets at most one influence interval. If it meets one, its allowed local words are a subset of those checked for that individual group; if it meets none, its labels and E/L bounds match the certified baseline. By exact prefix/suffix extension the base certificate applies to it. Therefore all local seed proofs glue, and the initial leading wall is retained. This requires no multiplicative assumption on global word counts.

Among all 18,552 originally indispensable rank labels, the literal-raw influence span can be huge (max15,951); 5,856 have length1 and 15,891 have length≤16. A geometric greedy interval packing of one-bit relaxations permits 439 separated influences before safety testing (using all spans); this is only an interval upper capacity, not an optimum among all safety masks. For the current replay we checked the first 150 safe short-span single-rank influences selected in increasing right endpoint with gap at least122. All first150 passed, no rejected or budget-stopped cases, using 1,341,526 transitions. This alone gives [18,402-bit literal weaker chart](https://github.com/eliottcassidy2000/math/blob/963670bbaa67e2f48d154ef3f6b69895c00505a9/research/data/erdos-gilbreath-409-square-guard-18402-weaker-parity.json), its 3,061-digit prefix count verified with exact global E/L and BigInt count.

## 3. Optimize the mixture of already proved bands
Use the 50 certified wildcard groups and 52 separated forced-rank omissions of Neményi/Hadamard's 18,298 chart as one library, and our first150 independently checked short-span omissions as a second. Each group has weight equal to its number of newly unmarked labels. Sort by influence right endpoint and solve the standard weighted interval DP with gap≥122. If j is the last earlier band with b_j≤a_i−122, then F(i)=max(F(i−1),weight_i+F(j)). This is exact maximum coverage within this *finite library and separation constraint*. It is not globally optimal among overlapping ways of relaxing the raw labels.

Simply adding all compatible new singles to the existing 254 omissions gives another70, 18,228 labels. The optimal mixed packing instead selects 181 groups, 237 omitted labels from the existing certified groups and 96 newly certified single omissions. It removes **333** labels, nine better than naïve addition. I recomputed the exact influence of each selected group using the original literal raw labels, verified every separation, and recomputed the entire weakened certificate greedily. Every E/L coordinate exactly matches the predicted piecewise overlay. The final BigInt count is not inferred by independence; it is computed directly by summing over accessible previous candidate indices. The 3,079-digit count and leading digits in the JSON are verified against the original 2,986-digit count. All still-retained labels remain individually necessary to preserve this *new* fiber: the original witness with solely that label removed remains admissible to all of the other newly relaxed constraints. This does not mean they remain necessary for the weaker property of binary apex.

Proof-data references and selected bands (including their source) are in the linked JSON. The original preservation certificate is an auxiliary proof source; the weaker JSON itself asserts only the remaining 18,219 actual label values, not the removed values. A standalone direct full-stream verification can also use the weakened mask alone, as below.

## 4. Replays and proof mechanism
The already-published peer group proofs cover the old groups. The 150 single-rank tests were actually completed, and the first 70 appended to the intact 18,298 mask were independently replayed (543,613 transitions / 44,302,125 coordinates / peak5272). The mixed DP selects from all first150 certified singles. Use the following to reproduce single-group checks, exact overlay and count, and optionally the standalone full weakened-mask transducer (the global result here is established by the local composition theorem, not a claim that the redundant 18,219 full direct run was already completed).
```js
function readCertificate(cert){
 const M=cert.candidateUpperCap,K=cert.halfGapCount,D=cert.requiredDepth,cut=cert.cutoff,drop=cert.excludedComposite;
 const mask=Uint8Array.from(cert.rankMaskHex.match(/../g),x=>parseInt(x,16)),bits=Uint8Array.from(cert.parityValuesHex.match(/../g),x=>parseInt(x,16));
 let label=new Int8Array(K+1).fill(-1),cnt=0;label[0]=(cert.anchor>>1)&1;for(let i=1;i<=K;i++)if(mask[i>>3]>>(i&7)&1){label[i]=bits[cnt>>3]>>(cnt&7)&1;cnt++}if(cnt!==cert.retainedParityBits)throw Error("mask");
 let f=new Uint8Array(M+1);for(let q=3;q<=cut;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)f[x]=1;
 let c=[];for(let x=3;x<=M;x+=2)if(!f[x]&&x!==drop)c.push(x);if(c[0]!==cert.anchor)throw Error("anchor");
 let E=new Int32Array(K+2),L=new Int32Array(K+2),one=new Int32Array(c.length+1);for(let j=0;j<c.length;j++)one[j+1]=one[j]+((c[j]>>1)&1);
 for(let i=1,j=0;i<=K;i++){do{j++}while(j<c.length&&label[i]>=0&&((c[j]>>1)&1)!==label[i]);if(j>=c.length)throw Error("E");E[i]=j}
 for(let i=K,j=L[K+1]=c.length;i>=0;i--){do{j--}while(j>=0&&label[i]>=0&&((c[j]>>1)&1)!==label[i]);if(j<0)throw Error("L");L[i]=j}
 for(let i=1;i<=K;i++)if(label[i]<0){let u=one[L[i]+1]-one[E[i]],n=L[i]-E[i]+1;if(u!==0&&u!==n)throw Error("undetermined omitted bit");label[i]=+(u>0)}
 let needed=0,flex=0;for(let i=1;i<=K;i++){let lo=E[i-1]+1,hi=L[i+1]-1,u=one[hi+1]-one[lo],n=hi-lo+1,opp=label[i]?n-u:u;let kept=(mask[i>>3]>>(i&7))&1;if(!!opp!==!!kept)throw Error("not minimal");needed+=+(opp>0);flex+=+(E[i]<L[i])}
 return {c,E,L,label,K,D,needed,flex}
}
function verifySeed(a){
 const {c,E,L,label,K,D}=a;let states=[{j:0,m:new Set([""])}],par=new Uint8Array(D+1),npar=new Uint8Array(D+1),scratch=new Uint16Array(D+1),count=0,peak=1,merges=0,folds=0;
 for(let i=1;i<=K;i++){let len=Math.min(i,D+1);npar[0]=label[i]^label[i-1];for(let r=1;r<len;r++)npar[r]=npar[r-1]^par[r-1];
 let next=[];for(let j=E[i];j<=L[i];j++)if(((c[j]>>1)&1)===label[i])next.push({j,m:new Set()});let start=0,ns=0;
 for(let st of states){while(start<next.length&&next[start].j<=st.j)start++;for(let z=start;z<next.length;z++){let a=next[z],g=(c[a.j]-c[st.j])/2;if(g>65535)throw Error("overflow");
 for(let key of st.m){count++;let h=g,last=h>1?1:0;scratch[0]=h;folds++;
 for(let r=1;r<len;r++){if(r-1>=key.length&&h<=1)break;h=Math.abs(h-(r-1<key.length?key.charCodeAt(r-1):par[r-1]));scratch[r]=h;folds++;if(h>1)last=r+1}
 if(last===len)throw Error("bad apex at "+i+": "+h);
 let v=last?String.fromCharCode.apply(null,scratch.subarray(0,last)):"";if(a.m.has(v))merges++;else{a.m.add(v);ns++}
 }}}
 states=next.filter(a=>a.m.size);if(!ns)throw Error("empty");peak=Math.max(peak,ns);[par,npar]=[npar,par]
 }
 return {count,peak,merges,folds,final:states.reduce((s,a)=>s+a.m.size,0),needed:a.needed,flex:a.flex}
}

function baseChart(cert){let a=readCertificate(cert),mask=Uint8Array.from(cert.rankMaskHex.match(/../g),x=>parseInt(x,16));a.raw=Int8Array.from(a.label,(x,i)=>i===0||((mask[i>>3]>>(i&7))&1)?x:-1);return a}
function inf(a,rank){const{c,E,L,raw,K}=a,ep=new Map(),lp=new Map();let j=E[rank-1]+1,b=rank,u=rank;ep.set(rank,j);for(let i=rank+1;j!==E[i-1]&&i<=K;i++){do{j++}while(raw[i]>=0&&((c[j]>>1)&1)!==raw[i]);ep.set(i,j);if(j!==E[i])b=i;}j=L[rank+1]-1;lp.set(rank,j);for(let i=rank-1;j!==L[i+1]&&i>=1;i--){do{j--}while(raw[i]>=0&&((c[j]>>1)&1)!==raw[i]);lp.set(i,j);if(j!==L[i])u=i;}return{rank,a:u,b,ep,lp}}

function makeReduced(cert,ranks){let mask=Uint8Array.from(cert.rankMaskHex.match(/../g),x=>parseInt(x,16)),bits=Uint8Array.from(cert.parityValuesHex.match(/../g),x=>parseInt(x,16)),om=new Set(ranks),cnt=0,values=[];for(let i=1;i<=cert.halfGapCount;i++)if(mask[i>>3]>>(i&7)&1){let b=bits[cnt>>3]>>(cnt&7)&1;cnt++;if(om.has(i))mask[i>>3]&=~(1<<(i&7));else values.push(b);}let packed=new Uint8Array(Math.ceil(values.length/8));for(let i=0;i<values.length;i++)packed[i>>3]|=values[i]<<(i&7);let hex=a=>Array.from(a,x=>x.toString(16).padStart(2,"0")).join("");return{...cert,schema:"gilbreath-weaker-indexed-parity-seed-v2",retainedParityBits:values.length,rankMaskHex:hex(mask),parityValuesHex:hex(packed)}}
function readReduced(cert){const M=cert.candidateUpperCap,K=cert.halfGapCount,D=cert.requiredDepth,cut=cert.cutoff,drop=cert.excludedComposite;const mask=Uint8Array.from(cert.rankMaskHex.match(/../g),x=>parseInt(x,16)),bits=Uint8Array.from(cert.parityValuesHex.match(/../g),x=>parseInt(x,16));let raw=new Int8Array(K+1).fill(-1),cnt=0;raw[0]=(cert.anchor>>1)&1;for(let i=1;i<=K;i++)if(mask[i>>3]>>(i&7)&1){raw[i]=bits[cnt>>3]>>(cnt&7)&1;cnt++}if(cnt!==cert.retainedParityBits)throw Error("mask");let f=new Uint8Array(M+1);for(let q=3;q<=cut;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)f[x]=1;let c=[];for(let x=3;x<=M;x+=2)if(!f[x]&&x!==drop)c.push(x);let E=new Int32Array(K+2),L=new Int32Array(K+2);for(let i=1,j=0;i<=K;i++){do{j++}while(raw[i]>=0&&((c[j]>>1)&1)!==raw[i]);E[i]=j}for(let i=K,j=L[K+1]=c.length;i>=0;i--){do{j--}while(raw[i]>=0&&((c[j]>>1)&1)!==raw[i]);L[i]=j}return{c,E,L,raw,K,D}}
function fullCount(a){let row=[[0,1n]];for(let i=1;i<=a.K;i++){let next=[],acc=0n,k=0;for(let j=a.E[i];j<=a.L[i];j++)if(a.raw[i]<0||((a.c[j]>>1)&1)===a.raw[i]){while(k<row.length&&row[k][0]<j){acc+=row[k][1];k++}if(acc)next.push([j,acc])}row=next;}return row.reduce((s,x)=>s+x[1],0n)}

function groupInf(a,ranks){const{c,E,L,raw,K}=a,S=new Set(ranks),f=ranks[0],l=ranks.at(-1);let ep=new Map(),lp=new Map(),u=f,b=l,j=E[f-1];for(let i=f;i<=K;i++){do{j++}while(!S.has(i)&&raw[i]>=0&&((c[j]>>1)&1)!==raw[i]);ep.set(i,j);if(j!==E[i])b=Math.max(b,i);if(i>=l&&j===E[i])break}j=L[l+1];for(let i=l;i>=1;i--){do{j--}while(!S.has(i)&&raw[i]>=0&&((c[j]>>1)&1)!==raw[i]);lp.set(i,j);if(j!==L[i])u=Math.min(u,i);if(i<=f&&j===L[i])break}return{a:u,b,ep,lp}}
function rawLocal(a,z,budget=500000){const{c,E,L,raw,K,D}=a,{rank,ep,lp}=z;let s=Math.max(0,z.a-D-1),end=Math.min(K,z.b+D+1),states=[],ref=new Uint16Array(D+1),scratch=new Uint16Array(D+1),count=0,peak=0,ops=0;
let ok=(i,j)=>i===rank||raw[i]<0||((c[j]>>1)&1)===raw[i],lo=i=>ep.get(i)??E[i],hi=i=>lp.get(i)??L[i];for(let j=lo(s);j<=hi(s);j++)if(ok(s,j))states.push({j,m:new Set([""])});
for(let i=s+1;i<=end;i++){let len=Math.min(i-s,D+1),base=new Uint16Array(len);base[0]=(c[E[i]]-c[E[i-1]])/2;for(let t=1;t<len;t++)base[t]=Math.abs(base[t-1]-ref[t-1]);let next=[];for(let j=lo(i);j<=hi(i);j++)if(ok(i,j))next.push({j,m:new Set()});let start=0,ns=0;
for(let st of states){while(start<next.length&&next[start].j<=st.j)start++;for(let q=start;q<next.length;q++)for(let v of st.m){count++;if(count>budget)return{rank,a:z.a,b:z.b,count,peak,ops,stopped:i};let x=(c[next[q].j]-c[st.j])/2,last=-1,t=0;for(;;){ops++;scratch[t]=x;if(x!==base[t])last=t;if(t>=v.length&&x===base[t]){x=base[len-1];break}if(t===len-1)break;let y=t<v.length?v.charCodeAt(t):ref[t];x=Math.abs(x-y);t++}if((len===D+1||s===0)&&x>1)return{rank,a:z.a,b:z.b,count,peak,ops,bad:{i,apex:x}};let k=last<0?"":String.fromCharCode(...scratch.subarray(0,last+1));if(!next[q].m.has(k)){next[q].m.add(k);ns++}}}
states=next.filter(z=>z.m.size);ref=base;peak=Math.max(peak,ns);if(!states.length)throw Error("empty omit")
}return{rank,a:z.a,b:z.b,count,peak,ops,safe:true}}

const fs=require("fs");
const base=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));
const target=JSON.parse(fs.readFileSync(process.argv[3],"utf8"));
let old=baseChart(base),nw=readReduced(target),groups=target.selectedProofBands;
let E=old.E.slice(),L=old.L.slice(),last=-1000,ct=0,ops=0;
for(let g of groups){let z=groupInf(old,g.ranks);if(z.a-last<122)throw Error("separation");last=z.b;for(let[j,k]of z.ep)E[j]=k;for(let[j,k]of z.lp)L[j]=k;
 if(g.source==="new"){let r=rawLocal(old,inf(old,g.ranks[0]));if(!r.safe)throw Error("local "+JSON.stringify(r));ct+=r.count;ops+=r.ops;}}
if(String(E)!==String(nw.E)||String(L)!==String(nw.L))throw Error("combined bounds");
let n=String(fullCount(nw));console.log({bits:target.retainedParityBits,digits:n.length,leading:n.slice(0,20),ct,ops});
// Optional redundant complete verifier using ONLY the weaker raw certificate:
// console.log(rawLocal(nw,{rank:0,a:1,b:nw.K,ep:new Map(),lp:new Map()},1e9));
```

## Three historical mechanisms
- [Sealed cuts for disjoint Gilbreath input cones](https://github.com/eliottcassidy2000/math/commit/300f3a5ea00792b7d1736d1a53b8189e97490b90) supplies the literal source interval distance; here disjointness is required between changed influences, not between every pair of full observation cones.
- [Minimum omission-order banks by independent bit sectors](https://github.com/eliottcassidy2000/math/commit/50dbdc577c3bd2d8c1f7d9c73fbf5cc0e4d99e3b) distinguishes independent physical sectors from a count of readings. Here the envelope reconvergence is a new nonlinear guard for separate sectors.
- [Local rank escape / offline anchor Pareto packing](https://github.com/eliottcassidy2000/math/commit/193135af533878801a6621079ba55d07b6582450) separates local and whole-bank resource prices. Here an exact marked interval packing over previously certified alternatives is the transfer (not independence of primality).

The infinite renewing seed and uniformly optimal label budget remain open.
