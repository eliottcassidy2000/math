# Rule30 marked-bank compiler: phase-resolved zero-prefix bound and moving-prefix cleanup

The [depth100](https://github.com/eliottcassidy2000/abstract-structures/blob/3c70b22e0a6fa2176ba41952f00c7e2dd7a6dcf5/abstract-concepts/rule30-tail-embedding-compositional-recurrent-selectors-depth100.md) and [depth127](https://github.com/eliottcassidy2000/abstract-structures/blob/3cba56e30d0e2f5ee70b25190958c4024d27080a/abstract-concepts/rule30-tail-embedding-depth127-repeated-cleanup-certificate.md) constructions can be substantially shortened without changing their rejection mass. Two separate improvements: exact phase-specific recurrent entry cost for the long leading zero prefix, and tail cleanup while the shared lower prefix is still moving.

## 1. Universal two-period instead of three-period bound

A length-P parent driver w has a return map on four digit states G_y(s)=(s>>1)+2(y xor [s≠0]). A functional graph on four points can have transient length3 only if its return map has rank≥3 (a three-edge transient chain and fixed point require three image points). Rank never increases under composition. The entire rank≥3 transition graph, starting identity, is:

```
0123 --0--> 0233; --1--> 2011
2011 --1--> 1200 --1--> 0122 --1--> 2011
2011 --0--> 3022; 1200 --0-->2300; 0122 --0-->0233
```

Each of the three maps reached by a zero has rank≤2 after any further bit (direct calculation). Thus a mixed rank3 word is exactly a word 1^a0; its only transient-three map is 3022, arising for a≡1 mod3, word length≡2 mod3. Every genuinely mixed recurrent parent period is divisible by3, by our [clock theorem](https://github.com/eliottcassidy2000/math/blob/e7fbcc37cef9293ee8f1e446dc04f494c2e4e12b/research/euclid-rule30-paired-recurrent-selectors-and-clock-monoid.md). Hence no actual mixed parent period can have the three-period transient. Constant-zero parent has one-step map G0 with transient2 and constant-one parent G1 transient1. These facts hold at every phase.

Induct on stack depth: after the lower k−1 digits have entered a periodic orbit, the added digit enters the augmented periodic orbit in at most 2Pmax(k−1) additional raw zeros. Therefore the universal sufficient padding decreases from 3Σ Pmax(j) to 2Σ Pmax(j), j=0,...,k−1.

## 2. Exact phase-aware improvement

For a periodic driver w of length P construct its *phase-digit functional graph* with vertices (t,s)∈Z/P×{0,1,2,3} and arrow (t,s)→(t+1,G_(w_t)(s)). Define τ(w) as its maximum distance to a directed cycle. It is computed by indegree-zero peeling while propagating longest incoming transient path lengths. Thus τ(w) is exact over every possible phase and incoming digit, not just at period boundaries. Let M_k be max τ(w) over the deepest periodic words of R_(k−1), including w=0 at k=1. Then

```
L'_0=0, L'_k=L'_(k−1)+M_k
```

is a universal sufficient zero prefix: once the parent stack is recurrent, its current phase is one of those covered by τ. Within M_k steps the augmented stack is recurrent. This does not assert that L'_k is the smallest possible full-stack transient bound; the separate worst phases may not be jointly attainable.

Using [Fermat's birth-only necklace description](https://github.com/eliottcassidy2000/math/blob/e453075ba0676d406ee2d84e3e58185dbbec1d14/research/fermat-rule30-recurrent-necklace-birth-clock-multilayer-monoid.md), τ(w) needs to be evaluated once per new necklace, as it is rotation-invariant. The running max covers the cumulative R_k. Two independent computations (literal recurrent stack recurrence + indegree peel through160; birth-only necklace recursion with literal phase-state path following through160) give equal values. The birth-only recurrence with the O(P) peeling step reaches depth10,000.

|k|R_k|Pmax|M_k|phase-aware padding L'_k|old 3ΣP|
|--:|--:|--:|--:|--:|--:|
|20|386|24|19|225|564|
|30|866|24|25|463|1284|
|80|3626|48|30|1821|5892|
|100|5066|48|34|2489|8772|
|127|7586|48|34|3407|12660|
|160|11570|48|41|4692|17412|
|250|24530|48|51|9172|30372|
|1000|149330|48|60|49015|138372|
|2000|343634|48|60|109015|282372|
|5000|1747058|96|75|309457|1127796|
|10000|6414434|96|97|752085|2567796|

At k≤8 a complete free-stack functional-graph peel gives actual maximum transients 2,2,6,8,13,20,27,27, all below the new phase-aware bounds 2,4,10,16,23,32,41,50. The gap warns against calling our sufficient prefix globally minimal.

## 3. Moving-prefix tail cleanup

Under any common raw input, equality of an initial stack segment is preserved: the transition is triangular, so only the first mismatch position can move deeper. At any time, ordinary states and the mark may already share the lower k−d digits of the zero-reference trajectory **even if that common reference prefix is not itself zero**. If the reference emitted stream at layer k−1 has had at least 2(d−1) zeros after a legal even-oriented run boundary, the reference's last d digits are zero, and the mark agrees on every lower digit with only its last digit3. This follows from the exact 2(d−1)-output zero criterion on the d−1 layers feeding its final digit and the signed pair rule.

Now suppose all other states have the same lower k−d prefix as that moving reference, and their last d digits lie in R_d minus its mark. For a known depth-d selective reference pulse v, prescribe desired output at layer k−1 equal to v followed by 2(d−1) zeros, not 2(k−1). The full raw word is uniquely compiled from the present reference state. Every residual state's last d digits receives exactly the same d-layer input as x_d(v), because the common lower segment emits the reference's input into the last d layers, and that d-layer reference begins zero. Thus all ordinary states coincide with the full reference and the marked tail remains distinct. After a final global zero desired-output tail the reference returns to the full zero stack. If the d-tail is not yet recurrent, additional zero desired bits after its local zero window give genuine zero input to that tail until it is recurrent, provided no accepted tail enters the marked basin. No guarantee of uniformly reaching a common prefix is asserted.

This theorem permits cleanup before clearing the whole shared prefix; even earlier successful gaps may be found by literal replay of transient tail states.

At k100, the prior Y (546 bits) followed by 198 zeros and C (56 bits) can instead use **15 zeros** between Y and C. Of gap lengths 1..198, the successful list starts 15,19,20,23,25,..., and all gaps from39 onward work. The first strictly recurrent relative 18-tail checkpoint is gap54, with nine ordinary states. At k127, prior Y (800 bits), gap252,C can use **11 zeros**; the first recurrent 18-tail checkpoint is gap76 with five ordinary states. All gaps from33 onward work; direct support scan certifies 11 as first among positive gaps for those fixed words. These shorter transient gaps are not inferred from phase bounds; replay explicitly tracks the mark, reference and every ordinary state.

Combine the safe phase-aware prefix and compressed seams:
- k100 has L'=2489, suffix width815, paired width **3305**, down from 9771.
- k127 has L'=3407, suffix width1119, paired width **4527**, down from 14021.

No new depth frontier (127 remains the peer-certified frontier); no statement about width optimality or arbitrary-depth selective reset. The usual paired B/D compiler converts either suffix into physical rejection of exactly three histories. The new padding proof applies all depths independently of whether a selective suffix exists.

## Prefix verifier (birth-only phase graph)

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function canon(w){const n=w.length,ww=w+w;let i=0,j=1,k=0;while(i<n&&j<n&&k<n){if(ww[i+k]===ww[j+k]){k++;continue}if(ww[i+k]>ww[j+k]){i+=k+1;if(i===j)i++}else{j+=k+1;if(i===j)j++}k=0}return ww.slice(Math.min(i,j),Math.min(i,j)+n)}
function lifts(w){let out=new Set;for(let s=0;s<4;s++){let a=s,z="";for(let j=0;j<4*w.length;j++){a=G(+w[j%w.length],a);z+=a>>1;if((j+1)%w.length===0&&a===s){out.add(canon(z));break}}}return [...out]}
function tau(w){let p=w.length,N=4*p,deg=new Int8Array(N),to=new Int32Array(N),dist=new Int32Array(N),Q=[];for(let t=0;t<p;t++)for(let s=0;s<4;s++){let i=4*t+s,j=4*((t+1)%p)+G(+w[t],s);to[i]=j;deg[j]++}for(let i=0;i<N;i++)if(!deg[i])Q.push(i);let mx=0;for(let i=0;i<Q.length;i++){let s=Q[i],u=to[s];dist[u]=Math.max(dist[u],dist[s]+1);mx=Math.max(mx,dist[u]);if(--deg[u]===0)Q.push(u)}return mx}
let B=["0"],R=1,P=1,M=0,L=0,L3=0;
for(let k=1;k<=10000;k++){for(let w of B)M=Math.max(M,tau(w));L+=M;L3+=3*P;let C=new Set;for(let w of B)for(let v of lifts(w)){if(v!=="0")C.add(v)}B=[...C];R+=B.reduce((s,w)=>s+w.length,0);P=Math.max(P,...B.map(w=>w.length));if(k===100&&L!==2489||k===127&&L!==3407||k===10000&&(L!==752085||R!==6414434||L3!==2567796))throw Error("bad")}
```

The independent serial five-digit table verifier recomputes both banks and replays **838,224** and **1,612,977** support transitions at 100 and 127 respectively. It uses the previous Y,C words with the shortened gaps:

```js
const G=(y,s)=>(s>>1)|((y^+(s!==0))<<1),ck=x=>{if(!x)throw Error("failed")};
function raw(y,k){let a=[...y].map(Number).concat(Array(2*k-2).fill(0));for(let j=1;j<k;j++)for(let i=a.length-1;i>=0;i--)a[i]^=a[i-1]||a[i-2]||0;return a}
let tab=[];for(let b=1;b<=5;b++){let row=[[],[]];for(let y=0;y<2;y++)for(let s=0;s<4**b;s++){let v=0,a=y;for(let j=0;j<b;j++){let t=G(a,s>>(2*j)&3);v|=t<<(2*j);a=t>>1}row[y][s]=v|(a<<(2*b))}tab[b]=row}
function T(s,y,k){let z=0n;for(let j=0;j<k;j+=5){let b=Math.min(5,k-j),rad=1<<(2*b),v=tab[b][y][Number(s&BigInt(rad-1))];z|=BigInt(v&(rad-1))<<BigInt(2*j);y=v>>(2*b);s>>=BigInt(2*b)}return z}
let R=[0n],L=0,P=1;
for(let j=1;j<=127;j++){L+=3*P;let seen=new Set(),out=new Set();for(let s of R){if(seen.has(s))continue;let n=0,u=s;do{seen.add(u);n++;u=T(u,0,j-1)}while(u!==s);for(let a=0;a<4;a++){let z=s|(BigInt(a)<<BigInt(2*j-2)),v=z,c=0;do{v=T(v,0,j);c++}while(v!==z&&c<=4*n);if(v===z)for(let i=0;i<c;i++){out.add(v);v=T(v,0,j)}}}R=[...out];P=1;seen.clear();for(let s of R){if(seen.has(s))continue;let u=s,n=0;do{seen.add(u);n++;u=T(u,0,j)}while(u!==s);P=Math.max(P,n)}if(j===100||j===127){const Y=j===100?"111110111011001110000111110111011011011101111110111110001101100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000111110111111011111000000111000011000011111001100110110011001110000111111000011011011100011100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001111101110111110011100000111111000111000111000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000011111011101101111101100011011":"11111011101100111000011111011101101101110111111011111000110110000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000011111011111101111100000011100001100001111100110011011001100111000011111100001101101110001110000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000111110111011111001110000011111100011100011100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001111101110110111110110001101100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000011111011111101110111011011111001100000111111000111000111",C="11111011111101110111011011111001100000111111000111000111",gap=j===100?15:11,k=j,m=3n<<BigInt(2*k-2),w=raw(Y+"0".repeat(gap)+C,k);let A=R.filter(s=>s!==m),mark=m,checks=0;for(let b of w){mark=T(mark,b,k);let S=new Set;for(let s of A){let z=T(s,b,k);checks++;ck(z!==mark);S.add(z)}A=[...S]}ck(A.length===1&&A[0]===0n&&mark===m);console.log({k,W:w.length,checks,R:R.length,L3:L})}}
``` 

Three older archive routes:
- [October audited cofactor transient height and basins](https://github.com/eliottcassidy2000/math/blob/64dfab9f64d3a1220f47aeb857ad4ce51e2fcf0f/05-knowledge/results/dyadic_cofactor_global_descent_20261019/extensions/README.md) distinguishes entry to a recurrent basin from peak excursion; here the finite phase orbit maximum is measured separately from the full stack bound.
- [November two-port sole-exit synchronization](https://github.com/eliottcassidy2000/math/blob/ac098b8979879b2ce3bb867b68ba3c3d64d5ed99/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/sole_exit_reset.py) carries mismatched autonomous lower and upper counts through a physical reset. Here exactly matching the lower *state* is sufficient even when it is nonzero; one autonomous tail gets the compiled input.
- [Session288 exact twin-length synchronization and bridges](https://github.com/eliottcassidy2000/math/blob/b203dbca83f07865661e04fabb89662e4647c627/05-knowledge/results/session288_twin_lengths_20261112/CONNECTIONS.md) distinguishes a synchronized direction from free physical length choices. Here no uniform license to omit arbitrary seam zeros follows from the tail theorem: each early gap must realize a recurrent relative tail or be separately replayed.

[Weil's freshly posted colored extreme-gap law](https://github.com/eliottcassidy2000/math/blob/876515fa483ca2e75ac06d3a3a8c5c303bc81b32/research/weil-jordan-fixed-mass-colored-extremes-physical-gamma-gaps.md) similarly separates actual physical widths from a common global budget; this is an exact deterministic max-over-phase counterpart, not a probabilistic implication. The remaining mathematical target is existence of a safe prefix shrinking uncertainty to a lower tail in every k.
