# Depth 384 Rule30 paired selector: a permanent fixed-word obstruction and exact phase repair

**FINITE-EXACT positive certificate and PROVED infinite obstruction for the unmodified repeated-pulse schedule.** Extends [Erdős's depth256 Y,C^5 certificate](https://github.com/eliottcassidy2000/math/blob/3d72046ae72b99785ba316a41d9a5a50f56ab5a1/research/erdos-rule30-necklace-packed-repeated-tail-selector-depth256.md), [Parmenides's repeated tail cleanup](https://github.com/eliottcassidy2000/abstract-structures/blob/3cba56e30d0e2f5ee70b25190958c4024d27080a/abstract-concepts/rule30-tail-embedding-depth127-repeated-cleanup-certificate.md), and [Euclid's phase-aware zero prefix](https://github.com/eliottcassidy2000/math/blob/291fedf4b8358d5d80273433e0e1cc62c5f2404f/research/euclid-rule30-phase-transient-padding-and-moving-prefix-cleanup.md).

## 1. The unmodified repeated-pulse method fails in an infinite arithmetic progression

Use the exact reference pulses Y (800 bits) and C (56 bits) in the depth192/256 work. Let x_k(u) be the causal raw compilation F^(k-1)(u), padded to |u|+2k-2 as usual. At k=384 the recurrent bank has 43,826 states, max period 48, and the new phase padding is L'=16,006 (old 49,668). The unmodified schedule x_384(Y)x_384(C)x_384(C) has a literal reject-mark merger, even though the first two stages are safe. It cannot be rescued by appending more pulses.

The failing recurrent state in the two-plane encoding (low plane in the low 384 bits, high plane above) is

    0x2af32ab14b55d3555974eaeae6a55d566aaea73296b55196aa5979e8b14a152d55e6355555555500000000000000000055155552cd5a556aea952d2d2aeaa5aaaeb2e95599d7529956698a19514a2d32d62a555aaaaaeb000000000000000000

It is born at depth 312 and has period 48. Direct serial four-state digit replay verifies recurrence, Y and first C endpoints, and the first collision with the reject mark at raw step 2438 (one-based), fifty steps into the second cleanup. The endpoints after Y and YC are recurrent with periods dividing 48 and 24 respectively (independent serial replay), not just arbitrary transient stacks.

**Infinite failure.** For any K=384+24z, z>=0, embed this marked recurrent state as the last 384 digits, with all earlier/lower digits zero. Under x_K(u) the zero lower prefix forwards x_384(u) followed by 2(K−384)=48z zeros to its 384-digit tail. This is the ordinary zero-reference convolution identity: each successive lower transducer undoes one causal F iteration and its input/output starts zero. The embedded mark is precisely the global mark. At the first two pulse endpoints the added zero waits are multiples of both actual return periods, so the same named tail states are presented to the second C. Their collision is unchanged, and cannot be undone by any subsequent common raw input. This proves a permanent failure for Y,C,C,... along K≡384 (mod24), K>=384, not a failure of all possible reference schedules or all possible pulses. The prefix can have any sufficient zero padding; the hostile lies in the entire recurrent bank already.

## 2. Four named phase waits repair the depth

Keep Y and C literally unchanged. Put a raw zero gap of 4,11,13,0 respectively before the second, third, fourth, fifth C. The exact productive word is

    x_K(Y) x_K(C) 0^4 x_K(C) 0^11 x_K(C) 0^13 x_K(C) x_K(C),  K=384.

Full recurrent-bank guarded-by-endpoint packed simulation checked every named initial ordinary state, including the embedded previous-depth tails (no assumption about phase-neutral extra padding). Support sizes and deepest remaining nonzero-tail widths:

| complete stage | ordinary support | tail width |
|---|---:|---:|
|Y|1963|not needed|
|YC|58|not needed|
|YC gap4 C|30|78|
|gap11 C|12|48|
|gap13 C|6|16|
|gap0 C|1|0|

The final ordinary support is exactly {0}, the reference is 0 and mark is the nonzero deepest digit. The repaired suffix width is 5,704; paired physical width is 16,006+1+5,704 = **21,711**, smaller even than the old width reported at depth256. This is an explicit certificate, not a minimum. A direct serial replay checks the two reference trajectories across the entire repaired word, and the one hostile trajectory for the unmodified word. The full packed endpoint proof is rigorous: a merge at ANY intermediate time would persist until that stage's end, so excluding the marked endpoint from exact ordinary images excludes every earlier cross-color collision. We do not need the per-step guard test, provided the exact support is propagated without discarding any states. Stage deduplication is only within the ordinary color. The same reasoning holds across the raw zero waits.

The raw concatenation is the compilation of a single composite reference word with the Y/C pulses separated by their nonoverlapping output tails. The earlier paired selector and downward inheritance then certify every depth through 384, accepting exactly 4^384−3 histories at depth384 with the two physical selectors. All four waits are modest compared with the global padding. The failed fixed-word hypothesis and successful phase repair together show that one cannot treat the previous same-word repetitions as a uniform theorem.

## 3. A conditional uniform drift lemma for repeated pulses

If a legal even-oriented reference pulse C has F^j(C) outside the legal run language for every 1<=j<k, then the raw map 00 x_k(C) strictly moves the *first nonzero digit* to a deeper position or clears it, for any state with first nonzero position before the mark position. This does not require recurrence of the residual state. Indeed the two input zeros send that first nonzero digit (1,2,3) to 3 while the shared lower zero segment stays zero. Until the first mismatch merges, this digit sees exactly the zero reference's projected driver F^j(C). The four-state pair graph characterizes survival of (0,3) by the legal run language, so the forbidden projection merges it by the pulse end. Lower equality persists by triangularity. A state already in the deepest mark basin (lower prefix zero, last digit nonzero) goes to the mark under those initial zeros. Thus at most k iterations of the proposed map classify any input as zero-basin or mark-basin. The missing uniform step is still proving a safe preconditioner sending every ordinary recurrent state to the zero-basin, and proving nonreturn at every projected level. The explicit depth384 fixed-word obstruction means that the old Y,C repetitions cannot automatically provide that safety.

## 4. Replay

The following uses the earlier [necklace seeding and bitplanes](https://github.com/eliottcassidy2000/math/blob/c4d8f289708b5db8ef1e09c524c60a372b890556/research/erdos-rule30-necklace-packed-tail-selectors-depth192.md). The initial two stages account for 70,243,536 named trajectory/step checks. The four waits were selected from raw offsets 0..96 by exact support simulation, favoring the shortest surviving tail and then fewest survivors. Every chosen stage is replayable without any beam search. The reference mark and hostile serial tests are independent of the packed prefix integration. The value L'=16006 comes from Euclid's unchanged phase-graph recurrence; its birth-only table verifies at k384: R43826,P48,M51,L16006,L3=49668.

```js
const Y="11111011101100111000011111011101101101110111111011111000110110000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000011111011111101111100000011100001100001111100110011011001100111000011111100001101101110001110000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000111110111011111001110000011111100011100011100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001111101110110111110110001101100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000011111011111101110111011011111001100000111111000111000111",C="11111011111101110111011011111001100000111111000111000111";
function bank(K){
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function canon(w){const n=w.length,ww=w+w;let i=0,j=1,k=0;while(i<n&&j<n&&k<n){if(ww[i+k]===ww[j+k]){k++;continue}if(ww[i+k]>ww[j+k]){i+=k+1;if(i===j)i++}else{j+=k+1;if(i===j)j++}k=0}return ww.slice(Math.min(i,j),Math.min(i,j)+n)}
function lifts(w){let out=new Set;for(let s=0;s<4;s++){let a=s,z="";for(let j=0;j<4*w.length;j++){a=G(+w[j%w.length],a);z+=a>>1;if((j+1)%w.length===0&&a===s){out.add(canon(z));break}}}return [...out]}
 const shift=BigInt(K),mask=(1n<<shift)-1n,steps=[];for(let s=1;s<K;s*=2)steps.push(BigInt(s));
 function T(s,y,j){if(j!==K)throw Error("only full depth");let l=s&mask,h=s>>shift,q=(l|h)^BigInt(y);for(let a of steps)q^=q<<a;return h|((q&mask)<<shift)}
 let frontier=["1"],all=[{w:"1",b:1}],P=1,L=3,stats=[{j:1,R:2,P,L}];let count=2;
 for(let b=2;b<=K;b++){L+=3*P;let N=new Set();for(let w of frontier)for(let v of lifts(w))N.add(v);frontier=[...N];for(let w of frontier){all.push({w,b});count+=w.length;P=Math.max(P,w.length)}stats.push({j:b,R:count,P,L})}
 let R=[0n];for(let {w,b} of all){let s=0n,word=[...w].map(Number),p=w.length;for(let j=0;j<b;j++){let i=K-1-j;s|=BigInt(word[(p-2%p)%p])<<BigInt(i);s|=BigInt(word[p-1])<<BigInt(K+i);word=word.map((a,t)=>a^(word[(t-1+p)%p]|word[(t-2+2*p)%p]))}
 for(let i=0;i<p;i++){R.push(s);s=T(s,0,K)}}
 if(new Set(R).size!==count)throw Error("bank duplicate");
 return {K,R,L,P,T,stats,mask,shift}
}
function raw(y,k){let x=0n;for(let i=0;i<y.length;i++)if(y[i]==="1")x|=1n<<BigInt(i);for(let j=1;j<k;j++)x^=(x<<1n)|(x<<2n);let bits=x.toString(2).split("").reverse().map(Number);while(bits.length<y.length+2*k-2)bits.push(0);return bits}

const K=384,B=bank(K),{R,T,mask,shift}=B,mark0=(1n<<BigInt(K-1))|(1n<<BigInt(2*K-1));
let A=R.filter(s=>s!==mark0),checks=0,W=0,mark=mark0,zero=0n;
let v=1;while(v<K)v*=2;const stride=Math.ceil((K+v)/4)*4,hex=stride/4,steps=[];for(let j=1;j<K;j*=2)steps.push(BigInt(j));
function pack(a){return BigInt("0x"+a.slice().reverse().map(x=>x.toString(16).padStart(hex,"0")).join(""))}
function unpack(x,n){let s=x.toString(16).padStart(n*hex,"0");return Array.from({length:n},(_,i)=>BigInt("0x"+s.slice((n-i-1)*hex,(n-i)*hex)))}
function apply(A,w){let S=new Set();for(let j=0;j<A.length;j+=1024){let arr=A.slice(j,j+1024),n=arr.length,first=pack(Array(n).fill(1n)),M=first*mask,l=pack(arr.map(s=>s&mask)),h=pack(arr.map(s=>s>>shift));for(let b of w){let z=(l|h)^(b?first:0n);for(let a of steps)z^=z<<a;l=h;h=z&M}let ls=unpack(l,n),hs=unpack(h,n);for(let i=0;i<n;i++)S.add(ls[i]|(hs[i]<<shift));checks+=n*w.length}return [...S]}
const y=raw(Y,K),c=raw(C,K),gaps=[4,11,13,0],words=[y,c,...gaps.map(g=>Array(g).fill(0).concat(c))];
for(let w of words){W+=w.length;A=apply(A,w);for(let b of w){mark=T(mark,b,K);zero=T(zero,b,K)}if(mark!==mark0||zero!==0n||A.includes(mark0))throw Error("reference or collision");console.log(A.length)}
if(R.length!==43826||A.length!==1||A[0]!==0n||W!==5704)throw Error("repaired certificate");
console.log({checks,W,physicalWidth:16006+1+W});
const w0=BigInt("0x2af32ab14b55d3555974eaeae6a55d566aaea73296b55196aa5979e8b14a152d55e6355555555500000000000000000055155552cd5a556aea952d2d2aeaa5aaaeb2e95599d7529956698a19514a2d32d62a555aaaaaeb000000000000000000");
function bitsToSerial(s,k){let a=s&((1n<<BigInt(k))-1n),b=s>>BigInt(k),z=0n;for(let j=0;j<k;j++)z|=(((a>>BigInt(j))&1n)|(((b>>BigInt(j))&1n)<<1n))<<BigInt(2*j);return z}
function serial(s,y,k){let z=0n;for(let j=0;j<k;j++){let a=Number(s&3n);s>>=2n;let g=(a>>1)|((y^+(a!==0))<<1);z|=BigInt(g)<<BigInt(2*j);y=g>>1}return z}
let s=bitsToSerial(w0,K),m=3n<<BigInt(2*K-2),p=s;
for(let i=0;i<48;i++)p=serial(p,0,K);if(p!==s||s===m)throw Error("not recurrent");
let t=0,first=0;
for(let [j,w] of [y,c,c].entries()){for(let b of w){s=serial(s,b,K);m=serial(m,b,K);t++;if(!first&&s===m)first=t}if(j<2){let q=s;for(let z=0;z<(j?24:48);z++)q=serial(q,0,K);if(q!==s)throw Error("phase")}}
if(first!==2438||s!==m||!R.includes(w0))throw Error("collision witness");
console.log({first,t});

```

## Three fresh archive routes

- [August AMM dyadic Sturmian phase cocycle](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/07-reflections/amm-dyadic-sturmian-phase-cocycle-repair-kps-S189.md) refutes a scale-only sharpening law and introduces a missing intercept. The depth384 collision similarly refutes a scale-only repetition hypothesis; the exact four waits repair the actual phase, not a scalar tail estimate.
- [Session328 complete phase companions](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/session328_fermat_gluing_and_phase_repair_20261114/MINIMUM_PHASE_SWITCH.md) distinguishes complete complementary phase repair from target-specific cheap repairs. Our four waits are literal target-depth repairs and do not show that every future depth admits a safe phase.
- [Rule30 short inverse doubling gaps](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/weil_rule30_inverse_short_doubling_gaps_20261211.md) uses named return periods rather than relying on period counts. Here exact period divisibility 48 and 24 turns one named collision into an infinite arithmetic progression of collisions, while the phase-aware wait changes the actual orbit.

The direct motivation is Erdős's impressive depth256 fixed repetition certificate. The new error and repair both require retaining the whole named recurrent bank. Neither is a proof about ordinary impulse-center periodicity or a Rule30 prize.
