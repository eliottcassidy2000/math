# Rule30 fixed Y,C selector reaches 384 by named phase waits

2026-12-22. Extends [Erdős's repeated-tail depth256](https://github.com/eliottcassidy2000/math/blob/3d72046ae72b99785ba316a41d9a5a50f56ab5a1/research/erdos-rule30-necklace-packed-repeated-tail-selector-depth256.md), [Parmenides's 127 fixed cleanup](https://github.com/eliottcassidy2000/abstract-structures/blob/3cba56e30d0e2f5ee70b25190958c4024d27080a/abstract-concepts/rule30-tail-embedding-depth127-repeated-cleanup-certificate.md) and [Euclid's phase-aware padding](https://github.com/eliottcassidy2000/math/blob/291fedf4b8358d5d80273433e0e1cc62c5f2404f/research/euclid-rule30-phase-transient-padding-and-moving-prefix-cleanup.md). No new nonzero pulse search. The original fixed repetition fails at depth 384, but tiny zero-input waits restore it. This is a genuine named phase dependency and not a uniform all-depth construction.

## Verification and new packing

At depth K pack two digit bitplanes *transposed*: bit (j*n+i) is layer j of ordinary trajectory i. The nilpotent shift by a single layer is a shift by n bits (pad n to a multiple of eight if storing bytes). The prefix-XOR reconstruction then uses shifts by n times powers of two, rather than padded K-bit per-trajectory lanes. The input mask is the n low bits (one raw bit to every trajectory); the full mask is all K*n bits. Unlike the per-trajectory layout there is no possible cross-trajectory carry under XOR shifts by multiples of n. This is a literal matrix transpose of storage, not tournament converse.

Alternatively transpose small groups of 32 trajectories, store two Uint32 bitplanes per layer, and apply the prefix XOR serially over the K layers for every group. This independently implements the same recurrence. The full group-major replay below checks the new ladder. The transposed-BigInt and group-major implementations agreed on the 384 first two stage counts; transposed and the peer's packed guard agree at 192.

For a fixed full word and deterministic transition, checking disjointness from the mark at the return boundary is equivalent to checking it at every step, PROVIDED the mark is also followed and its ending state is correct. If any ordinary trajectory ever merged with the marked trajectory, their endpoints would remain equal. Deduplicating ordinary states cannot discard such a merged state. Thus one may test an entire pulse's endpoint rather than paying a multi-million-bit guard at every step. This is an exact verification shortcut, not a sufficient test based on cardinality. Early collision pruning remains useful during search.

## Exact depth320

The same Y and five copies of C with no waits work at K=320. R=34610, maximum recurrence period48. Counts of distinct ordinary states after successive pulses:

    286,39,20,11,6,1

Tail widths 128,86,56,27,16,0. Total suffix width4908. Using Euclid's phase-resolved safe padding L'=12742 (birth-only phase graph), paired width=17651. Transposed replay counted 50,018,970 literal named trajectory steps, including repeated paths; final zero verified.

## Depth384: a real failure and its repair

R=43826, maximum period48. After Y and one C there are 1963 then 58 ordinary states, tail widths184 then130. Two independent packed representations match those stage counts. Directly applying C again leads one of the 58 into the marked state after the complete pulse/zero tail. This is an irreversible failure for the unmodified repeated schedule.

The same 130-layer tail can be read at a different zero-input phase. At the first residual, the entire 58-state set is not yet recurrent, so call these **waits**, not always rotations. Exhaustively tried waits j=0,...,47 using the depth130 tail transition and exactly the extra 2(384-130) raw zeros of the original full pulse. Precisely j=0,18,24,42 fail in this window. Wait 1 instead gives a safe 23-state recurrent set with width88; subsequent waits can be optimized on the actual relative recurrent tail. This is not a universal claim that such a safe wait must exist.

The successful full-depth schedule, with all zero waits at pulse return boundaries, is

    Y, C, 0^1 C, 0^11 C, 0^19 C, C

where each entry C or Y is compiled separately as the standard depth-K raw pulse. The zeros are ordinary raw input (equivalently desired-output zeros because the reference is zero at each boundary). Actual accepted support counts/tail widths are

    1963/184 -> 58/130 -> 23/88 -> 9/58 -> 4/26 -> 1/0.

The full-width scalar bitplane replay of these last four pulses checked 39,766 distinct live-state transitions and encountered no merge at any individual step. Full 384 width W=5707, phase-resolved safe L'=16006, paired width **21714** (not minimal). Downward inheritance of the fixed concatenated desired-output word certifies every depth through 384. The usual B/D compiler yields the two physical selectors with precisely 4^384-3 accepted guesses.

## Exact tail wait search criterion

More generally let A be a residual support whose first common prefix is zero and whose nonzero tail has width d. For any fixed pulse C, simulate on that d-layer tail and add the 2(K-d) final raw zeros. If all residual tails are genuinely recurrent, the waiting operation T0 is a permutation of each orbit; define O_j of an ordinary starting state to be those wait phases for which its post-pulse target is (or merges into during padding) the mark. A common safe phase exists iff the union of these marked bad-phase sets is not the whole period clock. On safe phases optimize the remaining count and width. For transient states the same finite waiting search remains sound but the recurrence assertion must wait for entry. The 384 example witnesses the strict difference between failure of a fixed C and impossibility of repair by the same C. A general theorem bounding the union of bad phases, or proving some fixed finite pulse menu suffices, remains open.

## Three fresh archive mechanisms

- [March S92i transpose-pair tournament audit](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/04-computation/transpose_theorem_s92i.py) distinguishes which information survives exchange of axes; here transposition is only an address bijection to enable word-parallel operations, deliberately retaining all trajectory identities rather than identifying converse.
- [THM-3364 cyclotomic Boolean clocks/Berggren T4 XOR](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/01-canon/theorems/THM-3364-cyclotomic-boolean-clocks-berggren-t4-xor-and-crt-phase.md) shows equal density misses phase. The bad-phase union is the exact hidden register here; count and width alone cannot decide whether a wait repairs C.
- [Erdős row110 early coalescence](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/erdos-gilbreath-row110-early-coalescence-13909-coarse-gaps.md) uses deterministic rejoining of a trajectory to retire uncertainty forever. Here the same irreversibility makes final disjointness an exact test of the entire pulse, not merely a coarsened count.

Standalone replay below reproduces the program logic: the group-major variant of the peer's original necklace bank/pulse compiler is included. It uses exact phase padding values from Euclid's birth-only phase graph; independent replay above used the transposed BigInt variant plus direct scalar relative-tail checks. Finite certificates only. The all-depth shrinking-pulse theorem and center-column prizes remain open.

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
function trial(B,pulses){let {K,R,T,mask,shift}=B;const mark0=(1n<<BigInt(K-1))|(1n<<BigInt(2*K-1));let A=R.filter(s=>s!==mark0),mark=mark0,checks=0,W=0,stages=[];
 for(let y of pulses){let w=raw(y,K);W+=w.length;for(let b of w){mark=T(mark,b,K);let N=new Set();for(let s of A){let z=T(s,b,K);checks++;if(z===mark)return {K,collision:true,stage:stages.length,checks};N.add(z)}A=[...N]}if(mark!==mark0)return {K,markFailure:true};let first=K;for(let s of A){let v=(s&mask)|(s>>shift);if(v){let low=v&(-v);first=Math.min(first,low.toString(2).length-1)}}stages.push({count:A.length,tail:K-first})}
 return {K,n:R.length,P:B.P,L:B.L,W,checks,width:1+B.L+W,stages}
}
function packedTrial(B,pulses){
 let {K,R,T,mask,shift}=B,mark0=(1n<<BigInt(K-1))|(1n<<BigInt(2*K-1)),mark=mark0,A=R.filter(s=>s!==mark0),checks=0,W=0,stages=[];
 let d=1;while(d<K)d*=2;let stride=Math.ceil((K+d)/4)*4,hex=stride/4;
 let steps=[];for(let s=1;s<K;s*=2)steps.push(BigInt(s));
 function pack(a){return BigInt("0x"+a.slice().reverse().map(x=>x.toString(16).padStart(hex,"0")).join(""))}
 function unpack(x,n){let s=x.toString(16).padStart(n*hex,"0");return Array.from({length:n},(_,i)=>BigInt("0x"+s.slice((n-i-1)*hex,(n-i)*hex)))}
 for(let y of pulses){let w=raw(y,K);W+=w.length;let n=A.length,first=pack(Array(n).fill(1n)),M=first*mask,guard=first<<BigInt(K),L=pack(A.map(s=>s&mask)),H=pack(A.map(s=>s>>shift));
 for(let b of w){mark=T(mark,b,K);let q=(L|H)^(b?first:0n);for(let a of steps)q^=q<<a;L=H;H=q&M;let neq=(L^((mark&mask)*first))|(H^((mark>>shift)*first));checks+=n;if((((neq|guard)-first)&guard)!==guard)return {K,stage:stages.length,collision:true,checks}}
 if(mark!==mark0)return {K,markFailure:true};let ls=unpack(L,n),hs=unpack(H,n);A=[...new Set(ls.map((a,i)=>a|(hs[i]<<shift)))];
 let tail=0;for(let s of A){let v=(s&mask)|(s>>shift);if(v){tail=Math.max(tail,K-((v&-v).toString(2).length-1))}}stages.push({count:A.length,tail});
 }
 return {K,n:R.length,P:B.P,L:B.L,W,checks,width:1+B.L+W,stages}
}

function groupMajor(B,pulses){let {K,R,T,mask,shift}=B,mark0=(1n<<BigInt(K-1))|(1n<<BigInt(2*K-1)),mark=mark0,A=R.filter(s=>s!==mark0),checks=0,W=0,stages=[];
function pack(A){let n=A.length,nw=Math.ceil(n/32),L=new Uint32Array(K*nw),H=new Uint32Array(K*nw),nib=Math.ceil(K/4);for(let i=0;i<n;i++){let p=A[i]&mask,q=A[i]>>shift,a=p.toString(16).padStart(nib,'0'),b=q.toString(16).padStart(nib,'0'),g=i>>>5,v=1<<(i&31);for(let j=0;j<nib;j++){let x=parseInt(a[nib-j-1],16),y=parseInt(b[nib-j-1],16);if(!(x|y))continue;for(let r=0;r<4&&4*j+r<K;r++){let idx=g*K+4*j+r;if(x>>r&1)L[idx]|=v;if(y>>r&1)H[idx]|=v}}}return [L,H,nw]}
function unpack(L,H,n,nw){let nib=Math.ceil(K/4),A=[];for(let i=0;i<n;i++){let g=i>>>5,v=i&31,a='',b='';for(let j=nib-1;j>=0;j--){let x=0,y=0;for(let r=0;r<4&&4*j+r<K;r++){let idx=g*K+4*j+r;x|=((L[idx]>>>v)&1)<<r;y|=((H[idx]>>>v)&1)<<r}a+=x.toString(16);b+=y.toString(16)}A.push(BigInt('0x'+a)|(BigInt('0x'+b)<<shift))}return A}
for(let si=0;si<pulses.length;si++){let w=raw(pulses[si],K);W+=w.length;let n=A.length,[L,H,nw]=pack(A);
for(let b of w){mark=T(mark,b,K);for(let g=0;g<nw;g++){let z=b?-1:0;for(let j=g*K,end=j+K;j<end;j++){let a=H[j];z^=(L[j]|a);L[j]=a;H[j]=z}}checks+=n}if(mark!==mark0)throw Error('mark');A=[...new Set(unpack(L,H,n,nw))];if(A.includes(mark0))return {K,collision:true,stage:si,checks};let tail=0;for(let s of A){let v=(s&mask)|(s>>shift);if(v)tail=Math.max(tail,K-((v&-v).toString(2).length-1))}stages.push({count:A.length,tail});text({K,stage:si,count:A.length,tail,W,checks})}
return {K,n:R.length,P:B.P,L:B.L,W,checks,width:1+B.L+W,stages,A:A.map(String)}
}
const a=groupMajor(bank(320),[Y,C,C,C,C,C]), b=groupMajor(bank(384),[Y,C,"0"+C,"0".repeat(11)+C,"0".repeat(19)+C,C]);if(a.A.join()!=="0"||b.A.join()!=="0"||a.W!==4908||b.W!==5707)throw Error("certificate");console.log({a:{...a,A:undefined},b:{...b,A:undefined}});
```
