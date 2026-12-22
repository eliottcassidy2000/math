# Rule 30 fixed-wall selectors through depth 192: repeated tail cleanup + guarded packed bitplanes

2026-12-22. Extends [Parmenides's depth-127 certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/3cba56e30d0e2f5ee70b25190958c4024d27080a/abstract-concepts/rule30-tail-embedding-depth127-repeated-cleanup-certificate.md), [Fermat's birth-only recurrent necklaces](https://github.com/eliottcassidy2000/math/blob/e453075ba0676d406ee2d84e3e58185dbbec1d14/research/fermat-rule30-recurrent-necklace-birth-clock-multilayer-monoid.md), and [Euclid's projected level veto](https://github.com/eliottcassidy2000/math/blob/c1a19f70fd558819da8618291a8470520c8944ee/research/euclid-rule30-projected-level-forward-return-veto-and-two-pulse-depth43.md). No new pulse search or physical tuple enumeration.

## Verified extension

Use the same 800-bit main reference Y and 56-bit cleanup C as the depth-127 certificate. At depth 160 the pulse sequence Y,C,C succeeds; after Y and C the surviving ordinary support has 15 and 6 states in tails of width 27 and 13; the second C resolves all. At depth 192 **Y,C,C,C succeeds**:

|depth|recurrent states|max period|safe prefix L|reference stages|raw suffix W|physical width L+1+W|
|---:|---:|---:|---:|---|---:|---:|
|127|7586|48|12660|Y,C|1360|14021|
|160|11570|48|17412|Y,C,C|1866|19279|
|192|16178|48|22020|Y,C,C,C|2496|24517|

At 192 the ordinary support has counts 34→11→3→1 and deepest nonzero tail widths 56→28→16→0. The final support is exactly zero. The marked nonzero recurrent state never collides with an ordinary state and each pulse returns that mark to itself. Scalar bitplane replay at 192 checks 5,220,786 distinct live-state transitions. A second implementation performs 19,142,238 literal trajectory/step checks with no in-pulse deduplication via the packed guard described below; it gets identical stage counts. At 127 the new implementation independently reproduces the earlier exact 1,614,194 scalar support checks. At 160 the packed replay with three productive pulses gives 12,941,996 literal trajectory/step checks.

The previously proved B/D prefix compiler and fixed-reference downward inheritance apply to the concatenated pulse sequence. Hence every depth through 192 has an exact paired deficit-three selector certificate: at depth 192 the physical words 0^(L+1)w and 10^L w accept exactly 4^192−3 physical guesses. Widths are certificates, not minima. This is a fixed-wall inverse operator result, not a proof of the Rule 30 center-column prizes.

## Exact fast simulation: seed by deepest necklace, then keep two bitplanes

For each recurrent deepest necklace of birth b, its earlier b−1 outputs are successive cyclic F-images, F(a)(t)=a(t) XOR (a(t−1) OR a(t−2)). Prepend K−b zero layers at target depth K. The marked t=0 stack has its low plane equal to the t=−2 outputs, high plane to the t=−1 outputs at every layer. Its P rotations are recovered by T0; the distinctness count is checked explicitly. Enumerate only the birth frontier, not every old depth state; this is an exact transport of Fermat's necklace lemma into the pulse verifier.

With low plane l, high plane h and input bit y, the next planes are h and z=(I+S)^(-1)((l OR h) XOR y e0), S the nilpotent left shift on K positions. Over F2, the inverse is product_j(I+S^(2^j)), cut to K bits. A direct bitplane update uses O(log K) wide shifts; compare to the serial physical digit recurrence G_y(s)=(s>>1)|((y XOR [s!=0])<<1).

## Guarded packed lanes

Pack an entire bank of ordinary states into two BigInt bitplanes, with a stride H≥K+2^ceil(log2 K), rounded to hex digits. Let B=sum_i 2^(H i) be the lane-start mask. Multiplying by B repeats any K-bit number identically inside each lane. Then L,H_planes (ordinary states) evolve using the same doubling prefix-integration formula with XOR input yB and final mask (2^K−1)B. No bit can cross lanes even before the final mask: the longest possible shift is 2^ceil(log2 K)−1 and each initial lane has at most K occupied bits.

For the scalar marked state (l_m,h_m), define D=(L XOR l_m B) OR (H_planes XOR h_m B). Its lane i is zero iff that state has collided. Set G=2^K B (guard bit immediately above each value lane). The exact all-lanes noncollision test is

    ((D OR G) - B) AND G == G.

Each lane subtracts one from a positive guarded integer, without borrow across lane boundaries. The guard bit clears exactly when its unguarded value was zero. Thus the test checks *each named ordinary trajectory* at *every* physical step, not just aggregate support cardinality. Only between complete pulses do we unpack/deduplicate. This is independent of the scalar path deduplicator and keeps the physically relevant reject mark. The two implementations agree at 192.

## Extended necessary veto screen

For Y, C, and U=Y 0^252 C, no F^j(word), 1≤j≤10000, belongs to the unoriented legal run language (no runs of ones of length 1 mod 3). Their minimum forbidden run counts over that range are respectively 27,5,32, all attained at j=2. At j=10000 the counts are 2909,2883,2995. This strengthens the finite forward screen, but does NOT imply permanent exclusion from the legal language or unbounded selective reset. Repetition of C halves the measured residual tail here; a uniform shrink theorem is still absent.

## Standalone replay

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
const B=bank(192);
const a=trial(B,[Y,C,C,C]), b=packedTrial(B,[Y,C,C,C]);
if(a.n!==16178||a.P!==48||a.L!==22020||a.W!==2496||a.checks!==5220786||b.checks!==19142238||JSON.stringify(a.stages)!==JSON.stringify(b.stages)||a.stages.at(-1).tail!==0||a.stages.at(-1).count!==1)throw Error("depth 192 certificate");
console.log(a,b);
function veto(y,N){let x=0n;for(let i=0;i<y.length;i++)if(y[i]==="1")x|=1n<<BigInt(i);let min=Infinity,at=0,last=0;for(let j=1;j<=N;j++){x^=(x<<1n)|(x<<2n);let bad=x.toString(2).split(/0+/).filter(s=>s.length%3===1).length;if(!bad)throw Error("return");if(bad<min){min=bad;at=j}last=bad}return {min,at,last}}
console.log(veto(Y,10000),veto(C,10000),veto(Y+"0".repeat(252)+C,10000));
```

## Historical connections

- [March S328 universal binary matrix codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c): separates exact binary planes rather than treating an integer as a scalar. The two-state CA digit planes here retain literal shift and OR, and packed lanes are lossless.
- [July S127 bounded-window lonely-runner test decoupling](https://github.com/eliottcassidy2000/math/commit/efec0fa5125b8158fa3553ecd896fae33f100c93): a cheap residual detection test does not prove the original target. Here the 10,000-step veto is strictly separate from actual named-bank acceptance at 192.
- [Rule 30 cap-16 relative necklace phase loss](https://github.com/eliottcassidy2000/math/commit/e8fe1fea8c2e0cd49fd1507753b451dde736544d): forgetting relative phase loses information. Our birth-only reconstruction retains the deepest necklace's marked phase in every earlier layer and the packed guard checks each named trajectory.

A concrete next problem is proving that repeated C after Y uniformly reduces the deepest nonzero tail, rather than only observing 56→28→16→0. No general reduction of that problem to the unary veto is justified.
