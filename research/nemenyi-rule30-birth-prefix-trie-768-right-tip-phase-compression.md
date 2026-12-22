# Rule30: birth-only prefix trie doubles the bad-basin fence; exact 30-bit right-tip obstruction

2026-12-22. Extends the [fixed C bad-basin census through 384](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/research/nemenyi-rule30-fixed-C-two-bad-orbits-23-state-safe-tail-compiler.md) and [Euclid's all-depth right-tip shrink proof](https://github.com/eliottcassidy2000/math/blob/5ad19ce705bcfde56c880e354df6afbdca843fd8/research/euclid-rule30-moving-right-edge-universal-seven-step-run-veto.md). Two independent improvements: an exact expanded fence, and a finite obstruction explaining why the right-tip factor alone cannot exclude new bad births at arbitrary depth.

## 1. Birth-only recurrent prefix tree, with exact terminal pruning
A birth at depth b has first nonzero digit 3 at the input layer. Its zero-time periodic output is the constant 1. For any recurrent prefix with output stream w of least period P, extend by digits s=0,1,2,3 using the four-state update G(y,s)=((y xor [s!=0])<<1)|(s>>1). The new full prefix is recurrent iff the new state returns to s at a multiple of P within 4P iterations (the monodromy on four states). Its output is the exact least-period word of the resulting emitted stream. This gives all recurrent states of birth width b with names and phases, without constructing the larger padded recurrent bank or identifying distinct prefixes by equal output alone.

At a fixed b compile raw F^(b-1)(C), where F(w)_t=w_t xor (w_(t-1) OR w_(t-2)). Follow the input pulse through each accepted digit in the trie. Reject a prefix immediately if its processed terminal state is nonzero at a layer below the final layer: higher layers never feed back. At layer b retain precisely the nonzero endpoints. Zero padding to a byte boundary is harmless because zero-time preserves the first nonzero position of the full stack and hence membership in the reject basin. This is exact pruning, not a search heuristic. Each transducer operation can be table-driven over 8 input bits.

The completed run through b=768 visits 5,937,115 prefix nodes (peak 20,503 for b=767). It finds only the trivial mark birth b=1 and the same two ordinary bad births b=29 with low/high planes (14b4b56b,14545555) and b=38 with (3a54eb14eb,29ccaaf355). Thus by padding all ordinary bad basins are exactly the two known named phases of period 24 for ALL stack sizes through 768. The computation through 1024 was started but stopped after the verified depth-768 checkpoint; no result above 768 is claimed.

Together with Euclid's all-depth shrink lemma this extends the exact safe common wait and <=23-state reset compiler from K<=384 to K<=768, including arbitrary ordinary supports outside the reject basin.

## 2. The exact top-input right-tip factor
Suppose an ordinary birth b>=2 lands in the reject basin. Its first b-1 digits have zero terminal state. Initially the compiled raw word has support length 56+2(b-1), because advancing F on any nonzero finite word increases its last nonzero position by exactly two. Whenever a layer terminates at zero, its finite output and input obey F(output)=input apart from the first two boundary bits determined by the starting digit. Therefore the output has support length exactly two less than the input. (All these supports have length >=56, so the boundary exception cannot affect their right tip.) Inductively the top-input word V has length exactly 56, with rightmost bit 1, just like C.

For any width k<=56, let R_k be Euclid's autonomous moving right-tip factor on the reversed k-bit word, with leading bit 1:
```
R_k(x)=((x<<2) xor ((x<<1) OR x)) mod 2^k.
```
The boundary corrections never reach the rightmost k bits in the indicated comparison, so every bad birth satisfies the exact necessary condition
```
R_k^(b-1)(rev_k(V))=R_k^(b-1)(rev_k(C)).
```
In addition V's suffix must admit a nonzero terminal four-state G value from some starting digit. This supplies a backward candidate filter independent of how many lower layers are present.

The actual b=29 and b=38 witnesses have distinct top-input words
```
00101011100111000001101010001001011010001011111011000111
10101010011101000000111001100001101100110000000111000111
```
Both end at state 2 before re-appending the discarded zero time, and reach the literal mark under that padding. They are true top-input words, not raw pulse aliases.

## 3. Exact phase-prefix compression (no extra independent constraint beyond width 30)
The reference C has tip periods 1 through width3, 2 through widths4..8, 4 through widths9..29, and 8 through widths30..56. The periodic top coordinate is identically zero at exactly widths 3,8,29; after width29 no other periodic top coordinate is identically zero throughout width56. These facts are exact finite cycle detections on the reference orbit (full width56 transient 57, period8), not a conjecture about arbitrary infinite right tips.

For a compatible lower prefix, if its last coordinate equals the reference and is 1 anywhere on the reference's eventual cycle, the new coordinate updates independently of its old bit at that time: R's OR gate overwrites it. Thus both lifts of that compatible prefix eventually join the named reference phase. If the predecessor is zero at every periodic time, the top bit update is a translation; the difference of its two possible states is thereafter preserved. In this case one must retain the phase bit of the new coordinate. This proves that at every width >30 through 56 the complete eventual-phase basin is the product of the width-30 basin and all unconstrained suffix bits. In particular, for large b the full 56-tip condition cannot add 26 independent restrictions beyond width30. Merely increasing the right-tip scan width is not a proof of no births.

For exact finite meeting bound: at width22 explore the augmented phase functional graph (time mod 4 as well as tip state), reverse BFS from the four reference periodic states. The entire phase-0 eventual basin has 294,912 tips, of which 118,381 admit a nonzero final G state on their k-bit suffix. Maximum reverse distance is 26, and reference transient is 20; therefore every compatible tip joins by time 26. For widths23..29 each extension costs at most 4 additional steps (prior periodic column has a 1). For width30 the previous column is identically zero, so if the extension ever joins it already agrees when the lower prefix settles. For widths31..56 each extension costs at most 8. Hence at width56 all eventual-compatible tips join by 26+7*4+26*8=262. The reference transient is covered by the same induction. For b>=263 the *exact* top-tip coincidence is equivalent to membership of the initial 30-bit reversed prefix in its finite eventual-phase basin. This does not certify membership of V in the actual recurrent prefix-traversal system; that remains the essential birth obstruction.

## Historical links
- [October two-sheet Collatz receipt calculus](https://github.com/eliottcassidy2000/math/commit/9eb19b215d607cc822e81e0e4e27bcce0e102718) retains named prefix codes instead of treating a finite descent certificate as the global conjecture. Our prefix recurrence retains the cyclic phase at each new digit.
- [Gilbreath rare-doubling prefix automaton](https://github.com/eliottcassidy2000/math/commit/704d45f4075d4099973054f8dd544f9a89693b79) distinguishes actual surviving paths from a probability. Here endpoint pruning is deterministic, and the right-tip reset versus phase-doubling split precisely explains what a growing window forgets.
- [Sidon finite-prefix automaton state cost](https://github.com/eliottcassidy2000/math/commit/13e5f980e5d81698d6a4047dec520d2f9e77c7db) distinguishes a finite recognizing quotient from a uniform infinite witness. The width-30 phase filter is finite uniformly in b, but an actual tower must additionally carry recurrent-prefix legality.

## Replay (standalone JavaScript blocks)
Birth-prefix check (the full 768 run may take several minutes):
~~~js
const C="11111011111101110111011011111001100000111111000111000111";
function G(y,s){return ((y^+(s!==0))<<1)|(s>>1)}
const tab=new Uint16Array(1024);
for(let s=0;s<4;s++)for(let x=0;x<256;x++){let q=s,w=0;for(let i=0;i<8;i++){q=G((x>>i)&1,q);w|=(q>>1)<<i}tab[(s<<8)|x]=(q<<8)|w}
function trans(bytes,s){let v=new Uint8Array(bytes.length);for(let i=0;i<bytes.length;i++){let a=tab[(s<<8)|bytes[i]];v[i]=a&255;s=a>>8}return [s,v]}
function children(node){if(node.children)return node.children;let w=node.w,out=[];for(let s=0;s<4;s++){let q=s,v=[];for(let i=0;i<4*w.length;i++){q=G(w[i%w.length],q);v.push(q>>1);if((i+1)%w.length===0&&q===s){let period=v.length;for(let j=1;j<period;j++)if(period%j===0&&v.every((a,t)=>a===v[t%j])){period=j;break}out.push({s,w:v.slice(0,period)});break}}}return node.children=out}
function scan(D){let root={s:3,w:[1]},X=0n;for(let i=0;i<C.length;i++)if(C[i]==="1")X|=1n<<BigInt(i);
let bad=[],vis=0,peak=0,at=0;
for(let b=1;b<=D;b++){
let n=Math.ceil((C.length+2*b-2)/8),bytes=new Uint8Array(n),x=X;for(let i=0;i<n;i++){bytes[i]=Number(x&255n);x>>=8n}let v0=vis;
let stack=[{node:root,input:bytes,d:1,l:0n,h:0n}];while(stack.length){let {node,input,d,l,h}=stack.pop();vis++;if(node.s&1)l|=1n<<BigInt(d-1);if(node.s&2)h|=1n<<BigInt(d-1);let [e,o]=trans(input,node.s);
if(d===b){if(e!==0)bad.push({b,l:l.toString(16),h:h.toString(16),p:node.w.length});continue}
if(e!==0)continue;for(let child of children(node))stack.push({node:child,input:o,d:d+1,l,h});}
let v=vis-v0;if(v>peak){peak=v;at=b}if(b%256===0)console.log({b,vis,peak,at,bad});X^=(X<<1n)|(X<<2n);}
return {D,bad,vis,peak,at}}
console.log(scan(768));
~~~
Augmented phase basin census (exact, widths 3..22):
~~~js
const C="11111011111101110111011011111001100000111111000111000111";
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),F=(x,k)=>((x<<2)^((x<<1)|x))&((1<<k)-1);
function basin(k){let a=0;for(let j=0;j<k;j++)a|=Number(C[C.length-1-j])<<j;let ref=[],seen=new Map;while(!seen.has(a)){seen.set(a,ref.length);ref.push(a);a=F(a,k)}let T=seen.get(a),P=ref.length-T,N=1<<(k-1);
let head=new Int32Array(N).fill(-1),next=new Int32Array(N);for(let x=0;x<N;x++){let y=F(2*x+1,k)>>1;next[x]=head[y];head[y]=x}
let dist=new Int32Array(N*P).fill(-1),queue=new Int32Array(N*P),l=0,h=0;
for(let j=T;j<ref.length;j++){let s=(j%P)*N+(ref[j]>>1);dist[s]=0;queue[h++]=s}
while(l<h){let s=queue[l++],phase=Math.floor(s/N),x=s%N;let old=(phase+P-1)%P;for(let y=head[x];y>=0;y=next[y]){let z=old*N+y;if(dist[z]>=0)continue;dist[z]=dist[s]+1;queue[h++]=z}}
let possible=0,hit=0,max=0,badGood=0,good=0;
for(let x=0;x<N;x++){if(dist[x]>=0){good++;max=Math.max(max,dist[x])}let v=2*x+1,bad=false;for(let s=0;s<4;s++){let q=s;for(let j=k-1;j>=0;j--)q=G((v>>j)&1,q);if(q!==0){bad=true;break}}if(bad){possible++;if(dist[x]>=0){hit++;badGood=Math.max(badGood,dist[x])}}}
return {k,T,P,good,possible,hit,max,badGood}}
for(let k=3;k<=22;k++)console.log(basin(k))
~~~
Reference 56-bit tip orbit and zero-coordinate profile:
~~~js
const C="11111011111101110111011011111001100000111111000111000111";
function orbit(k){let a=0n;for(let j=0;j<k;j++)a|=BigInt(Number(C[C.length-1-j]))<<BigInt(j);let m=(1n<<BigInt(k))-1n,t=0,seq=[],seen=new Map;
while(!seen.has(a)){seen.set(a,t++);seq.push(a);a=((a<<2n)^((a<<1n)|a))&m;if(t>1000000)throw Error("limit")}
let T=seen.get(a),P=t-T,topOr=seq.slice(T).reduce((a,b)=>a|b,0n);return {k,T,P,alwaysZero:!(topOr>>(BigInt(k-1))&1n),seq}}
let events=[],last=null;for(let k=1;k<=C.length;k++){let r=orbit(k);if(!last||r.P!==last.P||last.alwaysZero||r.alwaysZero)events.push({k,T:r.T,P:r.P,prevZero:last?.alwaysZero,zero:r.alwaysZero});last=r}
console.log({len:C.length,events,last:{k:last.k,T:last.T,P:last.P}})
~~~
Top-input witnesses:
~~~js
let C="11111011111101110111011011111001100000111111000111000111";
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function witness(b,l,h){l=BigInt("0x"+l);h=BigInt("0x"+h);let w=C;for(let i=1;i<b;i++){let a=w+"00";w=[...a].map((v,j)=>+v^(+(a[j-1]??0)|+(a[j-2]??0))).join("")}for(let d=0;d<b;d++){let s=Number((l>>BigInt(d))&1n)|Number((h>>BigInt(d))&1n)*2;let out="";for(let ch of w){s=G(+ch,s);out+=s>>1}if(d===b-1)return {b,input:w.replace(/0+$/,""),s};if(s)throw Error("bad lower");w=out.slice(0,-2)}}for(let a of [[29,"14b4b56b","14545555"],[38,"3a54eb14eb","29ccaaf355"]])console.log(witness(...a))
~~~

Neither a uniform no-new-births theorem nor a Rule30 center prize is claimed.
