# Rule30 edited cleanup: phase-free recurrent selector through depth 1536, with exact tail-width envelope

December 22, 2026. Extends [Euclid's depth-512 all-bank selector](https://github.com/eliottcassidy2000/math/blob/eac34b6c128af74ca7db417d6605b63cd6993910/research/euclid-rule30-two-flip-no-bad-basin-recurrent-compiler-depth512.md), [Neményi's birth-prefix pruning](https://github.com/eliottcassidy2000/math/blob/4794667ba94a295876753f1bd69405db8c59000a/research/nemenyi-rule30-birth-prefix-trie-768-right-tip-phase-compression.md), and concurrently [Littlewood's independent depth-1024 trie and common tip obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/25e6e02ce032223ca3273c07fb6d79fd0454f306/abstract-concepts/rule30-two-edit-birth-fence-1024-and-common-tip-obstruction.md). The edited pulse is safe for every recurrent phase through **1536**. New layer-major transpose lets one drop a named candidate as soon as any lower layer is nonzero, and drops two time cells per layer among the remaining candidates. No center-column prize or all-depth safety assertion.

## 1. Exact scan and original bad-phase controls

Use the 56-bit desired-output pulse
    D=11111011101101110111011011011001100000111111000111000111.
For birth width b, compile F^(b-1)(D) where F(w)_t=w_t XOR (w_(t-1) OR w_(t-2)), zero extension to the left. Its support length is exactly 56+2b-2, because the rightmost nonzero bit always generates a new rightmost bit two positions later.

The ordinary recurrent bank, recurrence depth and all phases are enumerated by the published birth-necklace recursion: each periodic deepest word w has parent F(w); every possible child phase comes from a return of the four-state map G_y(s)=((y XOR [s!=0])<<1)|(s>>1) after no more than four input periods. A primitive necklace contributes exactly its period many phases and determines every lower state, by repeated circular application of F. Birth width b excludes lower zero prefixes. Padding these prefixes back in preserves membership of the bad basin by the published input embedding identity (a zero layer emits the preceding word and two extra zeros). This is why each birth need be checked once, rather than at every possible padded depth.

For each group of 32 named phases, transpose to one bitplane per time column of the input pulse and use each layer's two planes of initial states. For that layer, process the entire word in time order:
    v=driver[t] XOR (low OR high);
    low=high; high=v; driver[t]=v.
After this layer, eliminate candidates whose terminal two bits are nonzero if this is a nonfinal layer. Membership in the reject basin requires all lower terminal digits zero; later layers cannot modify an already processed digit. Among survivors the finite output word has support length exactly two less (F increases support by two, and the starting-state correction is confined to the first two cells, far from the support endpoint). Thus the next layer needs only the shortened driver. Elimination and length truncation are by named lane bit masks, so discarded trajectories cannot affect survivors. At the final layer retain precisely nonzero endpoints. This is an exhaustive deterministic test, not a probabilistic shadow or approximation.

Actual completed checks:
* Independent unpruned birth-phase bitplane replay for b=513..1024, 91,680 new named recurrent states, no bad state. At b=64,192,512 separately no bad born phase. Littlewood independently obtained the same 1024 fence using a 16-bit shrinking trie.
* New layer-major test evaluated every b=1..512 and b=768..1536, 209,905 named nonzero recurrent states, excluding only the already checked 513..767 births. The tests processed 1,842,354 actual group-layer operations and 3,492,758,814 group-time cells with strict prefix pruning. Only b=1 (the reference mark) reaches the nonzero deepest basin. In particular every new birth b=1025..1536 passed, 98,304 further named states.
* Independent original C controls at exactly b=29 and 38 recover respectively named low/high binary planes (14b4b56b,14545555) and (3a54eb14eb,29ccaaf355), each of period24. Extra sampled C births 64,192,512,768,1024,1280,1536 have no bad phases. This is not a new exhaustive original-C census.
* The ordinary recurrent bank including all zero prefixes is exactly 252,242 states at1536 (versus 153,938 at1024 and 62,258 at512). The birth multiplicities, old named phases, and the one trivial mark all match the independent recurrence. At b=1 the mark ends in digit2 before padding; for physical K>=2 the zero seam makes it the fixed digit3. The zero reference remains zero. The literal Euclid compiler already proves the reference and mark laws at all K.

## 2. The right-tip filter is shared, not a safety proof

Independently reproduce Littlewood's phase finding. Starting with the full reversed 56-bit tips of C and the five legal two-edit alternatives at depth64, iterate R(u)=((u<<2) XOR ((u<<1) OR u)) mod 2^56. Their earliest exact same-phase meetings with C occur at steps 39,39,41,47,54 respectively. The deterministic map preserves equality thereafter. Thus every necessary full-width tip condition for C and D is identical for birth>=40, and for all five alternatives by birth55. Their actual old bad-birth behavior differs nonetheless; no extra length-56 right-tip filtering can distinguish these clocks on late births. All-depth shrinking is already supplied by Euclid's nine-tip run-veto theorem; all-depth safety still requires actual realizable recurrent-prefix constraints.

## 3. Exact worst residual width instead of one-layer-at-a-time cleanup

At birth b define W_b as the maximum tail width of the pulse endpoint among its phases; the reference mark birth1 is excluded. In the layer-major scan, the first nonzero final digit at index j immediately gives tail width b-j, independently of every later layer. For a single 32-phase group, the first layer with any nonzero endpoint already gives its maximum residual width. Stop at that layer and also stop other groups once they pass an already better minimum j. If no such layer exists, all endpoints are zero. No recurrence padding is needed to measure this width, since zero input never changes the first nonzero position.

Put W(k)=max_(2<=b<=k) W_b. Once an attained value W has been found by descending b, no birth b<=W+1 can improve it: Euclid's all-depth shrinking implies W_b<=b-1. Thus compute W(k) by descending births only down to this stopping line. Our exact controls at individual births show W_512=362, W_768=564, W_1024=760, W_1280=936, W_1536=1152. The full bank result is W(1536)=1152, not just the last birth value, after the descending scan of all 383 eligible births; attained by phase index1 of birth1536. After the first pulse all ordinary states lose at least 384 layers. Likewise W(1152)=848, attained by phase0 of that birth. This is a full bank bound, not an average or a phase-sampled contraction.

One can use the exact envelope recursively for a deterministic finite schedule: after D_K (same compiled full-depth word each round) pad by the phase-aware L'_{W(k)} zeros, then apply D_K again. Because the already-zero lower prefix stays aligned with the reference and its extra padding is zero, the next pulse on a residual birth of width <=W(k) acts by the same smaller-depth pulse plus seam zeros, as in the embedding proof. No phase choice or adaptive knowledge of the true history is required. Repeat until W is zero; the resulting paired B/D physical selector rejects exactly three of the 4^K histories.

Even the conservative one-layer contraction schedule now certifies K1536: L'_1536=81175, sum_{k=1}^1536 L'_k=57235821 and paired width 1+1535*(56+2*1536-2)+57235821-2=62034230. It is not a width optimum. The completed exact envelope gives the following **much smaller guaranteed paired physical widths**:

|K|Successive worst residual widths|Pulses|Initial zero prefix|Paired width|
|--:|--|--:|--:|--:|
|1536|1536→1152→848→624→456→336→240→178→134→96→70→54→35→20→11→0|15|81175|311255|
|1024|1024→760→564→424→302→210→150→102→72→54→35→20→11→0|13|50455|185558|
|512|512→368→264→192→144→102→72→54→35→20→11→0|11|22534|75843|

In particular depth1536 needs only 15 pulses and paired width **311,255**, versus 62,034,230 for its conservative one-layer schedule, a factor approximately 199.3 improvement. Every pulse uses the same D_K at the full physical depth; only padding lengths change, and all can be fixed in advance. The three chains share a memoized independent earliest-terminal scan of 1530 distinct birth widths, 3,378,901,298 group-time cells. The previously certified depth512 has full-bank W(512)=368 attained at birth511 (not at birth512), yielding width75,843 instead of5,651,837. This illustrates why only replaying the largest birth is insufficient for any claim about shrink size. No global width optimality is asserted.

## 4. Standalone verifier

The block below checks every birth, including the overlap checked separately in the actual runs, and computes the exact residual envelope chain. It uses all named phases, not a sample or an unproved bound. These are substantial loops; the full run takes minutes, not a test of 4^1536 histories.

```js
const D="11111011101101110111011011011001100000111111000111000111";
const C="11111011111101110111011011111001100000111111000111000111";
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function canon(w){let n=w.length, ww=w+w, i=0,j=1,k=0;
 while(i<n&&j<n&&k<n){let a=ww[i+k],b=ww[j+k];if(a===b){k++;continue}if(a>b){i+=k+1;if(i===j)i++}else{j+=k+1;if(i===j)j++}k=0}return ww.slice(Math.min(i,j),Math.min(i,j)+n)}
function lifts(w){let a=new Set();for(let s=0;s<4;s++){let q=s,z="";for(let j=0;j<4*w.length;j++){q=G(+w[j%w.length],q);z+=q>>1;if((j+1)%w.length===0&&q===s){a.add(canon(z));break}}}return [...a]}
function bits(s){let x=0n;for(let j=0;j<s.length;j++)if(s[j]==="1")x|=1n<<BigInt(j);return x}
function planes(b,words){let n=words.reduce((s,w)=>s+w.length,0),nw=Math.ceil(n/32),L=new Uint32Array(b*nw),H=new Uint32Array(b*nw),off=0;
 for(let w of words){let v=[...w].map(Number),p=v.length;for(let j=b-1;j>=0;j--){for(let t=0;t<p;t++){let i=off+t,k=(i>>>5)*b+j,bit=1<<(i&31);if(v[(t+p-2%p)%p])L[k]|=bit;if(v[(t+p-1)%p])H[k]|=bit}v=v.map((a,t)=>a^(v[(t+p-1)%p]|v[(t+2*p-2)%p]))}off+=p}
 return {n,nw,L,H}}
function rawPlane(b,x){let len=D.length+2*b-2,W=new Uint32Array(len),s=x.toString(2);for(let t=0;t<s.length;t++)if(s[s.length-1-t]==="1")W[t]=0xffffffff;return W}
function audit(b,words,x,earliest=false){let {n,nw,L,H}=planes(b,words),raw=rawPlane(b,x),bad=[],layers=0,steps=0,best=b,which=null;
 for(let g=0;g<nw;g++){let W=raw.slice(),len=W.length,start=g*b,alive=(g===nw-1&&n%32)?(2**(n%32)-1)>>>0:0xffffffff;
  for(let j=0;j<b&&alive&&(!earliest||j<best);j++){let l=L[start+j],h=H[start+j];
   for(let t=0;t<len;t++){let z=W[t]^(l|h);l=h;h=z;W[t]=z}steps+=len;layers++;
   let hit=(l|h)&alive;
   if(earliest&&hit){best=j;which=g*32+(31-Math.clz32(hit&-hit));break}
   if(j===b-1){for(let t=0;t<32&&g*32+t<n;t++)if(hit>>>t&1)bad.push(g*32+t);break}
   alive=(alive&~hit)>>>0;len-=2;
  }
 }
 return {n,bad,layers,steps,max:b-best,which}}
function tau(w){let p=w.length,N=4*p,deg=new Int8Array(N),to=new Int32Array(N),dist=new Int32Array(N),Q=[];for(let t=0;t<p;t++)for(let s=0;s<4;s++){let i=4*t+s,j=4*((t+1)%p)+G(+w[t],s);to[i]=j;deg[j]++}for(let i=0;i<N;i++)if(!deg[i])Q.push(i);let mx=0;for(let i=0;i<Q.length;i++){let s=Q[i],u=to[s];dist[u]=Math.max(dist[u],dist[s]+1);mx=Math.max(mx,dist[u]);if(--deg[u]===0)Q.push(u)}return mx}
function verify(K){let w=["0"],x=bits(D),old=bits(C),data=[],pads=[0],M=0,L=0,R=1,bad=[],steps=0;
 for(let b=1;b<=K;b++){for(let u of w)M=Math.max(M,tau(u));L+=M;pads[b]=L;
  let next=new Set;for(let u of w)for(let v of lifts(u))if(v!=="0")next.add(v);w=[...next];data[b]={w,x};
  let a=audit(b,w,x);R+=a.n;steps+=a.steps;if(a.bad.length)bad.push([b,a.bad]);
  if(b===29||b===38){let c=audit(b,w,old);console.log("old C",b,c.bad)}
  x^=(x<<1n)|(x<<2n);old^=(old<<1n)|(old<<2n)
 }
 let memo=new Map;
 function maxWidth(k){let W=0,who=null;for(let b=k;b>=2&&b-1>W;b--){let a=memo.get(b);if(!a){a=audit(b,data[b].w,data[b].x,true);memo.set(b,a)}if(a.max>W){W=a.max;who={b,phase:a.which}}}return {k,W,who}}
 let k=K,chain=[],width=1+pads[K];while(k>=2){let a=maxWidth(k);if(a.W>=k||a.W===1)throw Error("unsafe or not shrinking");chain.push(a);width+=D.length+2*K-2;if(a.W>=2)width+=pads[a.W];k=a.W}
 return {K,R,bad,steps,prefix:pads[K],chain,width}
}
console.log(verify(1536));
```

## Three fresh archive transfers

* [Layered tournament engine](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/04-computation/layered_tournament.py) explicitly keeps the vertex-addition layers and permits equality comparison to stop on the first differing layer rather than reading a full aggregate. Here the physically ordered stack makes terminal pruning equally exact, with each active group retaining named phases.
* [S197 independently audited induced pruning](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/session197/induced-pruning-audit/INDUCED_PRUNING_REVIEW.md) uses actual induced monotonicity to rule out entire prefix continuations and verifies the capped search independently. The nonzero terminal lower layer is our monotone witness of impossibility; higher layers cannot invalidate it.
* [Third fresh square join marked ternary prefix guard](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/collatz-third-square-join-marked-prefix-congruence.md) proves the exact point past which additional ternary digits cannot veto a new suffix. The full right-tip phase coincidence exhibits the same logical limit here: extending an already-shared finite filter cannot establish realizability. This is a structural analogy, not a reduction of Collatz.

The remaining genuine problem is a uniform exclusion of new bad births of D (or a truly all-depth safe selector with unchanged references). A finite fence and an exact shrinking envelope do not independently imply a Rule30 center-column prize.
