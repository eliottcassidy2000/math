# Powers-of-two zoom: finite exact online horizon and preview separation

In the raw tape [doubling inverse](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md), let B be the coarse alphabet maximum and C=2B-2 the raw cap. [Hadamard's constant pair-distance obstruction](https://github.com/eliottcassidy2000/math/blob/a04dc98802be8a8187c0ed90b7fae1e473e322a5/research/hadamard-gilbreath-nonbinary-zoom-odd-factor-universal-carrier.md) excludes a fixed-distance carrier at dyadic B. Does freeing the distance help an online player?

**Finite exact results.** Allow the entire raw pair (a,b) to be chosen, and the next raw pair to depend on every observed symbol. Without seeing future coarse symbols, there is *no* infinite online strategy at C=2B-2 for B=4,8,16,32,64,128,256. The initial pair may be arbitrary but must be selected before the adversary presents its first symbol. The exact maximum guaranteed number of interior reads before failure is k for each tested B=2^k. This is not an assertion for untested k.

In the preview game the actor may choose the next pair after seeing the current symbol and ell further symbols. The first raw pair must work before any symbol is presented (a stronger initial requirement for positive results). At B=4 and B=16 one-step preview **does** admit an infinite strategy, from respectively 4 and 20 raw initial pairs that work for every initial buffer. But at B=8 even three future symbols fail; indeed every possible state and buffer is losing, including under a relaxed start chosen with the buffer already known. At B=32 one-step preview is also insufficient.

This separates finite-word existence (known for B=4 and B=8 at this cap) from online existence, and shows that minimum required preview need not increase monotonically among successive tested powers of two. It imposes no uniform cap on actual consecutive primes.

## Exact elimination

For a raw pair (a,b) set d=|a-b|. For coarse q the cross difference must be u=d+q or d-q in [0,C], hence next first entry c=b+u or b-u. The next pair distance must be v=u+q or u-q, hence next second entry d'=c+v or c-v. Retain only actual entries in [0,C]. This enumerates every successor and no spurious one.

For zero preview, start with every raw pair, and repeatedly delete a pair if some q has no successor in the previous set. At round j precisely the states guaranteeing j further interior reads survive, by induction on j. An empty set shows failure for every initial pair within j reads, while a nonempty fixed point gives a memoryless online policy.

With ell>=1, store a pending word w of ell symbols, whose first symbol is the one to consume. Reveal a new symbol z, so the actor chooses its new raw pair knowing all ell future symbols. The next pending word is the tail of w followed by z. The update retains (pair,w) iff for *every* z there is a legal successor in the previous set at that next word. Finite descending iteration computes the winning region for all horizons. Taking a fixed pair whose row contains all buffers gives an initial strategy with no initial-symbol dependence. No physical state redefinition is allowed.

Here are the zero-preview survivor counts by elimination round:
```
B=4:   20,10,0
B=8:   100,34,8,0
B=16:  432,158,24,16,0
B=32:  1804,622,92,48,32,0
B=64:  7360,2530,332,176,96,64,0
B=128: 29740,10046,1224,636,352,192,128,0
B=256: 119552,40366,4632,2352,1252,704,384,256,0
```
The advance observation matches the number of nonempty rounds, not the much longer offline extinction word in one fixed distance. The adversary here can choose its next symbol after seeing a pair, so the statements cannot refute offline universality.

## Replay (JavaScript)

```js
function game(B,ell){
 let n=2*B-1,N=n*n,R=B+1,H=R**ell,T=ell?H/R:0;
 let tr=Array.from({length:N},(_,i)=>Array.from({length:R},(_,q)=>{
  let a=Math.floor(i/n),b=i%n,d0=Math.abs(a-b),set=new Set();
  for(let u of [d0+q,d0-q])if(u>=0&&u<n)
   for(let c of [b+u,b-u])if(c>=0&&c<n)
    for(let v of [u+q,u-q])if(v>=0&&v<n)
     for(let d of [c+v,c-v])if(d>=0&&d<n)set.add(c*n+d);
  return [...set]
 }));
 let g=new Uint8Array(N*H).fill(1),counts=[];
 for(;;){
  let h=new Uint8Array(N*H),cnt=0;
  for(let i=0;i<N;i++)for(let w=0;w<H;w++){
   let ix=i*H+w;if(!g[ix])continue;
   let ok=true;
   if(!ell){
    for(let q=0;q<R;q++)if(!tr[i][q].some(j=>g[j])){ok=false;break}
   }else{
    let q=Math.floor(w/T),tail=(w%T)*R;
    for(let z=0;z<R;z++)if(!tr[i][q].some(j=>g[j*H+tail+z])){
     ok=false;break
    }
   }
   h[ix]=+ok;cnt+=+ok
  }
  counts.push(cnt);
  if(h.every((a,i)=>a===g[i]))break;
  g=h
 }
 return {counts,fixed:Array.from({length:N},(_,i)=>
   g.subarray(i*H,(i+1)*H).every(Boolean)).filter(Boolean).length}
}
// For larger zero-preview cases stream transitions instead of materializing tr.
for(let B of [4,8,16,32])console.log(B,0,game(B,0));
for(let [B,ell] of [[4,1],[16,1],[8,1],[8,2],[8,3],[32,1]])
 console.log(B,ell,game(B,ell));
```

The larger zero-preview runs used this same transition enumeration without allocating the arrays; both implementations agree on overlapping B.

## Distinct archive ideas

- [Finite-board Snaky type theorem](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/nim39_fraction_dynamics_20261210/FINITE-BOARD.md) motivates preserving both players' legal replies in the horizon recursion, instead of testing one arbitrary input word.
- [Session 159 overlapping-cycle tournament transfer](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/session159_constructions_20261103/transfer_knots/NOTE.md) warns against an undersized transfer: the old two-state approximation fails, just as a raw distance alone need not encode the full position.
- [Prime Rule 90 finite-state preview threshold](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/gilbreath-prime-parity-sharp-finite-state-lookahead.md) separates prediction with incomplete input from posthoc reconstruction; here the distinction is made explicit by a pending-symbol register.

Next: obtain a symbolic explanation of the k-round survival pattern at dyadic B, or find a finite preview strategy at B=8. Neither this nor the earlier fixed-distance census excludes other offline lifts.
