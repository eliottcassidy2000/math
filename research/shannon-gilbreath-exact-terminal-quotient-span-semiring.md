# Exact terminal quotient of a gap simplex, with no lost span information

Combines the [nine-gap endpoint-span](https://github.com/eliottcassidy2000/math/blob/855afdf7eaea84c74c638dd573baf7a2b71cc76c/research/shannon-gilbreath-nine-gap-span-and-three-wheel.md) with [Weil's universal binary suffix](https://github.com/eliottcassidy2000/math/blob/8b0114214271e1106387a898f2ed0789f6bc6fbf/research/weil-gilbreath-empty-cut-is-universal-binary-suffix.md). The same staircase intertwining identity is a genuine exact quotient of the hypothetical simplex.

Let T(v) denote the vector of leftmost iterated absolute differences of an integer row v of length k; T(v)_j is the apex of v's first j+1 inputs. If an old driver b is swept past v, D_b(v)=Δ(b,v). For c=T(v), put y_0=b and y_(j+1)=|c_j−y_j|. Then T(D_b(v))=(y_1,...,y_k). Indeed the left edge of (b,v) begins with b and its successive values satisfy this fold with the neighboring old left edge. Therefore the quotient T is **exact for all k terminal exits after any sequence of old driver sweeps**, even nonbinary drivers. If two v have the same T, no later old-driver word can distinguish them by those k exits. Conversely at zero sweeps T itself is the observed list, so the equivalence is maximal for the full numerical exit list, not just its threshold indicator.

## Build the quotient by right-to-left currying

If constructing the incoming vector by prepending an input x to a suffix with T=c, the new T is (x,y_1,...,y_k) by the identical fold with b=x. Thus adding one input depends only on the old quotient, not its hidden representative. Attach to each quotient state its exact set A(c) of attainable total spans. Prepending x shifts A(c) by x. If several histories yield the same new quotient, take the union of their span sets. This is an exact semiring transport: union over alternative representatives, shifts on each step, and no independent rechoice of a shared state. For an upper-bound-only simplex it is sufficient to keep min A(c), but a pinned endpoint needs the entire span support. A small span uses literal bitsets, larger span uses arbitrary integers or sparse sets.

The same recurrence can keep a wheel without storing point histories: fix the final endpoint q. When constructing backwards with suffix total s, prepending gap x creates the preceding endpoint q−2(s+x). Retain just the bits s for which this new endpoint satisfies the guard. Intermediate endpoints already checked remain checked. This is a conditional shift on the same support bitset, not a fresh choice of span. For variable capped endpoint, run the pinned construction at each permitted endpoint or attach its residue to the state. Thus this directly couples exact CRT, span and final exits.

## Exact nine-gap failure spectrum at prime199

There are C(29,9)=10,015,005 positive nine-gap vectors with total ≤29. The quotient merges them into **924,019** states (10.84-fold reduction) with exact span bitsets. Precisely **37** of these states fail after the actual old edge through prime199. The attainable failing spans are exactly {27,28,29}: all vectors of total≤26 are safe. At pinned span29, there are 508,855 attainable quotient states of which 28 fail. These are state counts, not counts of input vectors. The previous sharp witness therefore gives not merely a counterexample at29 but an exact minimum failing budget27 for the nine-gap case at this prefix.

State counts by partial length (only retain histories that still have enough budget for the remaining positive inputs):
```json
[1,21,198,1180,5284,18837,58011,158809,403088,924019]
```

## Replay

```js
function quotientMasks(K,S){if(S>30)throw Error("small mask only");let states=new Map([["",1]]),sizes=[1],trans=[0];
 for(let k=1;k<=K;k++){const next=new Map();let nn=0,lim=S-(K-k),mask=(2**(lim+1)-1)>>>0;
 for(let [c,m] of states){let min=31-Math.clz32(m&-m),hi=lim-min;for(let x=1;x<=hi;x++){let b=x,a=[x];for(let j=0;j<c.length;j++){b=Math.abs(b-c.charCodeAt(j));a.push(b)}let key=String.fromCharCode(...a),bits=(m<<x)&mask,old=next.get(key)||0;next.set(key,old|bits);nn++;}}
 states=next;sizes.push(states.size);trans.push(nn);}
 return {states,sizes,trans};
}
function transport(c,d){let a=Array.from(c,x=>x.charCodeAt(0));for(let b of d){let y=b;for(let k=0;k<a.length;k++){y=Math.abs(a[k]-y);a[k]=y;}}return a;}

const edge=[1,1,0,3,0,1,0,0,0,1,0,1,0,1,1,1,1,0,0,1,0,0,1,1,1,0,1,0,0,0,1,0,0,0,0,0,0,1,0,1,0,1,0,1];
const R=quotientMasks(9,29);
let bad=0,badMask=0,badPinned=0,crt=0;
for(let [c,m] of R.states){let a=transport(c,edge);if(a.some(x=>x>1)){bad++;badMask|=m;badPinned+=(m>>>29)&1;}crt+=(m>>>29)&1;}
if(R.states.size!==924019||bad!==37||badPinned!==28||crt!==508855||Array.from({length:30},(_,i)=>i).filter(i=>badMask>>>i&1).join()!=="27,28,29")throw Error("quotient census");
```
This is an exact deterministic marked-state theorem. No prime-side infinite bound follows without an actual rolling recharge argument.
