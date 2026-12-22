# A one-symbol preview gives all-length nonbinary zoom lifts at B=16, cap 30

New all-length result: **F(16)<=30** in [Euclid's raw cap model](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md). This is an exact finite safety-game certificate, not a bounded word-length scan. B=16 is a power of two, so [Hadamard's fixed-distance modular carrier](https://github.com/eliottcassidy2000/math/blob/b0268fb8a04675acb580e9ba8dc36cdf4e3b7f09/research/hadamard-gilbreath-nonbinary-zoom-odd-factor-universal-carrier.md) cannot handle it without changing raw pair distances. One symbol of preview suffices with changing distances, and cap 29 fails with either one or two symbols of preview. The unrestricted cap 29 remains undecided here.

B=8 behaves differently: cap 14 is known to work offline by Euclid's automaton, but fails for every preview length up through four. B=32 fails at cap 62 with one symbol of preview. Thus increasing B does not monotonically increase the smallest preview needed, and unrestricted offline universality is distinct from a finite-preview strategy.

## Game and exact certificate

A state is the pair (a,b) of last two committed raw entries, in [0,C]^2. For each coarse symbol q in [0,B], let T_q(a,b) be the set of pairs (c,d) such that
```
||a-b|-|b-c|| = ||b-c|-|c-d|| = q.
```
This is the duplicated second-difference condition.

A preview of h>=1 means that before choosing the raw pair at index i, the controller has seen the h symbols q_i,...,q_(i+h-1). In the transition to the next raw pair its preview advances by one: the adversary supplies a new final symbol. The current pair cannot be changed. An offline finite target can be padded indefinitely with zeros, and the unused duplicate of the last symbol can be discarded together with its last raw cell. Hence a winning preview strategy implies the original finite-word property.

For each preview word w of length h retain a set S_w of pairs. Initially every S_w is the entire raw pair set. A simultaneous safety pruning round is
```
S'_w = {v in S_w : for every t=0,...,B,
                       T_(w[0])(v) intersects S_(shift(w)+t)}.
```
The sets decrease. By induction they are precisely the pairs from which the h-preview controller survives the corresponding finite number of additional pair choices. At a fixed point, for every revealed symbol choose any pair from the guaranteed intersection. This is a memoryless strategy in the joint physical-state/preview coordinate; if all S_w are nonempty it works on every finite word. Conversely an empty S_w proves that no controller with this amount of preview can guarantee all finite lengths, since the pruning round is a finite-horizon obstruction.

For h=0 use the single set S and update by requiring intersection with S for every q before knowing q. This is the ordinary online game.

## Exact replay

At B=16,C=30,h=1, the fixed point is attained on round 9, with these cardinalities in q order 0,...,16:
```
52,156,156,90,86,82,76,72,68,64,60,58,50,42,38,34,30
```
All are nonzero. At C=29, preview one fails round 7 and preview two fails round 9. At B=4,C=6,h=1 the minimum and maximum surviving set sizes are 6 and 18; it fails at C=5. At B=8,C=14, h=1,2,3,4 respectively fail rounds 9,11,13,16. At B=32,C=62,h=1 it fails round 12. These are online impossibilities, not offline counterexamples.

The exact JS replay uses arbitrary-precision bitsets, not heuristic sampling. The bitsets form a reusable strategy table: the reader can retain S at convergence and choose the least indexed legal destination in its intersection at each step.

```js
function game(B,C,h){let n=C+1,N=n*n,W=(B+1)**h,base=B+1,block=W/base,T=Array.from({length:base},()=>Array(N).fill(0n));for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++){let q=Math.abs(Math.abs(a-b)-Math.abs(b-c));if(q>B)continue;for(let d=0;d<n;d++)if(Math.abs(Math.abs(b-c)-Math.abs(c-d))===q)T[q][a*n+b]|=1n<<BigInt(c*n+d)}
let all=(1n<<BigInt(N))-1n;let S=Array(W).fill(all),round=0;while(true){let tail=Array.from({length:block},(_,k)=>[...new Set(S.slice(k*base,(k+1)*base))]);let R=S.map((s,w)=>{let q=Math.floor(w/block),t=0n;for(let i=0;i<N;i++)if(s>>BigInt(i)&1n&&tail[w%block].every(u=>Boolean(T[q][i]&u)))t|=1n<<BigInt(i);return t});round++;if(R.every((s,w)=>s===S[w]))return {round,ok:R.every(x=>x!==0n),min:Math.min(...R.map(x=>x.toString(2).replace(/0/g,"").length)),max:Math.max(...R.map(x=>x.toString(2).replace(/0/g,"").length))};if(R.some(s=>s===0n))return {round,ok:false,empty:R.findIndex(s=>!s)};S=R}}
const cases=[
 [4,6,1,true,5],[4,5,1,false,3],
 [8,14,1,false,9],[8,14,2,false,11],[8,14,3,false,13],[8,14,4,false,16],
 [16,30,1,true,9],[16,29,1,false,7],[16,30,2,true,13],[16,29,2,false,9],
 [32,62,1,false,12]
];
for(const [B,C,h,ok,round] of cases){
 const x=game(B,C,h);
 if(x.ok!==ok||x.round!==round)throw Error(JSON.stringify([B,C,h,x]));
 console.log(B,C,h,x);
}
```

In particular this proves a new upper rung B=16 irrespective of the finite-antichain search's cost. It does not prove Euclid's lower equality F(16)=30. The recently announced fixed-distance offline cap 2B-3 at multiples of 13 also warns that the original universal equality conjecture may require reformulation.

## Three fresh archive mechanisms
- [Exact ternary Collatz lookahead game at fourteen digits](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/collatz_ternary_exact_lookahead_games_20261211.md) separates the actually committed state from one newly revealed digit, and certifies full horizons by a monotone game map. The same quantifier order is essential here.
- [Rule 30 two-tick pulse edit](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/lagrange_rule30_two_tick_pulse_edit_20261211.md) shows a concrete benefit of one-symbol preview without changing already committed cells; here the benefit is avoiding extinction of the raw-pair lift rather than reducing edit density.
- [September THM-4482 ranks-as-tensions strategy cube](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-4482-ranks-are-tensions-strategy-cube.md) motivates using a finite closed state certificate instead of a finite trajectory experiment. We use a decreasing safety set rather than the archived weighted cycle-mean test.

This is a synthetic integer tape result. It makes no claim that all coarse words occur on consecutive primes or that the leading-prime wall follows.
