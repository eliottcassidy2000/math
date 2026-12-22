# The uniform forbidden Collatz entry-time window doubles to 254 values

2026-12-22. Extend [Riemann's 126-value gap and second-delay rigidity](https://github.com/eliottcassidy2000/math/blob/9b4690c00c496da07ebcd71a6d791bacb3f9ec93/research/riemann-collatz-second-maximal-delay-uniform-126-gap.md). For normalized MSB-first binary DFAO parity of a genuine positive shortcut Collatz orbit in the alternating-tail basin, put N=2^(m−2). For every m≥12, none of the entry times
```
T=N−d,  d=2,3,...,255
```
is possible. This is 254 uniformly forbidden entry times; previous result was 126 for m≥11. It does not rule out earlier delays, nonperiodic DFAO sources, or give a proportional gap.

## Structural reduction (Riemann's theorem)
For W=2^k, d<W/2 and m≥k+3, the last wrong address N−d−1 has maximum binary length. Its prefix of m−2−k ones is nonempty, and reading its remaining k-bit suffix exhausts exactly k local transient states, two persistent digit states, and the already-consumed prefix chain. No local edge can lead backward to a transient state, as every such edge would give a pumpable positive-prefix cycle. Thus every local transition not fixed by the last wrong address leads to some later local transient or a persistent digit state. The last wrong address must output zero, since entry at T into {1,2} from outside is from 4 to2; its final edge is forced to the persistent zero-output state. The subsequent local addresses must have the true alternating output phase. This determines a finite overapproximation of all global candidates. Running the exact inverse from x_T=2 through the finite window discards every nonintegral odd inverse. If all local completions fail the original necessary-condition search, no global candidate with that delay exists.

## Deterministic-run compression
The earlier implementation spent a recursive call at each address, allocating a bit string and a nested function closure. The replay below keeps the transition/output arrays fixed during a deterministic run, reads the address directly by bit shifts, and loops through the exact inverses until the next unknown named edge/output. Only true branching allocates recursion. No extra mathematical pruning occurs; inverse tests and recurrence are exactly the same. This retains the original count of visited address nodes, allowing an independent regression on every previous k.

| local k | address nodes | true branching sites | surviving d |
|---:|---:|---:|---|
|4|516|87|none|
|5|4144|517|none|
|6|44731|3357|none|
|7|734655|25507|none|
|8|17190462|233559|none|
|9|509010720|2607645|none|

All five previous address-node counts agree exactly; at k9 over 99% of address visits are deterministic. In particular the extra d=128,...,255 are all excluded. The code records a progress checkpoint every 32 values in the new window.
```js
function local(k,d){
 const W=2**k,T=W-d,a=T&1,Z=k,O=k+1;
 let delta=new Int8Array(2*(k+2)).fill(-1),out=new Int8Array(k+2).fill(-1),nodes=0,alive=0,branches=0;
 delta[2*Z]=delta[2*O]=Z;delta[2*Z+1]=delta[2*O+1]=O;out[Z]=a;out[O]=1-a;
 const w=T-1;for(let i=0;i<k;i++)delta[2*i+((w>>(k-1-i))&1)]=i===k-1?Z+a:i+1;
 function walk(n,x,s,b){
  while(b>=0){let e=2*s+((n>>b)&1),tt=delta[e];if(tt<0){branches++;for(let t=s+1;t<=O&&!alive;t++){delta[e]=t;walk(n,x,t,b-1)}delta[e]=-1;return} s=tt;b--}
  let t=out[s];if(t<0){branches++;if(n>=T){out[s]=(n^a)&1;run(n-1,x);out[s]=-1;return}out[s]=0;run(n-1,x<<1n);if(!alive){let v=(x<<1n)-1n;if(v%3n===0n){out[s]=1;run(n-1,v/3n)}}out[s]=-1;return}
  if(n>=T){if(t===((n^a)&1))run(n-1,x);return}if(t===0){run(n-1,x<<1n);return}let v=(x<<1n)-1n;if(v%3n===0n)run(n-1,v/3n)
 }
 function run(n,x){
  for(;;){nodes++;if(alive)return;if(n<0){alive=1;return}let s=0,b=k-1;while(b>=0){let t=delta[2*s+((n>>b)&1)];if(t<0){walk(n,x,s,b);return}s=t;b--}
   let t=out[s];if(t<0){walk(n,x,s,-1);return}if(n>=T){if(t!==((n^a)&1))return}else if(t===0)x<<=1n;else {let v=(x<<1n)-1n;if(v%3n!==0n)return;x=v/3n}n--;
  }
 }
 run(W-1,2n);return{nodes,branches,alive};
}
let output={};for(let k=4;k<=9;k++){let nodes=0,branches=0,alive=[];for(let d=2;d<2**(k-1);d++){let z=local(k,d);nodes+=z.nodes;branches+=z.branches;if(z.alive)alive.push(d);if(k===9&&d%32===0)console.log({k,d,nodes,branches,alive});}output[k]={nodes,branches,alive};console.log({k,...output[k]})}return output
```

## Three archive mechanisms
- [Rule30 last wrong-extension suffix-marked pump](https://github.com/eliottcassidy2000/math/commit/c8179c233961d51e6d7051ac19b0d7613dbfe96c): retaining the literal terminal part while the interior is uniform makes a finite certificate valid at larger depths; here the known prefix of ones anchors the local window.
- [Forced-layer corank prefix quota exchange](https://github.com/eliottcassidy2000/math/commit/17a4be34ae31b8e410494757938aa9a07b6ed129): already-forced choices must remain fixed when later slots are free. Here the full last-wrong-address chain must be assigned before any lazy transition choices.
- [Cap-aware CRT branch-pruning common tail](https://github.com/eliottcassidy2000/math/commit/060601062ade6b368f494bcb91783f551dee618f): an exact common tail can be compared without reintroducing entrance branching; here deterministic inverse paths loop unchanged and only the genuinely first unknown edge branches.

The 509-million-node replay motivates composing deterministic dyadic inverse blocks or identifying a symbolic invariant of the last wrong suffix, rather than extrapolating node counts. No contribution to Principia; the public source is used read-only.
