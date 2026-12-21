# An optimal dyadic Gilbreath address bank for one lie and one erasure

For a full even-parity phase fibre of width h=2^k with k≥2, when later rows of a lane of length 2h−1 are allowed, **h+k+1 reports** exactly recover the parity word with one erroneous bit and one announced erasure. The upper bound is a fixed bank; the lower bound holds even for arbitrary adaptive binary queries. In particular Weil's [128 actual-prime depth-25 lanes](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md) need exactly **12**. This extends [Hadamard's one-error dyadic address construction](https://github.com/eliottcassidy2000/math/blob/c64c8627208edc2d63227584abad0aafa8cf9ff6/research/hadamard-gilbreath-optimal-dyadic-phase-address-bank.md) and the four-phase erasure result. It does not recover integer magnitudes or assert completeness of other actual-prime fibres.

## The checks

Read the first h cells at base depth d. By the mod-two adjacent-difference identity, the report at depth d+t, position s, sums the phases whose indexes are s+j mod h with j a binary submask of t. For j=1,...,k let W_j be the square wave on phase addresses supported on the first half of each period 2^j. Then W_j is the probe with t_j=h−1−2^(j−1), s=0: the submask condition says exactly that binary bit j−1 is zero.

For j≥2 let V_j be W_j shifted right by 2^(j−2), obtained at position 2^(j−2) of the same row. The two shifted half-intervals overlap in one quarter, and their symmetric difference is exactly W_(j−1). Take these k+1 higher-row probes:
```
W_k, V_k, V_(k−1), ..., V_2, W_1.
```
Since W_j+V_j=W_(j−1), their sum is zero, and their span contains every W_j. Thus the column address of each phase is distinct and every address has even parity, so two phase addresses differ in at least two check coordinates. Every nonzero even phase difference either changes exactly two base bits and at least two checks, or changes at least four base bits. The fixed transcript has distance at least four. All positions are physically present: t+s≤h−1, so the original lane of length 2h−1 suffices. The checks are distinct physical cells.

At h=8, d=25 the four higher reads are (28,0), (28,2), (30,1), and (31,0), using zero-based positions. For h=4 the checks reduce to two adjacent XORs and one stride-two XOR.

## Lower bound

An adversary announces an erasure on the first query. With q further reports, a given phase word has q+1 possible transcripts under at most one wrong bit, even for adaptive binary queries: fix the unique error location or no error, and transcripts with different error locations first differ where exactly one incurs its error. Pad shorter paths to q. The fibre has 2^(h−1) states, so disjoint decoding requires 2^(h−1)(q+1)≤2^q. At q=h+k−1 the inequality would require h+k≤h, impossible. Therefore there must be at least h+k reports after the first erasure. The fixed bank achieves the bound.

## Replay of the distance check

```js
for(let k=2;k<=4;k++){
 const h=2**k,probes=[];
 for(let j=k;j>=2;j--){
  let t=h-1-2**(j-1);
  if(j===k)probes.push([t,0]);
  probes.push([t,2**(j-2)]);
 }
 probes.push([h-2,0]);
 const mask=(t,s)=>{let a=0;for(let u=0;u<=t;u++)if((u&t)===u)a^=1<<((s+u)%h);return a};
 const checks=probes.map(p=>mask(...p));
 const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c};
 let d=Infinity;
 for(let x=1;x<2**h;x++)if(wt(x)%2===0)
  d=Math.min(d,wt(x)+checks.reduce((a,c)=>a+(wt(c&x)%2),0));
 if(d!==4||checks.reduce((a,c)=>a^c,0)!==0)throw Error("distance");
 console.log(h,h+probes.length,d,probes);
}
```
