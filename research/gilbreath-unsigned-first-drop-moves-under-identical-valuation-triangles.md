# Actual consecutive primes move the unsigned first drop with the whole valuation triangle fixed

Take half-gaps of odd consecutive primes, and iterate `D(h)_i=|h_(i+1)−h_i|`. Read the left edge from depth 0 forward. Call its first strict decrease the first drop. The [signed histogram result](https://github.com/eliottcassidy2000/math/blob/6a6a0efce0b625175ecb6799dbecd826ce302a4f/research/gilbreath-mixed-signed-packet-depth-profile-recovers-valuation-histogram.md) does not determine this unsigned quantity.

Two genuine consecutive-prime windows show the distinction at the smallest possible width **under these endpoint controls**:
```
45179, 45181, 45191, 45197, 45233, 45247
116189, 116191, 116201, 116239, 116243, 116257

half-gaps [1,5, 3,18,7] → left edge [1,4, 2,11,2], first drop at 2
half-gaps [1,5,19, 2,7] → left edge [1,4,10, 7,2], first drop at 3
```
Both first drops are to positive values, not zeros. The first two and last half-gaps agree literally; both windows have span 68. Their top half-gap rows agree mod 8 and every cell in the two triangles has exactly the same 2-adic valuation, not merely the same parity:
```
0 0 0 1 0
 2 1 0 0
  1 0 2
   0 0
    1
```
In particular the entire Pascal parity strip, and every histogram of block endpoint lengths extracted from that common strip, are identical. The signed transitions between neighboring top gap values also agree in valuation individually (the absolute first row above). Only two top cells change, by +16 and −16. Four top gaps cannot give a pair under these endpoint controls: the first two entries, the last entry, and the sum determine the one remaining entry. Five is therefore width-minimal, not claimed to be position-minimal among primes.

## Arbitrary precision and arbitrary first-drop locations for positive integer tapes

For integers `2≤d<e≤m−2` and any `s>m`, choose an integer `a≡3 mod 4` with `a>2^(s+m)`. On sites 0…m start from `h_i=a·2^i−1`. In the first tape subtract `2^s` at site d and add it at site m−1; in the second use site e and the same compensation. The first two and last cells and total sums agree. Every signed forward difference of the baseline of order at least one is `a·2^i` at site i. No signed comparison changes sign under the perturbations, since their effect in depth r is at most `2^(s+r)`. Consequently the absolute triangles are congruent cellwise modulo `2^s` and preserve all the baseline valuations, as every baseline cell has valuation below s (at depth zero only the first cell is even, of valuation one). Nevertheless the first signed left-edge change from a is exactly `−2^s` at depth d or e, respectively. The first strict absolute drop is exactly there; at depth one the edge first rose from a−1 to a. This family is synthetic; it does not assert simultaneous primality at arbitrary depth.

The construction uses the [first-hit-versus-later-join distinction](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md), the [marked local jets atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and the [endpoint rank versus positivity separation](https://github.com/eliottcassidy2000/math/blob/8e76e8ef7c5b258482a862b30132800190bb597a/research/fermat-lonely-runner-shifted-crt-window-smith-and-endpoint-pins.md). The operation is a real carry through a finite causal cone: keep the shared residues and valuation labels but change the least hidden magnitude that reaches the boundary. The prime windows start far to the right of 2, so none of this asserts a deviation from Gilbreath's leading wall.

```js
const pp=[[45179,45181,45191,45197,45233,45247],[116189,116191,116201,116239,116243,116257]];
const isp=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;};
const tri=a=>{let R=[a];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));R.push(a);}return R;};
const v2=n=>{if(!n)return Infinity;let v=0;while(n%2===0){v++;n/=2;}return v;};
const T=pp.map(P=>{
 let Q=[];for(let i=P[0];i<=P.at(-1);i++)if(isp(i))Q.push(i);
 if(Q.join()!==P.join())throw Error("not consecutive");
 return tri(P.slice(1).map((p,i)=>(p-P[i])/2));
});
if(T[0][0].some((x,i)=>(x-T[1][0][i])%8))throw Error("mod 8");
if(T[0].some((r,i)=>r.some((x,j)=>v2(x)!==v2(T[1][i][j]))))throw Error("valuation");
const t=T.map(R=>R.findIndex((a,i)=>i>0&&a[0]<R[i-1][0]));
if(t.join()!=="2,3")throw Error("drop");
```
