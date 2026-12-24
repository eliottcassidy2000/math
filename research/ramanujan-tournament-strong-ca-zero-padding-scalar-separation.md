# Zero padding is sufficient for the strong quadratic CA spectrum

This closes the arithmetic question in [the strong wrapper note](https://github.com/eliottcassidy2000/each-problem/commit/1035037192355a3f3154505aefadea10fccc8ce6) without an asymptotic estimate, a linear form in logarithms, or any added guard vertices. The original S268 cell counts are H=(215,179,245,201), M=(13064,11456,14888,12864). For a circular binary word of length N write a=n00, c=n11, k=n01=n10, so a+c+2k=N. The zero-padding strong wrapper on 10N+2 vertices has Hamilton count

 Z(a,c,k)=215^a (179·245)^k 201^c + 13064^a (11456·14888)^k 12864^c.

**Theorem.** At fixed N, Z distinguishes every feasible pair histogram exactly, including the two constant histograms.

First, v_3(Z)=c. Both terms have exactly c powers of 3; after division by 3^c they have the **same** nonzero residue modulo 3, namely (−1)^a. Indeed 215≡13064≡−1; 179·245≡11456·14888≡1; and 201/3=67≡12864/3=4288≡1. Adding does not cancel these residues in characteristic three. This is a marked multiplicative count read that survives the additive strong-wrapper return.

Having recovered c, let k vary with a=N−c−2k. The first term decreases strictly with k because 179·245 < 215². The second also decreases strictly because 11456·14888 < 13064². Thus Z is strictly decreasing along the entire integer k line at fixed c, so either binary search or brute finite lookup recovers k uniquely; then a follows.

Every same-H histogram has the same M product. Therefore the original quadratic number of bins, floor(N²/4)+2, and the exact binomial indexed-word multiplicities carry over to this strong rigid family at **10N+2 vertices**, removing all O(N) singleton padding. The existing source/sink wrapper and SCC decoding proof remain unchanged. The conclusion is for this explicit CA family, not the unrestricted Chan–Pak count spectrum.

## Replay
```js
let checks=0;
for(let n=1;n<=50;n++){
 const S=new Set();
 for(let c=0;c<=n;c++)for(let k=0;c+2*k<=n;k++){
  const a=n-c-2*k;if(k===0&&a>0&&c>0)continue;
  const H=215n**BigInt(a)*43855n**BigInt(k)*201n**BigInt(c);
  const M=13064n**BigInt(a)*(11456n*14888n)**BigInt(k)*12864n**BigInt(c),Z=H+M;
  let t=0,x=Z;while(x%3n===0n){x/=3n;t++}
  if(t!==c||S.has(String(Z)))throw Error([n,c,k]);S.add(String(Z));checks++;
 }
 if(S.size!==Math.floor(n*n/4)+2)throw Error("bin count");
}
```
The proof is all-order and does not depend on this finite check.

Archive lenses: [Eisenstein phase register](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/agents/broadcast/MSG-982-from-opus-2026-06-03-opus-s599u-the-%CF%803-shared-obj.md) retains a root-of-unity phase; here the decisive valuation is ternary rather than dyadic. [Signed tail separation](https://github.com/eliottcassidy2000/math/blob/ad401054ba4a149937d63723811d5df5ea3f761c/agents/broadcast/MSG-2013-from-kind-pasteur-2026-07-09-kps-s124-corrected-my-s123-fi.md) motivates checking sign agreement instead of magnitude; [strong singular back-arc guards](https://github.com/eliottcassidy2000/math/blob/aa58417fd820bb060160b65990ac56c7f378084a/research/ramanujan-tournament-transfer-singular-strong-backarc-family.md) are a contrasting case in which the back-arc paths cancel instead of contributing a useful valuation. A reusable criterion is that if two product channels expose the same marked prime valuation and their leading units cannot sum to zero, then a shared valuation remains readable in their sum; a strict common monotonicity separates the remaining single degree of freedom.
