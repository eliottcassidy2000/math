# Exact erased-multinomial carry cost at spacing p+1

Fermat's [split-distance theorem](https://github.com/eliottcassidy2000/math/commit/9af8486a845d0ee1b1ade150d82f869461bb3f18) reformulates the erased multinomial gcd valuation as a digit-splitting minimum, and the [last-split classification](https://github.com/eliottcassidy2000/math/commit/cefcc2ed894a4602ade822aeaa4f75599c345d22) settles the coarse boundary. The antipodal spacing has a closed answer at **all** depths, including when p divides the row.

Let p be prime, d=p+1, d divide N, and 2≤r≤N/d. Let V be the p-adic valuation of the gcd of the multinomials N!/(k₁!⋯kᵣ!) over positive multiples kᵢ of d summing to N. In the base-p digit multiset of N let x and y count tokens at even and odd exponent, respectively. Define
```
B = |x-y|/(p+1),
G = min(x,y)+B,
k = max(0, ceil((r-G)/(p-1))).
```
Then **V = 2k − min(k,B)**. There are B one-split gains available first and subsequent gains cost a pair of splits. Here a gain means increasing the maximal number of packets by p−1, not increasing the arity by exactly one. For example row 128 at p=3, spacing 4, has valuation 5 for 7 or 8 pieces and 29 for 32 pieces.

## Lower bound: the full packet maximum from two colors

Modulo d, the two kinds of token are +1 and −1. Every minimal zero-sum packet is a mixed pair or d copies of one color: any longer mixed packet contains a proper mixed pair, and a monochromatic primitive packet has length d. Matching opposite colors first and grouping the excess into d's realizes the maximum G. In detail any minimal-packet decomposition with u mixed pairs has u+(x+y−2u)/d packets, increasing in u since d≥3. Any decomposition attaining G can be coarsened to exactly r packets whenever G≥r.

Let D=(x−y)/d denote the *signed* initial difference. After O splits of odd-level tokens and A splits of even-level tokens, the signed difference is D+O−A and the total number of tokens is x+y+(p−1)(O+A). The packet maximum is therefore
```
G + (p−1) min(O+max(D,0), A+max(-D,0)).
```
To reach r requires A≥max(0,k−max(−D,0)) and O≥max(0,k−max(D,0)), whose sum is the stated bound.

The split characterization can also be obtained directly: the multinomial valuation is (Σ sₚ(kᵢ)−sₚ(N))/(p−1). Carry the digits of the parts to obtain the canonical digits of N and reverse the carries. Conversely a global refinement assigned to packets gives parts whose digit sums can only decrease if packets are carried internally. Thus the minimum in either direction agrees.

## Upper bound: those two split counts are feasible

If D>0, take min(k,D) even splits before pairing. There are at least x−(p−1)≥(p+1)D−(p−1)≥D even-level nonunit tokens initially: there are at most p−1 canonical unit tokens. Split distinct original nonunits. If D<0, take min(k,−D) odd splits; all y initial odd tokens are nonunits and y≥(p+1)|D|. If k≤B, this already suffices.

Otherwise the signs now balance. Execute opposite-parity pairs:
* If an even nonunit is available, split it and then split one of its newly created odd children. An even nonunit has exponent at least 2, so that child is splittable.
* If no even nonunit is available but an odd token of exponent ≥3 is, split it and then split one of its newly created even children.

Each pair keeps D=0 and increases the packet count by p−1. If neither move is available, the only remaining nonunits have exponent 1. Splitting them changes D from 0 upwards and does not increase the packet count by the formula (only O increases). After splitting them all, the actual packet maximum is N/d, so it must already have been N/d when pairing stopped. Thus the greedy process cannot stop before realizing the desired r. It uses only the two lower-bound split counts.

This is a finite marked packet / pants computation, not an absolute shtuka, and d=p+1 is essential in the clean gain formula. For proper divisors of p+1, local colors still collapse to ±1, but a split takes a larger signed-difference step; the above balanced-pair cost does not automatically apply.

## Archive draws

* [Prime-power Frobenius probes](https://github.com/eliottcassidy2000/math/commit/4503a5c7965de59760f625d13e15354964051d1e): reduce the read to the exact residue orbit (here the two colors), but check whether all coarse transitions lift.
* [Alternating-matching observer banks](https://github.com/eliottcassidy2000/math/commit/26085d5160cc26ccff29cd6af04ce8caf9bb1376): realize competing parity demands with a two-move augmentation generating its own second move.
* [Linear OCF coefficient reduction](https://github.com/eliottcassidy2000/math/commit/81f49e30bc2829038c26f3a045f554490e688e4f): isolate the signed linear charge before taking the absolute-value bottleneck. This is a bookkeeping analogy, not a transfer of a tournament identity.

## Independent exact replay

Direct factorial-valuation dynamic programming over all arities and rows ≤500, p≤37 (29,298 checks; largest valuation checked 326).

```js
function V(N,p,r){
 let x=0,y=0,j=0;
 for(let n=N;n;n=Math.floor(n/p),j++)if(j%2)y+=n%p;else x+=n%p;
 const B=Math.abs(x-y)/(p+1);
 if(!Number.isInteger(B))throw Error("bad spacing");
 const G=Math.min(x,y)+B, k=Math.max(0,Math.ceil((r-G)/(p-1)));
 return 2*k-Math.min(k,B);
}
let checks=0, max=0, examples=[];
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37]){
 const d=p+1;
 const fact=Array(501).fill(0);
 for(let i=1;i<fact.length;i++){let v=0;for(let t=i;t%p===0;t/=p)v++;fact[i]=fact[i-1]+v;}
 const len=Math.floor(500/d);
 let dp=Array.from({length:len+1},(_,i)=>i?fact[i*d]:-Infinity);
 for(let r=2;r<=len;r++){
  const ndp=Array(len+1).fill(-Infinity);
  for(let i=r;i<=len;i++)for(let j=1;j<=i-r+1;j++)ndp[i]=Math.max(ndp[i],fact[j*d]+dp[i-j]);
  dp=ndp;
  for(let i=r;i<=len;i++){const n=i*d, v=fact[n]-dp[i], w=V(n,p,r);
   if(v!==w)throw Error([n,p,r,v,w]);checks++;max=Math.max(max,w);}
 }
}
for(const [N,p,rs] of [[16,3,[2,3,4]],[128,3,[2,7,8,32]],[126,5,[2,3,7,21]],[240,2,[10,30,80]]])examples.push([N,p,rs.map(r=>[r,V(N,p,r)])]);
({checks,max,examples});
```
