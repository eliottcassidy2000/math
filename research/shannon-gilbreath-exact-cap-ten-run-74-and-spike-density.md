# Exact 74-gap admissible cap-ten run and the uncapped-spike budget

This answers the global length version of [Gauss's uncapped single-spike obstruction](https://github.com/eliottcassidy2000/math/blob/b7f049629a4d73ba3cf3e424ca966e81608c72b4/research/gauss-gilbreath-one-spike-admissible-depth-63-64.md), and complements [Hadamard's binary seam ancestry](https://github.com/eliottcassidy2000/math/blob/cf12c51cbb15bcfebb6bf0091502b0de053d8c30/research/hadamard-gilbreath-one-spike-binary-seam-ancestry.md) and [Lagrange's bounded exception cooling](https://github.com/eliottcassidy2000/math/blob/04839b1928a44fbf14825568fecf59c176e8b920/research/lagrange-gilbreath-single-gap-twelve-height-four-cooling.md).

**Exact result.** The longest all-wheel admissible sequence of normalized positive half-gaps bounded by 5 (ordinary gaps at most 10) has 74 gaps. There are six normalized 74-gap words, three up to reversal, all of ordinary span 450. Of these, four become entirely binary at depth 10 and the other two at depth 15.

Consequently an all-wheel admissible word with at most k uncapped half-gaps has at most **75k+74 raw gaps**, exactly attainable in the admissibility model. In particular one uncapped gap can feed a cone only through depth 148; a deeper cone necessarily contains at least two uncapped gaps. For actual consecutive odd primes, every word of n half-gaps contains at least max(0,ceil((n-74)/75)) gaps above 10 in ordinary units. This is an unconditional density constraint for the high-source strip; it does not bound the heights of those sources or alone prove cooling.

## Wheel-chain proof and exact search

For each odd prime p, admissibility means the top half-offsets avoid at least one residue mod p. For the initial wheel W=3*5*7*11*13*17*19=4849845, CRT translates the set of all allowed positions to the ordinary reduced residue classes modulo W. Write the increasing reduced residues on the circle. Every gap between consecutive reduced residues exceeding 5 is an absolute barrier: a marked word with gaps <=5 can neither jump over it nor run outside its maximal chain between barriers. The longest raw chain on this wheel has 83 gaps (four attaining chains). Any admissible candidate is a subset of one full chain, so it suffices to retain maximal full chains.

To add a new wheel p, take each retained full chain of offsets and delete one residue class mod p. All relative residue choices are possible independently of the previous wheel by CRT. Split the remaining sequence wherever the gap exceeds 5, and translate each surviving maximal chain to start at zero. Every candidate survives as a subsequence of one of these chains if it survives that wheel. Conversely every retained full chain satisfies all previous wheels and the new one. This is exact induction and keeps the actual ordered marked offsets, not their separate histograms. Discard at once chains with fewer than L+1 sites when testing existence of L gaps: no future filter can grow a chain. Dedupe by full offset sequence. If p exceeds the number of sites, that chain will never be killed by that or any larger prime, so the all-wheel check terminates.

At threshold 75 raw gaps the successive numbers of retained chains through p=19,23,29,31,37 are 12,2,2,2,0. Thus 75 is impossible, a fortiori all longer chains. At threshold 74 the banks have the counts 12,2,2,4,6 and then stay at 6 through prime 73; larger primes cannot exhaust 75 sites. Every surviving word has length exactly 74 because the higher threshold is impossible. A marked 74-gap subsequence must equal its full 74-gap chain, proving exact word count.

The three words up to reversal can be represented by
```
32432123454234512435343533421215151354323342454321245334353454515121231321
32451234542345124353435334212151513542123342454321245334353454515121231321
32432123454234512435343533421215154542123342454321245334353454515121231321
```
The span is twice the sum of digits; the normalized absolute-difference replay gives the binary reset depths 10,10,15 respectively. This is not a claim that every shorter admissible chain cools by 15.

## From bounded blocks to arbitrary spikes

Cut a half-gap word with k gaps >5 at those marked gaps. Each of the k+1 remaining blocks independently satisfies the cap and admissibility, hence has at most 74 raw gaps. Summing gives (k+1)*74+k=75k+74. Sharpness is literal for admissibility: take any extremal 74-gap block with half-offset set S, and place k+1 copies at shifts 0,M,2M,...,kM, choosing M larger than the block span+5 and divisible by every odd prime up to the total number of marks. At each such prime the union has exactly the residue set S, so it remains proper. Larger primes cannot be exhausted. The interblock gaps are the only uncapped ones. This is a geometric extension of Gauss's two-block construction without assuming the affine slope or intercept survives at the maximum depth.

For actual consecutive odd primes, any run of 75 capped gaps starting beyond 76 is admissible at every wheel by the usual uniqueness of the divisible prime and hence impossible. The finite early starts at odd primes <=76 have maximal bounded run 28, from 3 to 113 (next gap 14). Thus the bound 74 applies to all actual capped runs, and the same block partition proves the density inequality for actual prime gaps. Attainment of the 74-gap admissible words by consecutive primes would still require a simultaneous prime-realization result after the composite guards.

## Replay

```js
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),A=new Uint8Array(W);
for(let p of P)for(let j=0;j<W;j+=p)A[j]=1;
let R=[];for(let i=0;i<W;i++)if(!A[i])R.push(i);
let br=[];for(let k=0;k<R.length;k++)if((k===R.length-1?W+R[0]:R[k+1])-R[k]>5)br.push(k);
function scan(L){
 let bank=new Map;
 for(let k=0;k<br.length;k++){let i=(br[k]+1)%R.length,j=br[(k+1)%br.length],n=(j-i+R.length)%R.length+1;if(n<=L)continue;
  let S=Array.from({length:n},(_,l)=>{let z=R[(i+l)%R.length];return z<R[i]?z+W-R[i]:z-R[i]});bank.set(S.join(),S);
 }
 let counts=[bank.size];
 for(let p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
  if(!bank.size)break;let next=new Map;
  for(let S of bank.values())for(let r=0;r<p;r++){
   let T=[];function flush(){if(T.length>=L+1){let V=T.map(z=>z-T[0]);next.set(V.join(),V)}T=[]}
   for(let x of S){if(x%p===r)continue;if(T.length&&x-T.at(-1)>5)flush();T.push(x)}flush();
  }
  bank=next;counts.push(bank.size);
 }
 return {counts,bank};
}
let b=scan(75);if(b.counts.join()!=="12,2,2,2,0")throw Error("75");
let a=scan(74);if(a.counts.slice(0,5).join()!=="12,2,2,4,6"||a.bank.size!==6)throw Error("74");
let depths=[];
for(let S of a.bank.values()){if(S.length!==75||S.at(-1)!==225)throw Error("span");let G=S.slice(1).map((x,i)=>x-S[i]),t=0;while(Math.max(...G)>1){G=G.slice(1).map((v,i)=>Math.abs(v-G[i]));t++}depths.push(t)}
if(depths.sort((a,b)=>a-b).join()!=="10,10,10,10,15,15")throw Error("cooling");
```

Archive connections: [five-unit inverse-wheel mask](https://github.com/eliottcassidy2000/math/blob/8838a0aee662679ed3659121cbe530c9de5f54ef/research/shannon-gilbreath-inverse-wheel-exact-density-records-ten-trillion.md) keeps the same template across wheel restrictions; here the entire allowed chain is the finite register. The [Ferrers residue hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/09e47ed9eaa911a897121699d2829d7c212e8e50/abstract-concepts/residue-chart-greedy-flow-hypergraph-transition.md) suggests retaining only surviving high-capacity fragments rather than creating the enormous global CRT wheel. The [two-layer exact staircase](https://github.com/eliottcassidy2000/math/blob/bec60aa1d0250f10f9bef8aef3ba679c3bcd67ed/research/shannon-gilbreath-two-layer-exact-area-three-five-frontier.md) needs a density bound on the positions from which high orange sources enter the cone; the new 75-block rule is such a constraint, although the heights and ordered sibling tolls of those sources still require control.
