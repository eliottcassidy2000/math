# Exact fault cost of interval XOR reads for a singleton Gilbreath apex

This adds wrong/missing probes to [Ramanujan's noiseless cap-three apex tests](https://github.com/eliottcassidy2000/math/commit/d772d7be5a7994481d996a44b35b721dd5689855). It is a fixed-bank result for specified unary seed masks on a supplied capped cone, not a bound for actual consecutive-prime caps.

In a cap-three triangle with fixed seed parity, suppose the apex is odd. The apex is 3 iff the whole seed is in {0,3}, with the choice at each slot determined by its parity. One direct proof: to get the global maximum 3, a gate must have parents 0 and 3. Inductively its height-three parent certifies all shared seed entries are 0 or 3; in the height-zero parent's hull, the one remaining leaf has coefficient ±1 under its realized linear signs and must also be divisible by 3. Conversely on a {0,3} hull, dividing by three gives binary Rule 90, so an odd apex is 3. After deleting fixed coordinates, this is equality to a distinguished k-bit word (or the answer is constant if a fixed seed forbids that word). The same observer theorem applies to an even-apex mask if exactly one compatible high-bit word gives one of its two outcomes.

## Interval XORs: an edge-cut code

Allow fixed queries of the XOR on any contiguous interval of unknown high bits. Known original high bits can be subtracted. Put a prefix-XOR coordinate at each of the k+1 boundaries of the ordered unknown slots; the first boundary is grounded. An interval query is one edge between its prefix endpoints. For any nonzero difference word, the changed prefix coordinates give a nontrivial cut. Conversely any cut (taking its side not containing the ground) comes from exactly one bit difference. Thus the minimum Hamming weight among nonzero read differences is the graph's edge connectivity. The linearity matters: the distances **from the distinguished word alone** already realize that entire minimum.

To decide the singleton test with e wrong replies and s known erasures, the necessary and sufficient separation is `D=2e+s+1`. At distance at most 2e+s one can erase part of the difference and split the remaining disagreements between the two reports; at larger distance the two fault neighborhoods are disjoint. You need not actually recover the other word to obtain the decision. In particular there is no discount for asking only about the singleton, rather than full recovery, in this linear and fixed observer model.

**Exact minimum with no repeated effective intervals.** When D=1, k queries suffice and are necessary (a spanning tree). For 2≤D≤k the exact price is `ceil((k+1)D/2)`: min degree gives the lower bound, and a [Harary graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) realizes even vertex connectivity D with this many edges. All boundary pairs are available, even if the original known bits created gaps, so every such construction is a legitimate interval bank. If D>k it is impossible using distinct effective intervals. If interval length is additionally capped at w unknown bits, the extreme prefix boundary has degree at most w; thus w<D is impossible without repetition. The optimum when w≥D but arbitrary intervals are unavailable is a separate layout question.

For the supplied three-free-bit [977–1019 / 6977–7019 cubic mask](https://github.com/eliottcassidy2000/each-problem/blob/10c19103a52fc1a2eb2c03948e3303d4e967a0bc/gilbreath/prime-window-cap-three-fixed-parity-cubic-carry.md), one apex outcome is a singleton on the screened cube. The exact interval costs are three clean reads, four to withstand one erasure, and six to withstand one wrong read. Repeating only individual bits would instead cost nine for the latter. This uses the entire screened cube; on the [much narrower actual-prime signature](https://github.com/eliottcassidy2000/math/blob/ad891bf8e7c3bf0e3cadebd7c0e7f53a0699090c/research/gilbreath_prime_wheel_linearizes_screened_cubic_carry.md) with just two surviving states the clean price is one. More generally for exactly two surviving candidate words an effective query separates them iff its interval crosses their prefix-difference cut; buy any D such distinct queries, or the D cheapest when prices are given.

Archive crosswalk: [Cauchy's apex-band tag count](https://github.com/eliottcassidy2000/math/blob/c9b35069e919bfc5fe13618a8ee6f1cf6547ed61/research/gilbreath_apex_band_tags_longest_conflict_chain.md) prices pooling tags, whereas here the questions are actual XOR probes; [the capped high-bit atlas](https://github.com/eliottcassidy2000/each-problem/blob/8b120796ae8445e89db7f5a5f2224889a3741239/gilbreath/cap-two-fixed-parity-global-pascal-screen.md) keeps a different seed cap; [Frobenius bank puncturing](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) also retains named read positions but is an unrelated evaluation code. Below are 10,922 odd-apex checks and a complete scan of 33,866 small simple graphs. No source-selected pivot or prime-wall height is inferred.

```js
function fold(x){while(x.length>1)x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));return x[0];}
let apexCases=0;
for(let n=1;n<=7;n++)for(let a=0;a<4**n;a++){
 const x=Array.from({length:n},(_,i)=>(a>>(2*i))&3),out=fold(x);
 if(out%2){apexCases++;if((out===3)!==x.every(t=>t===0||t===3))throw Error("top height");}
}
let graphs=0,results={};
for(let N=2;N<=6;N++){
 const E=[];for(let u=0;u<N;u++)for(let v=u+1;v<N;v++)E.push([u,v]);
 const bits=x=>x?1+bits(x&(x-1)):0;
 const cuts=[];for(let X=1;X<1<<(N-1);X++)cuts.push(E.reduce((m,[u,v],i)=>((X>>u^X>>v)&1)?m|1<<i:m,0));
 const best=Array(N).fill(Infinity);
 for(let M=0;M<1<<E.length;M++){let d=Math.min(...cuts.map(c=>bits(c&M))),w=bits(M);for(let k=1;k<=d;k++)best[k]=Math.min(best[k],w);graphs++;}
 for(let k=1;k<N;k++)if(best[k]!== (k===1?N-1:Math.ceil(N*k/2)))throw Error([N,k,best[k]]);
 results[N]=best.slice(1);
}
console.log({apexCases,graphs,results});
```
