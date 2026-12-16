# The crown's named five-set packing cap is 84 even with mixed weights

For a family on twelve points whose sets have sizes at most five and whose two directed differences are at least two, there are **at most 84 sets**, even with mixed weights. In the thirteen-wheel crown this gives the necessary per-coordinate conditions

    low degree i ≤ 84,   high degree j ≥ y − 84,

with no bound on the total low deficit or high excess needed. In particular a both-shore extreme point (in all low rows and no high row) forces total size at most 168. This does not lower the [unrestricted 166–195 bracket](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md); it removes an entire degree type before that proof's special ordinary-row placements. Use the [named charge atlas idea](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clean-shadow-deficiency-receiving-link-transfer.md) by charging every pair where a small row actually uses up residual room.

## Proof

If a set has size zero or one, there can be only one row. Otherwise suppose that an 85-row subfamily exists; let its counts of sizes 5,4,3,2 be f,g,h,i. At each named pair, delete that pair from every row containing it. A residual empty set or singleton forbids any other residual row on that pair. Otherwise the residual size-two rows are pairwise disjoint and disjoint from every residual size-three row. If there are t residual pairs, the triples pack on at most 10−2t remaining points, with intersection at most one. Their iterated integer pair-packing bounds for t=0,…,5 are 13,8,4,1,0,0: on m points each vertex belongs to at most floor((m−1)/2) such triples, and then each triple is counted three times. Thus the local tariff

    5 · (# residual triples) + 13 · (# residual pairs)
      + 65 · (# residual singletons and empty sets) ≤ 65

holds at every named pair. Summation gives 50f+78g+195h+65i≤66·65=4290. Relative to 85 rows charged at 50 each, this permits only h=0 and either g=0, i≤2, or g=1, i=0.

* If i>0, its named two-set is disjoint from every other row. Any pair with one point in that set and one outside has zero charge, so the right-hand side drops by at least 65, below 85·50.
* If g=1, each of its six named pairs supports at most eight five-sets instead of thirteen. Counting pair incidences gives 10f≤66·13−6·5=828, contradicting f=84.
* Otherwise all rows have weight five. At any fixed triple the residual pairs are disjoint, so its degree is at most four. Each pair is then in at most floor(10·4/3)=13 rows, each point in at most floor(11·13/4)=35, and the total is at most floor(12·35/5)=84.

For the crown condition, remove a named point from every low row that contains it. All resulting rows have size at most five on twelve points and the directed differences are unchanged. On the high shore apply the same proof after complementing. No claim is made that a mixed family of size 84 exists.

## Small integer replay

```js
function S(n,k){let b=1;for(let j=k-2;j>=0;j--)b=Math.floor((n-j)*b/(k-j));return b;}
if(S(12,5)!==84)throw Error('uniform cap');
const P=Array.from({length:6},(_,g)=>S(10-2*g,3));
if(P.join()!=='13,8,4,1,0,0')throw Error('punctured capacities');
for(let g=0;g<=5;g++)if(5*P[g]+13*g>65)throw Error('pair tariff');
for(let f=0;f<=85;f++)for(let g=0;f+g<=85;g++)for(let h=0;f+g+h<=85;h++){
 const i=85-f-g-h;
 if(50*f+78*g+195*h+65*i>4290)continue;
 if(i>0){if(50*f+78*g+195*h+65*i<=4225)throw Error('weight two');}
 else if(g===1){if(10*f<=828)throw Error('weight four');}
 else if(g||h||f<=84)throw Error('remaining case');
}
```
