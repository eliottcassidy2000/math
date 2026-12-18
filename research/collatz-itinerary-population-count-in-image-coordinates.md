# Count surviving Collatz itineraries in image coordinates

**PROVED.** The [one-cut itinerary bound](https://github.com/eliottcassidy2000/math/blob/77620f366456995418f293ae616bf219ba478200/research/collatz-one-cut-dyadic-itinerary-population-budget.md) can halve its width term by counting at the *ends*, not the starts, of the marked words. The number of odd seeds remaining in a real dyadic band [a,2a) for r accelerated steps is strictly less than
```text
r+1 + a/(2·3^r).
```
With the reciprocal height count, the exact replay on Banthia's 447 listed rows forces **120,115,053,053,910** distinct odd cycle sites at or above twice the minimum, and more than **2.6420%** of the odd sites on every listed row. This is a shape condition on the listed pairs, not a proof that any period is impossible.

## The identical spacing appears in every image piece

Use the injective, piecewise increasing in-band real map of the one-cut theorem, with a≥3. Its rth iterate has at most r+1 itinerary pieces, with disjoint interval images inside the same band. On a piece with total halving count A, all valid odd seeds are congruent modulo 2^(A+1), by the even final-difference argument (or the [exact one-word residue filter](https://github.com/eliottcassidy2000/math/blob/3fc01382c2497c66cf4ea2ba49cda12b471a395c/research/collatz-one-band-mechanical-words-and-exact-gap-starts.md)). In the image the corresponding spacing is always **2·3^r**, since the branch slope is 3^r/2^A. Count at most one rounding term per nonempty image and charge all image widths only once, as they are disjoint. Unlike a common lower bound for spacings in the source coordinate, the image count is normalized by the exact slope on each piece.

Among n distinct cycle sites in this band with e exits, at most er leave during their next r steps. Thus n < (e+1)r+1+a/(2·3^r). This is an independent population constraint, not an assignment of weights to existing gap chains.

## Integer replay on the public period list

Let k be the odd period and h the total halvings, m the minimum, s the number above or at 2m. As in the [suffix-width proof](https://github.com/eliottcassidy2000/math/blob/2814a04ea75c7fc3c0896504b01c092ac2167596/research/collatz-dyadic-gap-chain-discrete-halving-budget.md), the return-product logarithm obeys Δ=h log 2−k log 3 < (2k−s)/(6m). Combine the population bound in the minimum band with e≤s. For D/S a positive lower bound for Δ and L=12·3^r D, any r with positive denominator gives
```text
s > [(k−r−1)L−2kS] / [(r+1)L−S].
```
Use the same logarithm enclosure as the [uniform finite-period check](https://github.com/eliottcassidy2000/math/blob/01b5894b635f790dbe5f1419c6f1a1b83087ae83/research/collatz-finite-period-dyadic-band-one-in-250.md). For replay, supply the text of [lengths.csv](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv) as csv:
```js
const S=10n**100n;
function log(d){
 let lo=0n;
 for(let j=0n;j<200n;j++){
   const v=2n*j+1n;lo+=2n*S/(v*d**v);
 }
 return [lo,lo+201n];
}
const [l2]=log(3n),[,u3]=log(2n);
let min=null, frac=null, rows=0;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
 const [N,k,h]=row.split(",").map(BigInt),D=h*l2-k*u3;
 if(D<=0n)throw Error("log");
 let best=0n;
 for(let r=0n;r<90n;r++){
   const L=12n*3n**r*D, p=(k-r-1n)*L-2n*k*S, q=(r+1n)*L-S;
   if(q>0n&&p>=0n&&p/q+1n>best)best=p/q+1n;
 }
 if(min===null||best<min)min=best;
 if(frac===null||best*frac[1]<frac[0]*k)frac=[best,k];
 rows++;
}
if(rows!==447||min!==120115053053910n||
   frac[0]!==1963880063983199n||frac[1]!==74330983802537273n)
 throw Error("replay");
```
The minimum is attained as a lower quota on the shortest listed row with r=34. No trajectory or completeness claim of the period source is used to derive the population inequality; the replay applies only to its listed pairs.
