# Optimal pairing of entire first-tier groups within a Pascal label

The [within-group rearrangement](https://github.com/eliottcassidy2000/math/blob/789ec5a76b0f106f55fb00fd76f62df3310663d3/research/gilbreath-two-tier-erasure-optimal-reliability-pairing.md) places physical reads inside each late group. Here keep the first-tier groups intact and choose *which entire groups* to pair, within a specified Pascal label. In the rank-one short check that label is the whole bank. The optimum minimizes the entire hidden-dimension distribution in stochastic order, not just the chance of failure.

Condition on all first-tier groups having at most one loss. Their single-loss flags are independent. If a group has per-site odds a_i, its conditional flag probability is (sum a_i)/(1+sum a_i). The conditioning probability does not depend on how the intact groups are paired. Pairing flags with probabilities p,q makes an independent late flag of probability pq. Give each pair a prescribed short-code column label, and fix the multiset of first-tier groups available within each label. In each label, sort the group probabilities and match smallest with largest, second-smallest with second-largest, and so on.

## Two-pair comparison and uncrossing

For a≤b≤c≤d, the opposite products ad and bc have the same product abcd as either other pairing, and their sum is least:
```
(ab+cd)−(ad+bc)=(c−a)(d−b),
(ac+bd)−(ad+bc)=(b−a)(d−c).
```
For two independent late flags the probability of two successes is the product of their parameters. The probability of zero is one minus their sum plus that product. Thus the opposite pairing leaves the probability of two unchanged, increases the probability of zero, and moves mass only from one to zero. It minimizes the sum stochastically. Starting from any matching, switch the pairs containing the minimum and maximum so they match one another, and continue on the remaining positions. Each switch improves the stochastic order after adding the other independent flags. This proves the claim even when probabilities are unequal or some are zero or one.

Let N_j be the number of late flags in label j. Conditional late ambiguity dimension is total flags minus the rank of their marked columns, with multiplicity in the total. For a fixed configuration of the other labels, increasing N_j can increase rank by at most one, on the transition from zero to one, and cannot decrease the dimension. Couple the independent counts label by label in stochastic order. Thus opposite pairing within each label minimizes the hidden dimension in stochastic order, for any dependencies among the distinct labels. It does **not** say how to assign the groups to different labels.

At short deficit one all short labels are equal. For eight intact first-tier groups with conditional probabilities (.05,.1,.2,.3,.4,.6,.7,.8), matching opposite extremes gives conditional recovery 0.96079104; adjacent matching gives 0.83113104. These are exact decimals, using recovery iff at most one late flag. The first-tier survival factor is the same for both assignments.

## Scope and archive

The [two-tier reduction](https://github.com/eliottcassidy2000/math/blob/c282e0e946b8b2989c4189e6f6478f5954fb2a9e/research/gilbreath-two-tier-birthday-erasure-window.md) identifies the column labels; the [nested slices card](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/pascal-erasure-extremizers-nested-slices.md) distinguishes physical groups from arbitrary independent directions. The [fixed-total Poisson optimum](https://github.com/eliottcassidy2000/math/blob/7083450d015e4a89f7b867df25fc9777af0e47d7/research/gilbreath-colored-erasure-optimal-uniform-rate.md) is a different operation: here pairing may change the total rate but keeps the physical lower groups and their survival probability fixed. Comparing across distinct labels would require new constraints respecting the short column matroid. This is terminal read reliability for a known incoming binary carry, not prime-gap statistics.

## Replay

```js
function hist(w){let poly=[1];for(let p of w){let n=Array(poly.length+1).fill(0);poly.forEach((a,i)=>{n[i]+=a*(1-p);n[i+1]+=a*p});poly=n;}return poly;}
function* match(a){if(!a.length){yield [];return}for(let i=1;i<a.length;i++)for(let rest of match(a.slice(1).filter((_,j)=>j!==i-1)))yield [a[0]*a[i],...rest];}
function compare(a,b){let s=0,t=0;for(let i=0;i<a.length;i++){s+=a[i];t+=b[i];if(s<t-1e-12)return false}return true;}
let seed=888,r=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%99/100+.005,checks=0;
for(let n of [2,4,6,8,10])for(let rep=0;rep<20;rep++){
 let a=Array.from({length:n},r).sort((a,b)=>a-b);
 let best=hist(a.slice(0,n/2).map((x,i)=>x*a[n-1-i]));
 for(let w of match(a)){if(!compare(best,hist(w)))throw Error(a);checks++}
}
console.log(checks); // 21380
```
