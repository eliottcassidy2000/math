# Five consecutive eta reads are sharp for a known one-sided error

For consecutive prime blocks above 3 below 2^64, **five fixed consecutive eta gaps are necessary and sufficient** with at most one corruption known to be upward-only (or downward-only). With e≥1 one-sided errors and f flagged erasures the general upper bound is 4e+2f+1. The direction must be known and common to all competing explanations. With arbitrary signs, five fixed reads remain open outside the [verified range](https://github.com/eliottcassidy2000/math/blob/f42afc925fbcec0e92afd2b6373ead04c2c977ff/research/ramanujan-gilbreath-alternating-gap-unitary-cube.md).

Two different blocks never agree at adjacent positions, by the [two-gap inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md). For 4e+2f+1 positions, a common noisy transcript forces 2e+f+1 agreements, hence exactly the alternating odd positions. On every three successive agreeing pairs the [unequal-ratio exclusion](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md) gives a common ratio of ordinary gap lengths. Overlap gives one ratio throughout. In the [unitary-factor chart](https://github.com/eliottcassidy2000/math/blob/f42afc925fbcec0e92afd2b6373ead04c2c977ff/research/ramanujan-gilbreath-alternating-gap-unitary-cube.md) write the pair endpoints kC_i±KH_i/k. The squared gap between pairs factors as
```
[k(C_(i+1)−C_i)−K(H_(i+1)+H_i)/k]
×[k(C_(i+1)+C_i)+K(H_i−H_(i+1))/k].
```
Both factors are positive and strictly increasing between the two feasible k values. The first increases since C_(i+1)>C_i, and at the smaller k its positivity comes from the ordering of the blocks. The second's derivative is C_(i+1)+C_i−K(H_i−H_(i+1))/k²>0 by positivity of the first left endpoint k C_i−K H_i/k at the smaller k. Thus **all skipped eta gaps tilt in the same direction**. After f erasures a common transcript needs at least 2e upward changes from the smaller candidate, or 2e downward changes from the larger: impossible.

## Four consecutive probes fail even with known direction

The following two actual consecutive blocks have eta gaps that agree at positions 1 and 3 but cross at positions 2 and 4. Their coordinatewise maximum is one upward error away from either; the minimum is one downward error away from either.
```
1033387,1033393,1033421,1033423,1033427  -> 516695,2411283,172237,344475
 516689, 516701, 516709, 516713, 516721  -> 516695, 344470,172237,344478
```

```js
const P=[[1033387,1033393,1033421,1033423,1033427],[516689,516701,516709,516713,516721]];
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
const H=P.map(row=>{for(let i=0;i<row.length;i++){
 if(!prime(row[i]))throw Error(row[i]);
 if(i)for(let y=row[i-1]+1;y<row[i];y++)if(prime(y))throw Error(y);
 }return row.slice(1).map((x,i)=>(x-row[i])*(x+row[i])/24);});
if(JSON.stringify(H)!=="[[516695,2411283,172237,344475],[516695,344470,172237,344478]]")throw Error(H);
```
These are first-difference reports, not arbitrary deep cells or evidence about the prime-2 wall.
