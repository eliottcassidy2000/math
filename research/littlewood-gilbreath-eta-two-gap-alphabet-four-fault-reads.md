# In the 6/12 sector, four eta gaps correct one arbitrary wrong report

The [five-read alternating-alias problem](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md) is open for unrestricted consecutive primes at 64-bit height. On the **known two-gap alphabet {6,12}**, the fault budget instead drops to exactly **four fixed consecutive first-row eta reports** for one arbitrary wrong report, with no height cutoff. This is a restriction on the four actual gaps, not the value of any deep row. It applies in particular to windows lying within the [four-exception sector](https://github.com/eliottcassidy2000/math/blob/c51d01e199817c4980598e2ff72ee95474c04055/research/littlewood-gilbreath-four-exception-thirteen-through-twenty-trillion.md).

## Two different matches cannot fit a two-gap alphabet

Let the allowed ordinary gaps be exactly u<v, put λ=v/u, and compare two different consecutive-prime blocks with m observed positions. An eta value is ordinary gap times midpoint divided by 12. If matching eta reports also have matching ordinary gaps, their midpoints agree, so both prime endpoints agree; consecutivity and the positions then identify the entire blocks. Consequently, each match between different blocks exchanges u and v.

Suppose two sites i<j match and exchanges have the same orientation. In the block with smaller marked gap u, the distance between the two midpoints is at most u+(j−i−1)v. In the block with larger marked gap v it is at least v+(j−i−1)u. The former distance would need to be λ times the latter, but
```
λ[v+(j−i−1)u] = v²/u+(j−i−1)v > u+(j−i−1)v.
```
Thus they cannot agree. No height condition entered this step.

If the exchanges are opposed, let c be the midpoint of the block assigned v at i. The other midpoint at i is λc. At j, the first block now has u and so its midpoint is λ times the second block's midpoint at j, which is strictly larger than λc. The first block's midpoint has therefore increased by more than (λ²−1)c, yet each move between neighboring midpoints costs at most v. This is impossible whenever both starts exceed (m−1)v/(λ²−1). Hence under that condition two different blocks agree in at most one of the m slots, so distance is at least m−1. In particular m≥2e+f+2 corrects e wrong values and f flagged erasures there. The argument neither needs the 64-bit neighboring-pair inverse nor assumes a known direction of error.

For {6,12}, m=4 gives height threshold 12. Starts 5, 7 and 11 already have a forbidden next gap, so for primes above 3 there is no exceptional block. Four reports have distance at least three. A decoder can enumerate the two possible gaps for each trusted report, calculate its two candidate midpoints, and test the resulting consecutive blocks against all four reports. At least one report is correct, and distance three gives uniqueness.

## Three reports really fail

The following consecutive-prime blocks have eta reports agreeing once in the middle, so a common report with one wrong entry in each direction of explanation exists:
```
77023,77029,77041,77047     → 38513,77035,38522
154061,154067,154073,154079  → 77032,77035,77038
common received transcript → 38513,77035,77038
```
All allowed gaps belong to {6,12}. This is a sharp separation between the restricted palette and the unrestricted one-error problem.

```js
const P=[[77023,77029,77041,77047],[154061,154067,154073,154079]];
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const V=P.map(row=>{
 const s=[];for(let x=row[0];x<=row.at(-1);x++)if(prime(x))s.push(x);
 if(s.join()!==row.join())throw Error('consecutivity');
 return row.slice(1).map((q,i)=>{const g=q-row[i];if(g!==6&&g!==12)throw Error(g);return g*(q+row[i])/24;});
});
if(JSON.stringify(V)!=='[[38513,77035,38522],[77032,77035,77038]]')throw Error(JSON.stringify(V));
```
