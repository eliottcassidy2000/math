# The 144 and 1440 offsets separate the dyadic and ternary clocks

The [least-gap 0110 target-adjacency chart](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md) requires the minimum `q=25339+24576t` and a second odd site `p=45217+49152t`, for integer `t≥0`. The two targets are `x=33913+36864t` and `y=38009+36864t`. The dual descent compiler now verifies **99.90797% of the parameter classes through depth 34**; the unresolved 15,809,322 classes out of 2^34 are not cycle witnesses. The 144 and 1440 probes give a second exact test of which pieces of these affine charts can and cannot be identified.

## Archive imports

- [144, signed Collatz deficit and exact return distance](https://github.com/eliottcassidy2000/numerology/blob/main/144/heraclitus-two-return-distance-and-collatz-deficit-digits.md): keep integer rather than floating-point comparisons for clock and first drop. The Paley denominator in the same card is not used as a Collatz constant.
- [1440, four-row Vandermonde](https://github.com/eliottcassidy2000/numerology/blob/main/1440/poisson-phase-and-vandermonde.md): factor a four-probe read by pair differences. The p-adic collisions, rather than the determinant's bare magnitude, identify how many digits each pair shares. The Poisson denominator in the same card is not used as a Collatz constant.
- [Ordered parity and synchronized cooling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/collatz-ambient-topology-and-synchronized-cooling.md), [transition maps versus finite overlap sizes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-markov-seam-and-truncation-tower.md), and [joint physical witness versus separate gates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md): keep both clocks and the marked endpoints. Agreement of truncated tests is not an integer join.

## The exact split

Take the four physical parameter offsets `0,144,1440,1584`. Relative to 0, 144 shares more dyadic digits than ternary digits (4 versus 2), and 1440 shares 5 versus 2. But the middle pair has difference `1296=2^4·3^4`, a gain of two ternary digits with **no** extra dyadic digit relative to the 144 offset.

For labels m(t)=B+St, the two budgets are precisely v₂(SΔ) and v₃(SΔ) when shifting the parameter by Δ. For the first budget, use the shortcut map T(u)=u/2 for even u and (3u+1)/2 for odd u: as long as parities agree, a single step reduces v₂ of the difference by one, so the first different parity read is exactly the read at time v₂(SΔ), counting from zero. For the reverse budget, an odd backward word of length j is integral in a single residue modulo 3^j: its final expression has numerator `2^A m−C` with denominator 3^j, and integrality forces each earlier numerator to be integral by reduction and invertibility of two. Thus both labels accept exactly the same arithmetic words through v₃(SΔ), and no fixed word of the next length can be integral for both. This is about integrality, not band occupancy; at arbitrary length some words are excluded by height or unit constraints sooner. Requiring the final predecessor also to be a unit uses one further ternary digit.

For 144 versus 1440 the precise forward and reverse budgets are:

| Mark | Shared forward parity reads | Shared backward integrality tests through length |
|---|---:|---:|
| q | 17 | 5 |
| p | 18 | 5 |
| x and y, separately | 16 | 6 |

The four-offset evaluation matrix on `1,t,t²,t³` has determinant `9900·144^6`: divide each positive-degree column by its power of 144 and take the product of differences on `0,1,10,11`. The pair of offsets that contributes the extra factor 9 is exactly 144 versus 1440. This is the archive's Vandermonde mechanism on actual chart parameters, not a numerical identification with the old determinant or the Poisson coefficient.

The first T-iterate below q from q and p, respectively, occurs at times (32,19) for t=144 and (21,24) for t=1440. The winning probe switches even though the pair agrees to the indicated depth. The witnesses are, respectively, 2,893,595 and 2,406,764 below 3,564,283; and 26,923,466 and 20,191,043 below 35,414,779. The clocks give exact local indistinguishability, not a certificate that either later run can stand in for the other.

## Adjacent-chart descent extension

Starting from the [depth-30 dual descent procedure](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md), preserve both affine labels and the old minimum. Certify an entire cylinder only if one iterate is strictly below the named minimum at its representative and has no larger slope. A smaller even iterate also implies a smaller odd iterate. Split on parity only when neither label supplies such a certificate. The older count was 1,576,791 of 2^30; the new counts at depths 31–34 are 3,153,582; 5,270,069; 7,904,661; 15,809,322. An exact open-target-interval veto was also tested through depth 32; it adds no whole cylinder at those depths. This does not rule out membership in that interval for individual parameter values. Next test: carry the exact bounded integer interval of parameters where a visited odd site lies in the forbidden target gap, rather than requiring the entire dyadic cylinder to lie in that gap.

Exact replay (Node/JS; all dynamical coefficients are BigInts):

```js
function audit(max,rank){
 let cnt=Array(max+1).fill(0), hits=Array(max+1).fill(0), witness=[];
 function run(x,s,m,M,d,r){
  for(;;){
   if(x<m&&s<=M)return null;
   const L=(3n*m+1n)/2n,R=L+4096n,K=3n*M/2n;
   if(rank&&(x&1n)&&x>L&&x<R&&s===K){hits[d]++;if(witness.length<4)witness.push([d,r,x.toString(),L.toString(),R.toString()]);return null;}
   if(s&1n)return [x,s];
   const e=x&1n; x=e?(3n*x+1n)/2n:x/2n;s=e?3n*s/2n:s/2n;
  }
 }
 function dfs(d,r,m,M,x,s,y,t){
  const X=run(x,s,m,M,d,r);if(!X)return;
  const Y=run(y,t,m,M,d,r);if(!Y)return;cnt[d]++;
  if(d===max)return;
  dfs(d+1,r,m,2n*M,X[0],2n*X[1],Y[0],2n*Y[1]);
  dfs(d+1,r+2**d,m+M,2n*M,X[0]+X[1],2n*X[1],Y[0]+Y[1],2n*Y[1]);
 }
 dfs(0,0,25339n,24576n,25339n,24576n,45217n,49152n);
 return {cnt,hits,witness};
}
const r=audit(34,false);
if (r.cnt.slice(30).join()!=="1576791,3153582,5270069,7904661,15809322") throw Error("descent");
if (audit(32,true).hits.some(n=>n!==0)) throw Error("rank");
```
