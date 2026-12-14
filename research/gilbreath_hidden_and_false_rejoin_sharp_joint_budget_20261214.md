# Sharp joint budget for invisible straddles and false rejoins

Combine [the common-driver straddle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md), [the invisible-straddle witness](https://github.com/eliottcassidy2000/math/blob/f5ae7f2bca9723a9deaa6a88250eaad96ea169cf/research/gilbreath_invisible_straddle_sharp_budget_20261214.md), and [the one-period delayed split](https://github.com/eliottcassidy2000/math/blob/cd1ee960f51fae0679b1cd4a1976a6a9196398ce/research/gilbreath_delayed_carry_depth_nine_exact_one_period_20261214.md). Both tracks iterate x↦|x-b| facing the same nonnegative integer driver b. For ordered endpoints a≤c, distance D=c−a and midpoint u=(a+c)/2, a strict straddle a<b<c gives
```
D' = 2|b-u|,  u' = D/2.
```
This follows from the outgoing values b−a and c−b. Thus at a genuine sign split one can drop the old midpoint once the new distance is marked. Outside the open interval the entire pair moves isometrically, including at ties. D decreases by a positive even integer exactly at strict straddles.

## Two uses of the same budget

Let M be the least common multiple of the observed moduli. Start at distance D0>0 with agreement in every observed modulus, and put ell=lcm(M,2). A positive-distance invisible straddle is a strict split that starts and ends at a joint alias. A false rejoin returns to a positive-distance joint alias from a previously disagreeing row (so mergers are not counted). Let h and v count these events, respectively, within n updates. Then
```
h+v ≤ floor((D0−1)/ell),   h+2v ≤ n.
```
Because of parity and CRT, the positive alias distances are precisely D0−k ell>0 on the reachable ray. Every event uses a strictly later alias level and only one event can use a level. A visible excursion consumes at least one step to break aliasing and then another to rejoin, neither of which can be an invisible straddle. This proves both bounds; even when an alias persists for many rows it does not draw new budget.

For M≥3 these bounds are jointly sharp, in any prescribed order of hidden and visible events. Spend ell in one straddle for a hidden event, or 2 followed by ell−2 for a visible one; the intermediate distance is then not divisible by M. To spend even r with 0<r≤D choose b=a+r/2. The positive-alias bound ensures the successive final distances remain positive. Insert zero drivers to wait. For M≤2 no visible excursion is possible; the count and one-step construction for invisible events still hold. At odd M the spacing is 2M, so starting two periods apart allows no positive rejoin after leaving the alias. At even M a false rejoin from two periods apart is possible. Shannon's one-period case allows neither event for any M.

Every finite nonnegative driver list is realized on an integer right tape: use g_i=Σ_{j≤i} binom(i,j)b_j. Pascal's rule gives nonnegative forward differences throughout and their left entries are b_j. If a positive right tape is required, add one to every g_i and both left seeds, changing only the first driver and not the distance record. This is not a fixed-modulus arbitrary-depth prime-realization assertion.

## Two false rejoins, both as early as possible, on actual primes

For M=6 the following consecutive-prime packets agree positionwise mod 12:
```
1302199, 1302209, 1302221, 1302227, 1302233, 1302239, 1302253
2325703, 2325749, 2325761, 2325767, 2325773, 2325779, 2325793
```
Their right half-gaps are (6,3,3,3,7), so the common driver is (6,3,3,3,1). The left seeds are 5 and 23 and the successive distances are (18,16,12,10,6,6). The false rejoins at rows 2 and 4 reach both sharp bounds on genuine prime tapes. Other pairs give two false rejoins mod 3, 4 and 5. Trial-division replay for all six moduli in the bank:
```js
const F=[[3,[274103,274117,274121,274123,274139,274147,274163,274171,274177],[372539,372607,372611,372613,372629,372637,372653,372661,372667],[27,27,27,23,21,21,17,15]],[4,[1441681,1441697,1441703,1441721,1441723,1441729,1441751],[1894489,1894577,1894583,1894601,1894603,1894609,1894631],[36,36,34,32,26,24]],[5,[71119,71129,71143,71147,71153,71161,71167],[2386679,2386739,2386753,2386757,2386763,2386771,2386777],[25,21,15,13,7,5]],[6,[1302199,1302209,1302221,1302227,1302233,1302239,1302253],[2325703,2325749,2325761,2325767,2325773,2325779,2325793],[18,16,12,10,6,6]],[8,[300481,300491,300493,300497,300499,300511,300557],[954929,954971,954973,954977,954979,954991,955037],[16,16,16,16,14,8]],[12,[100297,100313,100333,100343,100357,100361,100363],[725209,725273,725293,725303,725317,725321,725323],[24,20,14,14,14,12]]];
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
for(const [m,p,q,expected] of F){
 for(const z of [p,q]){
  const a=[];for(let n=z[0];n<=z.at(-1);n++)if(prime(n))a.push(n);
  if(a.join()!=z.join())throw Error("not consecutive");
 }
 if(p.some((x,i)=>(x-q[i])%(2*m)))throw Error("modulus");
 const gs=z=>z.slice(1).map((x,i)=>(x-z[i])/2);
 const [a,c]=[gs(p),gs(q)];let x=a.shift(),y=c.shift();
 if(a.join()!=c.join())throw Error("different right tape");
 const out=[Math.abs(x-y)];
 while(a.length){
  x=Math.abs(x-a[0]);y=Math.abs(y-a[0]);out.push(Math.abs(x-y));
  for(let i=0;i<a.length-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
  a.pop();
 }
 if(out.join()!=expected.join())throw Error("distance record");
}
```
A full branch bank such as [Gauss's depth-three prime bank](https://github.com/eliottcassidy2000/math/commit/6ca599bfbd09513a6ccab4359424f6c640009d2d) is compatible with this bound: many paths can coexist, but each *given pair on one right tape* has a strictly spent allowance. The count is about interior collars, not all depths at the prime-2 wall.

Three archive routes: [terminal parity veto](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-odd-failure-terminal-parity-not-constant.md), [image-coset rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/pascal-seam-two-stage-transition-rigidity.md), and [Frobenius erasure palettes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-odd-prime-erasure-palette.md): respectively the preserved parity class, the mark determined in the same frame, and different budgets for one witnessed versus two jointly witnessed events.
