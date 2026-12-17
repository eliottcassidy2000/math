# The earliest no-111 double-square Pell rails fill every 2-adic chord-root class

Use the [sharp length-13 classification](https://github.com/eliottcassidy2000/math/blob/87d5be6bdcb0012e742703dd9e352c17516dd61f/research/collatz-earliest-no111-chord-sharp-thirteen-square-rival.md). Write X=128q, Y=27s, with square chord q² and square smaller rival s². The two marked rays start at (404±27√86)ε^j₀, with ε=10405+1122√86 and j₀=63 or 225, and use stride ε²⁸⁸. On **each** ray, the first 2^h admissible exponents give every q residue mod 2^h exactly once. Thus adding any finite dyadic restriction on the chord root q does not destroy the joint square marks. It does not follow that the seed n itself fills all dyadic classes: n=(16q²−23)/43 depends on a square.

As a consequence, exactly half the indices on each ray have first drop at shortcut 5, exactly one quarter have it at shortcut 7, and both drops are nonsquare. The remaining quarter do not drop through shortcut 7; no claim is made for their eventual first drop.

## Dyadic phase theorem

Put ε²⁸⁸=A+B√86. Direct modular powering gives v₂(B)=6 and A≡1 mod 4. The norm equation gives v₂(A−1)=12. After another h squarings write A_h+B_h√86; the identities B_{h+1}=2A_h B_h and A_{h+1}=2A_h²−1 give v₂(B_h)=6+h and v₂(A_h−1)=12+2h. At every admissible exponent X is divisible by 128 and Y is odd. Consequently the two terms in
```
X(j+2^h)−X(j)=(A_h−1)X(j)+86 B_h Y(j)
```
have distinct valuations, and the second has valuation exactly 7+h. Here j is the index along the already marked ray, not the raw exponent of ε. Hence q(j+2^h)−q(j) is exactly 2^h times an odd number. Inductively each entry of a complete residue table modulo 2^h has both distinct lifts at the next level, giving the claimed bijection and uniform recurrence.

## Exact first-drop split

At step four y=(27q²+23)/43. If q is odd, y is even; the fifth step (27q²+23)/86 is below n for q²≥289 and is 3 mod 4. If q is even, y is odd; steps five and six have heights (81q²+112)/86 and (81q²+112)/172, both above n. For q≡0 mod 4 the sixth height is even, so the seventh height is (81q²+112)/344, below n and 2 mod 3. For q≡2 mod 4 the sixth height is odd and its next step increases. Together with the unchanged first four steps, this proves the split. The proportions are over the Pell index on each ray; counting those seeds by magnitude gives the same limiting fractions because log seed is affine in the index up to O(1).

## Replay of the phase seed

```js
const D=86n,e=[10405n,1122n],M=8192n;
function mul([x,y],[u,v]){return[(x*u+D*y*v)%M,(x*v+y*u)%M];}
let z=[1n,0n];for(let i=0;i<288;i++)z=mul(z,e);
if(z[1]%128n!==64n||z[0]%4n!==1n||(z[0]-1n)%8192n!==4096n)
 throw Error("dyadic unit valuations");
```
