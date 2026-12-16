# One extra prefix address forces full overlap rigidity at 3617

The [equal-ratio 3617 minimum](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md) has an open overlap case. Under a different, fixed physical prefix, the minimum is **fully unique even with overlaps allowed**. Choose C/K≡−1/2 mod p. At 3617 this may be realized by C=2 and K=21698. They are positive even, congruent and nonzero mod 3, and C<3K. Part of the point is that this ratio collapses the first alternating block on the named wheel without collapsing it over the integers.

## The one-point defect

Divide residues by K. The alternating first eight gaps are now (1/2,−1/2) repeated, visiting only 0 and 1/2, with end 0. The eight full gaps equal 9/2, with end 36. Recenter at that end. The prefix contains 0, the full tile of step −9/2, and just one extra point −71/2. The extra point is outside the tile for p=3617 (and for any p>71).

At an eighth-power transversal prime with p=8n+1, the reference coset after dropping the prefix tile exhibits n−1 full steps. Conversely the prefix contains only ten points (including 0), so at least ceil((p−10)/8)=n−1 steps are needed. Restore that full prefix tile to any minimum. The resulting bank of n tiles has p−1 incidences on the nonzero wheel. It covers every point except possibly −71/2. If that point is missed, there is exactly one duplicate incidence, at some ordinary point y.

Now set e=2595 at p=3617. The [earlier power-sum table](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md#addendum-the-disjoint-minimum-at-3617-is-unique-on-the-wheel) gives ∑_(j=1)^8 j^e=0 mod p, and gcd(e,p−1)=1. Thus every full tile has power sum zero. The whole wheel has sum zero too. Their difference in the missed-point case forces y^e=(−71/2)^e, hence y=−71/2 by injectivity, a contradiction. There are therefore no missed points or overlaps. The perfect-step-tiling classification in the linked note forces one entire coset. The restored step picks which coset, and dropping it gives the unique 451-step minimum.

## Transferable condition

The same one-defect argument applies to any odd transversal prime p>71 admitting a **unit** e modulo p−1 with vanishing basic tile power sum. It transfers the overlapping minimum classification to the perfect tiling classification at that prime. Ordinary vanishing characters that are not injective only force the duplicate and the missed point into the same fiber. This distinction is why the one-point compression works here.

```js
const p=3617,e=2595;
function pow(x,n){let r=1;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)r=r*x%p;return r;}
function gcd(a,b){return b?gcd(b,a%b):a;}
const S=Array.from({length:8},(_,i)=>pow(i+1,e));
if(S.reduce((a,b)=>a+b,0)%p!==0||gcd(e,p-1)!==1)throw Error(S);
const C=2,K=21698;
if((2*C+K)%p||C%3!==K%3||!C||C>=3*K)throw Error("prefix parameters");
let x=0,A=[0];for(let i=0;i<16;i++){x=(x+(i<8?C+(i%2?0:K):C+5*K))%p;A.push(x);}
if(new Set(A).size!==10)throw Error(A);
```

This is a synthetic wheel result, and changing the prefix does not resolve the equal-ratio overlap question.
