# Two even modules buy two more invisible bits on a directed triangle

For the signed three-way Hamilton interaction I on a directed triangle, choose independently at each vertex between two tournaments of the same size and equal internal Hamilton count. Let e be the number of even-sized portals. The exact universal divisibility is:

| e | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Sharp divisor of I | 256 | 256 | 1024 | 1024 |

This refines the [mod-256 interaction theorem](https://github.com/eliottcassidy2000/math/blob/16d8f247c16e2e8a795343acefb84522da5d0290/research/weil-tournament-hamilton-three-module-sharp-256.md) and concerns simultaneous substitutions, not a fourth observer of one module.

## Parity-dependent visit registers

At one portal write ΔP=2Σ d_l z^l for the [compression difference](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-odd-cycle-compression-complete-signature.md); the coefficient sum Σ d_l is zero. Only exponents with the parity of the module size occur. The r-visit difference is Δ_r=2r!Σ d_l S(l,r), with Δ_1=0. Put t=d_1 mod 2 at an odd portal and t=d_2 mod 2 at an even portal, and normalize Δ by 4 at odd portals and by 8 at even ones. In either normalization the resulting a,b at r=2,3 both have parity t. At r=4 the normalized value is 0 mod 4 at odd portals and 2t mod 4 at even portals. At r≥5 the normalized value is even at every portal.

These assertions follow directly from the Stirling numbers: S(l,2)=2^(l−1)−1; S(l,3) is 1 mod 4 for odd l≥3 and 2 mod 4 for even l≥4, while both exceptional small exponents l=1,2 give S(l,3)=0. Also S(l,4)≡S(l−1,3) mod 2, hence odd exactly for even l≥4. The factorial gives the higher-r statement. In particular, even without an exterior the two- and three-visit differences are multiples of 8 at even portals.

## Add the cyclic visit words

A collapsed skeleton of a directed triangle follows cyclic order, so all visit counts differ by at most one. For visits in {2,3}, after normalization the sum is
```
(a₁+b₁)(a₂+b₂)(a₃+b₃) + 2(a₁a₂a₃+b₁b₂b₃),
```
always divisible by four. Modulo four the only additional terms that can matter are visit patterns (4,3,3) and its placements, each with coefficient one; every pattern with visits ≥4 at at least two portals has two even factors. Thus the normalized interaction modulo four is exactly 2e·t₁t₂t₃. The normalization removed a factor 2^(6+e). For e=0,2 the remaining interaction is divisible by four; for e=1,3 it is even. This gives the four claimed exponents.

## Sharp witnesses by one-vertex padding

Use the five-vertex pair of masks 69 and 76 at each odd portal. Its compression difference is 2(z³−z) and its visit differences at ranks 2,3,4 are (12,12,0). For each even portal add one dominating vertex to both choices. This multiplies compression by z (odd cycles cannot leave the original module) and gives visit differences (24,72,48). All other ranks have difference zero in these examples. The four exact interactions for e=0,1,2,3 are 20,736; 89,856; 470,016; and 3,234,816. Their valuations are respectively 8,8,10,10.

```js
const O=[0,0,12,12,0,0], E=[0,0,24,72,48,0];
const want=[20736,89856,470016,3234816];
for(let e=0;e<=3;e++){
 const A=[0,1,2].map(i=>i<e?E:O);let z=0;
 for(let r=1;r<=4;r++){
  z+=3*A[0][r]*A[1][r]*A[2][r];
  for(let mask=1;mask<7;mask++)
   z+=A.reduce((x,G,i)=>x*G[r+((mask>>i)&1)],1);
 }
 if(z!==want[e])throw Error("valuation witness "+e);
}
```

The proof uses the odd/even atom distinction also visible in the [mod-512 single-module observer](https://github.com/eliottcassidy2000/math/blob/b99c276fe56f7b54aae090b70eb20fcbe7a8ca2b/research/tournament-module-mod512-first-even-fourth-read.md), but it is a multi-portal cancellation theorem. It does not change any Rule 30 row or prove a Chan–Pak density result.
