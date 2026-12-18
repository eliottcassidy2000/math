# The signed drivers after the giant form an integral polynomial code

The [previous signed transport certificate](https://github.com/eliottcassidy2000/math/blob/75d52c3942cb09ad9210ac1d63a28840010a5b37/research/hardy-gilbreath-depth118-signed-transport-after-giant.md) computed the next three rows for four and six appended marks. A closed form shows that the first h post-giant reads (including the giant itself) recover **all h integer boundary drivers**, even when parity agrees. Any h available post-giant reads suffice in the certified range, not just a consecutive block.

Let h≤24 and let x be the h appended positive half-gaps, each ≤1024. This contains Hadamard's short bank and the small step-30/step-210 placements in the [integer parity-alias comparison](https://github.com/eliottcassidy2000/math/blob/540a7eab5786430f153c7e58ba58f3669d514ebb/research/gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md). Write c_i for the left boundary of the absolute-difference triangle formed by x alone, with i=0,...,h−1. Center each read at the same-length zero-padding baseline on the old tape. At row h+j write E(j) for minus this centered difference. Then for 0≤j≤h+3,
```
E(j) = [z^(h−1)] C(z) / ((1−z)(1+z)^j),
C(z) = c_0+c_1 z+...+c_(h−1) z^(h−1).
```

Proof: Index old gaps by distance j from the seam; a(t,j) is the entry rooted at the j-th old gap after t absolute-difference steps. Along the seam an input c_i is subtracted at time i→i+1. Old-to-old differences in the affected cone have the positive orientation a(t,j−1)−a(t,j) (the unperturbed early comparisons outside the cone need not have it). Indeed the first effect at column j begins only after j+1 time steps. On comparisons with t≥j≥1, the 999 exact margin checks below over t≤50 and j≤27 certify positivity even after perturbation: each row-t coordinate changes by at most 1024·2^t. The seam sign is positive as well by the magnitude of the old giant and c_i≤1024.

Thus a single unit input creates a negative impulse at the seam, which is then carried by the stationary recurrence L: retain column zero; for each positive column subtract the old entry from its left neighbor. The time-generating series for the magnitude of its response in column j is z^j/((1−z)(1+z)^j), obtained successively from 1/(1−z) at the seam and the recurrence H_j=zH_(j−1)/(1+z). Convolve with the c_i and read at time h+j to get the stated formula. One may formally continue the seam with zeros once it runs out; outputs in its actual cone of existence do not depend on those fictitious entries.

## Inversion and faults

Coefficient [z^k]1/((1−z)(1+z)^j) is a polynomial in j of degree k with leading coefficient (−1)^k/k!. Hence E(j) has degree ≤h−1, and its coefficient vector over Q is equivalent to the full ordered integer list c. For any h distinct j the evaluation determinant has absolute value ∏_(a<b)(j_b−j_a)/∏_(k=0)^(h−1)k!. Consecutive j give absolute determinant one, so no division of integer data is needed there. Nonconsecutive j give unique recovery over Q. Any h+4 reads in the certified range can handle, for example, one wrong integer read and two located erasures: two distinct degree-(h−1) polynomials agree in at most h−1 places. Enumerating candidate interpolants and checking disagreement counts is a decoder. This recovers the **integer driver boundary**, not necessarily every original gap or a legal inverse launch.

The mechanism is dual to [size-25 cycle-state fault recovery](https://github.com/eliottcassidy2000/math/blob/074a4dfe6490d5bea5c27fd9f42c61f4cf11e13d/research/hardy-square-sum-25-cycle-palette-fault-budgets.md): polynomial evaluations replace individual binary edge signatures. It gives a reason to read beyond an early parity match or merge. No uniform estimate over actual consecutive prime gaps is claimed.

## Exact sign checks

```js
let a=["332306998946228968225951765070086145","166153499473114484112975882535043073","249230249209671726169463823802564609","207691874341393105141219853168803841","186922686907253794627097867851923457","176538093190184139370036875193483265","171345796331649311741506378864263169","168749647902381897927241130699653121","170047722117015604834373754781958145","169398685009698751380807442740805633","169074166456040324654024286720229377","168587388625552684563849552689364993","168019481156650437791979029653356545","168546823806345381223001658186792961","169053884046436672983600339468943361","169550803081726138908987047125450753","170042651514614691916767767969136641","169553338382926595367790040531861505","170041383864014463687366271265931265","169553972208226709482490788883464193","170041066951364406630015897090129921","169554130664551738011165975971364865","169067273605901583656653648396550145","169554091050470480878997179199389697","169067293412942212222738046782537729","169554081146950166595954980006395905","169067298364702369364259146379034625","168580518058334650703323862549921793"].map(BigInt);
let n=0;
for(let t=0;t<=50;t++){
 const d=a.slice(1).map((x,i)=>a[i]-x);
 for(let j=1;j<=Math.min(t,27);j++){
  if(d[j-1]<=1024n*(1n<<BigInt(t+1)))throw Error([t,j]);
  ++n;
 }
 a=[a[0],...d.map(x=>x<0n?-x:x)];
}
if(n!==999)throw Error(n);
```
The old gaps are the 28 nearest right-hand gaps of the [pinned depth-118 tape](https://github.com/eliottcassidy2000/math/blob/fde00d101423b16c19c333eb0499af53e6533824/research/hardy-gilbreath-depth118-progression-append-144-1440.md).
