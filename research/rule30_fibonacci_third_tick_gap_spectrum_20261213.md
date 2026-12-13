# Rule 30: the third-tick failure of the Fibonacci linear window

This follows the [prime-residue Fibonacci inverse-phase overlap](https://github.com/eliottcassidy2000/math/blob/9ca351b38c2ec2e7f655fbca52285fc34053e921/research/gilbreath_four_zero_chart_mod3_or_gate_20261213.md#fibonacci-overlap-and-rule-30) and [Kaczynski’s one-step hole chart](https://github.com/eliottcassidy2000/math/commit/52c542c4cd81992d99bd1b76779f1916957cde93). Unlike the [55+34 short-cycle census](https://github.com/eliottcassidy2000/math/blob/7e0252ba7efdd7263e90c3bf35632d40e1448e4a/research/rule30_comoving_hole_clocks_fibonacci_55_34_20261213.md), this is a **forward, physical-ring, three-tick** computation, not a classification of cycles of the repeated comoving **Rule 120** update (equivalently Rule 30 with background complement reset at each tick, as Lagrange clarified). The background is not reset in the result below.

Start Rule 30 on the actual binary row 1+x, where x is a hole indicator and arithmetic is over F₂. The rule is left XOR center XOR right XOR (center·right). The first row relative to the new, all-zero background is a shift of x plus the adjacent-hole product. Exactly on the Fibonacci carrier (no adjacent 1s in x), the product vanishes and the first row is a shifted x. The second row has no product correction either, and is up to shift
`y_i = x_(i−1) XOR x_i XOR x_(i+1)`.
At the **third** tick the true output differs from the additive output at exactly the sites with y_i=y_(i+1)=1.

## Exact gap law

Take a labelled cyclic ring of length n≥3. For a nonempty Fibonacci word let the cyclic gaps between successive 1s be d≥2. On the interval from one 1 to the next, both endpoints of y are 1, and an interior site is 1 iff it lies next to exactly one of these endpoints. Consequently a gap of length 2 contributes no adjacent 11 pair, a gap of length 3 contributes three, and every gap of length ≥4 contributes two. Partition the ring's adjacent pairs by those arcs. The exact number of third-tick correction sites is
`3 #(d=3) + 2 #(d≥4)`.
For finite nonempty support on the whole line, add two, one for each exterior half-line. In particular, **the only cyclic tapes on which all three linear updates are exact are the empty tape and the two alternating checkerboards (when n is even)**. The same classification on the infinite line follows directly: a 1 in x forces 1s at distance two on both sides if its own two y-neighbors must vanish. So no nonempty finite defect survives three ticks as an additive one. This addresses linear *at each tick*, not accidental agreement of a later output after an earlier nonlinear correction.

A joint enumerator of labelled cyclic words by holes u and third-tick correction sites v is
`1 − n[z^n] log(1−u*(z²+v³z³+v²z⁴/(1−z)))`.
For k holes, choose one labelled hole and list the k cyclic gap lengths. Each unrooted-in-holes word is counted k times, even if it has rotation symmetry, because the ring positions are already labelled. This gives the factor n/k. At n=12, the exact spectrum (corrections → word count) is 0→3, 2→60, 4→84, 5→72, 6→28, 7→24, 8→48, 12→3. The 322 inputs are not the 89 comoving short cycles or the 89 selected tournaments.

For uniform labelled Fibonacci rings as n→∞, the limiting density of correction sites is
`(3φ^(−3)+2φ^(−2))/(1+φ²) ≈ 0.40688837`.
Indeed the transfer matrix [[1,1],[1,0]] has Perron vector (φ,1), giving stationary 1-density 1/(1+φ²). After leaving a 1, the return gap is 2 with probability p=φ^(−2), then 3 with probability qp for q=φ^(−1), and at least 4 with probability q². The transfer-matrix power yields this limiting law for every fixed local pattern, and the correction indicator itself is a fixed local pattern. Equivalently count the gaps of lengths 2 and 3 and subtract them from the number of holes in the gap law.

## A marked tournament read, not a conjugacy

Make two ordered roots and one ordered vertex per ring site, point each root toward site i according to y_i (first root) and y_(i+1) (second root), and orient all other arcs by any fixed convention. The third-tick correction count is the size of the two roots' common out-neighborhood on the site bank, or the mixed product of the two marked cut rows. The relation that the second row is a **shift of the first** is extra data, not implied by the root degrees or by an unmarked tournament. Compare [the archived four-channel cut test](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/lagrange_recursive_tournament_operation_triangle_and_four_channel_cut_20261211.md), where row/column margins similarly lose a mixed interaction. This does not predict Hamilton-cycle counts, solve Erdős #600, or transfer to full integer Gilbreath dynamics.

## Replay

Checked 5,771 cyclic words at lengths 3 through 16 by independently applying the literal Rule 30 update and counting corrections.

```js
const op = b => b.map((x,i) => b[(i+b.length-1)%b.length] ^ (x|b[(i+1)%b.length]));
let checked=0;
for(let n=3;n<=16;n++){
  const H={};
  for(let m=0;m<1<<n;m++){
    const x=Array.from({length:n},(_,i)=>m>>i&1);
    if(x.some((a,i)=>a&&x[(i+1)%n]))continue;
    const y=op(op(x.map(a=>1-a)));
    const additive=y.map((a,i)=>a^y[(i+n-1)%n]^y[(i+1)%n]);
    const weight=op(y).reduce((s,a,i)=>s+(a^additive[i]),0);
    const holes=x.flatMap((a,i)=>a?[i]:[]);
    const gap=holes.reduce((s,a,j)=>{
      const d=(holes[j+1]??holes[0]+n)-a;
      return s+(d===3?3:d>=4?2:0);
    },0);
    if(weight!==gap)throw Error([n,m,weight,gap]);
    H[weight]=(H[weight]??0)+1; checked++;
  }
  if(n===12)console.log(H);
}
console.log(checked);
```
