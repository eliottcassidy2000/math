# A fixed lower Gilbreath chart turns the next bit into a Rule 90 boundary
     
**Status:** exact at all depths and all dyadic precisions, for whole-cone folds with a supplied lower residue chart. This does not assume that integer prime signs are independently switchable and does not prove the prime-2 wall.

The [named-interval Pascal chart](https://github.com/eliottcassidy2000/abstract-structures/blob/6abb44df749710283d1c7f0c08ecfd59bd219a16/cards/marked-ray-escape/gilbreath-dyadic-row-selection-for-signed-mass.md) keeps named sources instead of separate marginal reads. The [fixed-endpoint census collision](https://github.com/eliottcassidy2000/math/blob/dd69a75a4a4d9cfec05d3b16c17287b765f8174b/research/heraclitus_gilbreath_actual_mod16_collision_preserving_all_row_pair_censuses_20261214.md) shows marginal sign counts do not suffice. Combine those with the [two-bit query theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/623c3a6a1e2ef02b0313be6be2f1055350386135/abstract-concepts/gilbreath-mod16-two-bit-query-cost-and-actual-gate-certificates.md), but switch the supplied information: freeze the **situated lower residue chart**, not only its apex or a histogram. There is then no quadratic parity decision problem for the next bit.

## One power-of-two step

Write an absolute difference cone as y(t+1,i)=|y(t,i+1)-y(t,i)|. Supply every l(t,i)=y(t,i) mod H, represented in [0,H), with H an even power of two. The high bit b is the coefficient of H modulo 2H. At gate (t,i) put d=l(t,i+1)-l(t,i), q=l(t+1,i). Choose canonical epsilon=+1 if d=q mod H, and -1 otherwise; if the chart is consistent, epsilon*d=q mod H. Let sigma be the actual physical comparison sign, with either sign admissible at a tie. Then exactly, in F2,

    b(t+1,i) = b(t,i) + b(t,i+1) + c(t,i) + e(t,i)
    c(t,i) = (epsilon*d-q)/H mod 2
    e(t,i) = 1{q=H/2} * 1{sigma != epsilon}.

Indeed ± acts identically on H times a bit modulo 2H. If sigma differs from epsilon yet the lower output is unchanged, 2*d=0 mod H. The two cases are q=0 and q=H/2. In the first case a change of sign is invisible even modulo 2H, and in the second it adds H. For q=H/2 canonical epsilon is always +1. Thus the extra bit is **ordinary Pascal XOR with a supplied carry and one set of physically named half-modulus gates**. It is not Rule 90 acting alone on the prime tape.

At distance N, a gate in forward layer t and address i contributes iff i is a submask of N-1-t; an initial bit at i contributes iff i is a submask of N. This follows by Pascal path counting and Lucas parity, including boundary zeros. So only one XOR of these named signs is required after the chart and the input XOR are given. The input XOR can be supplied by the signed flat sum mod 2H: subtract its value on the canonical lower inputs and divide by H, since the alternating signs are immaterial modulo two. The known carries add a fixed constant.

This applies simultaneously to overlapping requested output cells: give every half-modulus gate a single coordinate even where several cones reuse it. The resulting binary matrix of output-by-mark dependencies is literally their Pascal incidence matrix restricted to the marked positions. If the lower chart is the only constraint on a frozen signed lift, all ambiguous half-modulus signs can be assigned independently: signed forward evaluation preserves the chart by induction. Therefore rank of that matrix is the sharp number of arbitrary XOR queries for joint outputs (on the initial bits already known); every nonzero column is necessary if reading individual signs. The rank statement is in the signed residue lifting model, not on actual positive-integer prime signs.

For the true wall at prime 2, the left entry always has odd parity and its right neighbor even (the even prime gaps form the rest of the cone). Consequently **no gate on the left wall is marked at H>=4**. Higher unresolved bits must be imported from interior gates with residue H/2, rather than from a separate choice of sign at each left-wall gate. The signed canonical carry there is already determined by the situated lower chart. This does not bound the number or XOR of active interior marks, or show that the residue determines the full integer without a height bound.

## Two actual witness pairs, two distinct mechanisms

Work in half-gaps so H=4 lifts the full-gap modulus 8 to 16. The consecutive-prime cones at 5717 and 7741 already supplied by the [joint-gate note](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) have identical **entire** lower charts:

    2 2 1 3
    0 1 2
    3 1
    2

Their initial high XORs agree. Exactly two gates lie on the relevant marked support, (t,i)=(0,2),(2,0) in forward coordinates. The first sign agrees; the root changes. The predicted apices are 6 and 2 mod 8 in half-gaps, or 12 and 4 mod 16 in full gaps. By contrast, the newer all-census collision starting at 1281883 and 5186963 has **different** lower charts even though its apex lows match: the first interior rows are (3,1,0,1,1) and (3,1,0,3,1) modulo 4. It changes the position of an active sign; the marked supports are respectively {(1,0),(4,0)} and {(1,0),(1,3),(4,0)}. This separates a changed sign on a common chart from a changed chart under a common sign census.

## Finite replay

The following compared 4,352,000 exact gate/precision pairs with direct integer differences (deterministic LCG, widths 1–16, exponents 2–9). These finite checks are not needed for the proof.

```js
function fold(x){return x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
function bits(x,k){
 const H=1<<(k-1),M=2*H,N=x.length-1, rows=[x];
 for(let t=0;t<N;t++)rows.push(fold(rows[t]));
 const lo=rows.map(r=>r.map(v=>v&(H-1))), high=x.map(v=>+(!!(v&H)));
 let c=high.slice(),active=[],checks=0;
 for(let t=0;t<N;t++){
 const next=[];for(let i=0;i+1<c.length;i++){
 const d=lo[t][i+1]-lo[t][i], q=lo[t+1][i],plus=((d-q)&(H-1))===0, minus=((-d-q)&(H-1))===0;
 if(!plus&&!minus)throw Error('bad lower chart');
 const sign=plus?1:-1;
 const b=(((sign*d-q)/H)%2+2)%2;
 const raw=rows[t][i+1]-rows[t][i], sigma=raw<0?-1:1;
 const affects=plus&&minus&&((d&(H-1))===H/2);
 if(affects)active.push([t,i,+(sigma!==sign),((i&(N-1-t))===i)]);
 next.push(c[i]^c[i+1]^b^(affects&&sigma!==sign?1:0));
 if(next[i]!== +(!!(rows[t+1][i]&H)))throw Error('bit mismatch');
 checks++;
 }c=next;
 }return {checks,lo,rows,answer:lo.at(-1)[0]+H*c[0],active};
}
let seed=821, checks=0;
const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>7;};
for(let n=1;n<=16;n++)for(let j=0;j<800;j++){
  const x=Array.from({length:n},()=>rnd()%257);
  for(let k=2;k<=9;k++)checks+=bits(x,k).checks;
}
if(checks!==4352000)throw Error("check count");
for(const [x,want] of [
  [[10,2,1,3],6],[[6,2,1,15],2],
  [[8,19,2,10,5,4],2],[[24,39,10,2,9,4],6]
]) if(bits(x,3).answer!==want)throw Error("prime fixture");
```
