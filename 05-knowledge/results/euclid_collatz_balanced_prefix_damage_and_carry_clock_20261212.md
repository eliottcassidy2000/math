# Balanced Collatz parity edits: finite-support exceptions and an exact damage clock

Two different finite parity prefixes followed by the same fair suffix can produce inverse binary strings that differ **only in the prefix**. The exact criterion is equality of both the odd-step count and the canonical terminal carry. Otherwise their inverse strings disagree on a positive density, with a formula depending just on the slope and the reduced carry denominator. This extends [Ramanujan's single-flip Haar inverse law](https://github.com/eliottcassidy2000/math/blob/32d24c2fd808a1d54f669e1fa9de03540e1833e9/05-knowledge/results/ramanujan_collatz_single_parity_flip_haar_inverse_damage_20261212.md). It concerns the 2-adic inverse parity map, not positive-integer convergence.

## Arbitrary finite edits

For a parity word of length j and weight k, take its canonical source residue r in [0,2^j) and its terminal carry t=T^j(r). Writing a source as r+2^j N gives terminal value t+3^k N. The carry satisfies 0≤t<3^k. Inductively the next branch uses one of t,t+3^k as input; an even step keeps the result below 3^k, and an odd step keeps it below 3^(k+1). For k>0 the carry is a unit mod 3: the last odd step makes it a unit, and future even divisions preserve that.

Compare two same-length prefixes, ordered so that tail variables obey N_1=M N_2+c with M=3^b≥1 from the difference b in odd counts, and c of reduced denominator q=3^h. The common suffix makes N_2 Haar. At high binary bit i the source bit of N_2 cancels in the discrepancy because M is odd; the remaining indicator is whether M u_i+c_i/2^i falls in an odd-numbered unit interval, where u_i is the fractional value of the lower i bits and c_i is c modulo 2^(i+1) in the standard range.

For t modulo 2, this test has probability as a function of a continuous uniform u:
\[
 f_M(t)=\frac{M-1}{2M}+\frac{\min(t,2-t)}{M},\quad 0\le t\le2.
\]
The interval of length M consists of an even-length part plus one unit accounting for the triangular correction. As in the one-flip law, integer c limits to t=0 or 2; for q>1 the offset asymptotically follows the unit orbit 2w/q as w runs over the units modulo q. Their average of min(t,2−t) is 1/2+3/(2q²), by summing the first half of the units. Hence almost surely the disagreement density is
\[
 \frac{M-1}{2M}\quad(q=1),\qquad \frac12+\frac{3}{2M q^2}\quad(q>1).
\]
For the strong law, approximate u_i by its last K preceding fair digits, bound the discontinuity using the finitely many boundary cells, and apply the ordinary strong law to each residue phase on disjoint K-windows; then let K tend to infinity. This is the same bounded-window argument as for a single flip.

In particular, zero density occurs iff M=1 and c is integral. When the counts match, t_1,t_2 lie in [0,3^k), so integral c forces t_1=t_2 and c=0. Then the source tails actually coincide. For example the parity prefixes 100 and 001 (in time order) have residues 5 and 4, both ending at 2; after any shared suffix the two sources differ only in their low bit.

## Random balanced prefixes and the carry clock

Choose two independent uniform length-j prefixes of a prescribed weight k≥1. Let a_i be the increasing positions of the ones of a prefix, indexed from zero. Its carry modulo 3^k is
\[
 t \equiv \sum_{i=1}^k 3^{k-i} 2^{a_i-j}\pmod{3^k}.
\]
The period P of 2 modulo 3^k is 2·3^(k−1). Partition the time positions into full blocks of size P plus a partial block. Unless two chosen positions lie in the same block or some lies in the partial block, the residues of the ordered positions modulo P are independent uniform conditional on the chosen full block indices. The bad event has probability O(k²P/j) by a pair union bound. On the good event the last term is uniform across units, and independent of the earlier terms which are all divisible by 3; their sum is therefore exactly uniform across units. Thus the carry law has total variation error O(k²3^k/j) from uniform on the units. In particular this tends to zero for fixed k or k≤(1−δ)log_3 j.

For two independent unit carries, v_3 of their difference is zero with probability 1/2, is l with probability 3^(−l) for 1≤l<k, and the carries are equal with probability 1/(2·3^(k−1)). Thus the chance of prefix-only damage tends to that last value for fixed k. For each other case use q=3^(k−l) in the density formula with M=1. Summing gives mean density 1/2−3/(2·9^k) under the ideal uniform clocks, with O(k²3^k/j) absolute error for the actual random prefixes.

Literal controls check 8,190 carry bounds, 4,594 coincident-carry continuations and 32 exact unit-clock averages.

```js
function replay() {
 function step(x){return x&1?(3*x+1)/2:x/2;}
 let checks=0,pairs=0,clocks=0;
 for(let j=1;j<=12;j++){
  const H=Array.from({length:j+1},()=>[]);
  for(let x=0;x<2**j;x++){let z=x,k=0;for(let i=0;i<j;i++){k+=z&1;z=step(z);}
    if(z<0||z>=3**k||k>0&&z%3===0)throw Error("carry bound");H[k].push([x,z]);checks++;}
  for(let k=0;k<=j;k++){const N=H[k];for(let l=1;l<N.length;l++)if(N[l][1]===N[l-1][1]){
    let a=N[l][0]+5*2**j,b=N[l-1][0]+5*2**j;for(let t=0;t<j;t++){a=step(a);b=step(b);}
    if(a!==b)throw Error("carry match");pairs++;}}
 }
 for(const d of [1n,3n,9n,27n])for(let h=1;h<=8;h++){
  const q=3n**BigInt(h);let r=0n,c=0n;
  for(let x=1n;x<q;x++)if(x%3n){r+=(d-1n)*q+4n*(x<q-x?x:q-x);c++;}
  if(r*q!==c*(d*q*q+3n))throw Error("average");clocks++;
 }
 return {checks,pairs,clocks};
}
console.log(replay());
```
