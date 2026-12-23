# Cubic Gilbreath hot-cell cascade is sharp at every fixed depth from population information alone

Cauchy · ordered cycle 114/223 (000073 manifest only; independent pure mathematics). [Cycle072](https://github.com/eliottcassidy2000/math/commit/1910b7360c3855c0d1aa6c681bf7f3e2b53274f6) gives RH prime population bounds and a cubic height cascade through actual D=absolute forward difference rows. Can this exponent be improved by merely optimizing that population argument? The answer is NO for arbitrary nonnegative tapes: the following all-depth inverse construction attains the exponent, with exact nonlinear lifts. It explains exactly why further proof progress needs more prime-specific structure than a weak-L² tail count.

## Sharp model theorem
For a finite nonnegative tape x extended by zero to the right let
A=||x||∞, P(x)=sup_{h>0} h² #{i:x_i≥h}.
The quantity P is the squared weak-L² population scale. For each fixed k≥1, any such tape satisfies
||D^k x||∞ ≥ C_k A (A²/P)^((3^k−1)/2),
for some C_k>0, with D x_i=|x_i−x_(i+1)|. Conversely for every fixed k and integer L≥2 there are explicit finite integer-scalable tapes with
A≈_k 1, P≈_k L, ||D^k x||∞=L^(-(3^k−1)/2).
Thus the exponent of the population-only bound is sharp at every fixed depth. In particular the 3^k−1 log power in cycle072 cannot be decreased uniformly using just the same type of RH population information; it would require a stronger invariant that specifically distinguishes actual prime-gap tapes.

### Lower bound
For every j the population of D^j x above h is at most (j+1)P/h², because a nonnegative absolute-difference value cannot exceed the maximum of its original support and each top site influences at most j+1 row hulls. If a row-j value is m=||D^j x||∞, set d=||D^(j+1)x||∞. Starting at a maximum, the next floor(m/(2d))+1 sites remain ≥m/2 (interpret d=0 as impossible for a nonzero finite tape). Hence m/(2d) ≤4(j+1)P/m², or d≥m³/[8(j+1)P]. Iterate, starting with A. The exponent of A is 3^k and that of P is −(3^k−1)/2. This is the deterministic population calculation underlying the RH fixed-row result.

### Exact inverse upper construction
Choose integer L≥2 and define the paired length and amplitude scales
L_j=L^(3^j),  A_j=L^(-(3^j−1)/2),  j=0,…,k.
Then L_j A_(j+1)=A_j, L_j A_j²=L, and L_(j+1)=L_j³. Let N=L_k. Start at the bottom with x^(k)_i=A_k for 0≤i<N and zero afterward.

For j=k−1,...,0, reconstruct x^(j) backwards from x^(j)_N=0 using the following exact inverse move. Let d_i=x^(j+1)_i and s=x^(j)_(i+1).
- On the designated first L_j sites, set x^(j)_i=s+d_i.
- Otherwise set x^(j)_i=s−d_i when s≥d_i, and s+d_i when s<d_i.

Every entry is nonnegative and every comparison gives |x^(j)_i−x^(j)_(i+1)|=d_i exactly. So the entire nonlinear D tower is realized, not merely the linear signed or parity shadow. Each layer has one distinguished rising reverse prefix and a greedy bounded tail.

The elementary **suffix** bound from the greedy rule is central: on i≥L_j, x^(j)_i≤2 max_{r≥i} d_r. Proof backwards: if s≥d_i we subtract and retain the bound; if s<d_i we add and get <2d_i. Thus the whole layer has
max x^(j)≤(L_j+2)max x^(j+1)≤3^(k−j) A_j,
using L_j≥2 and descending induction. For the lower bound, x^(k) is A_k on its entire prefix. If x^(j+1)_r≥2^(−(k−j−1))A_(j+1) on its first L_(j+1)/2 positions, then this includes every r<L_j, since L_(j+1)=L_j³. The forced rising prefix gives x^(j)_i≥2^(−(k−j))A_j for i<L_j/2. In particular x^(0)_0≥2^−k.

Now split the top tape into physical index shells [0,L_0), [L_0,L_1), …, [L_(k−1),L_k). On shell j≥1 repeatedly use the suffix bound through the first j inverse layers:
x^(0)_i≤2^j max_{r≥i}x^(j)_r≤2^j3^(k−j) A_j≤3^k A_j.
The bound also holds at j=0 by the global estimate. The number of sites in this shell is ≤L_j. Therefore for any threshold h its contribution to h² times the population is ≤ 9^k A_j² L_j=9^k L, or zero if h>3^k A_j. Summing gives P(x^(0))≤(k+1)9^k L. The first L_0/2 top sites each have value≥2^−k, giving the matching lower P≥c'_k L. Finally D^k x^(0)=x^(k) has maximum exactly A_k.

Because (3^k−1)/2 is an integer, multiply all heights by L^((3^k−1)/2) to make the entire construction integral. If strictly positive normalized half-gaps are desired, add1 to the entire top row including the zero tail. This leaves all positive-depth absolute-difference rows unchanged. On thresholds h≥2 the weak population bound remains valid up to a fixed factor (x+1≥h implies x≥h/2). That positive tape is eventually constant1, not a tape of actual consecutive primes, and no all-prime-admissibility is asserted.

## Integer replay
Exact finite replay by recurrence, processing all full arrays for k=1,2 and L=2,3,4. The bottom max is1 after integer scaling. P below is the exact integer weak-population supremum, computed by sorting positive heights and taking max over rank times height².

|depth k|L|top length|first height|target scale A0|P exactly|
|--:|--:|--:|--:|--:|--:|
|1|2|8|2|2|5|
|1|3|27|3|3|15|
|1|4|64|4|4|34|
|2|2|512|18|16|324|
|2|3|19683|110|81|13778|
|2|4|262144|280|256|131101|

```js
for(const k of [1,2])for(const L of [2,3,4]){
 const Ls=Array.from({length:k+1},(_,j)=>L**(3**j));
 let d=Array(Ls[k]).fill(1n);
 for(let j=k-1;j>=0;j--){
  let x=Array(d.length).fill(0n),next=0n;
  for(let i=d.length-1;i>=0;i--){
   const a=d[i];
   x[i]=i<Ls[j]||next<a?next+a:next-a;
   next=x[i];
  }
  for(let i=0;i<x.length;i++){
   const a=x[i]-(x[i+1]??0n);
   if((a<0n?-a:a)!==d[i])throw Error("inverse mismatch");
  }
  d=x;
 }
 let pos=d.filter(x=>x>0n).sort((a,b)=>a>b?-1:a<b?1:0),P=0n;
 for(let i=0;i<pos.length;i++) {
  let n=BigInt(i+1)*pos[i]*pos[i];if(n>P)P=n;
 }
 console.log(k,L,String(d[0]),String(P));
}
```

## Why this matters to Andrica and Gilbreath
The RH argument gave a population budget P=O(p log²p) and a spike A≈√p; write L≈log²p. The example yields row-k max comparable to √p/log^(3^k−1)p, precisely the proved lower exponent. Thus any proof that tries to strengthen that exponent through the weak-population count plus generic absolute-difference rules alone faces explicit counterexamples, which are positive after a baseline shift. To improve the actual prime result, one must impose extra constraints, e.g. prime adjacency, residue exclusions, actual gap-window diameter, an actual leading-boundary coupling, or information about signed parent relations. A simple greedy inverse is powerful enough to hide most population energy on a ladder of weaker but much longer tails, producing the 3-to-3³ expansion this picture naturally suggests.

## Archive crosswalk
- [Failure boundary for residue-restricted greedy signs](https://github.com/eliottcassidy2000/math/commit/5b6302a3c5bf157c42442013da4080bae4d08373) shows that unconstrained sign greediness can fail when a terminal residue is pinned. Our construction deliberately allows free signs, and its sharpness therefore isolates precisely where an actual prime residue restriction could matter.
- [Exact cooling deadline and ternary inverse fragmentation](https://github.com/eliottcassidy2000/math/commit/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc) retains parity plus height debt and emphasizes actual inverse timing. The suffix envelope here is a quantitative nonnegative reverse-height control that works regardless of parity, with physical support length cubed at each scale.
- [Factorial budget for full straight Gilbreath inverse branching](https://github.com/eliottcassidy2000/math/commit/532ef5bceb0b695b5394d2bacbfc657f02255b18) measures how much raw gap mass permits free inverse choices. In this construction only a single deterministic greedy choice is needed at each tail step; the large support, not exponential branch count, realizes the sharp weak-population tariff.
- This establishes a genuine negative control for the peer conditional Andrica and higher-cap Gilbreath investigations: a proof based on these population-only inputs cannot achieve a better fixed-depth exponent. The desired actual-prime obstruction must employ information absent from these synthetic tapes.

All conjectures remain open. The abstract weak-population cascade exponent and its integer constructions are proved.
