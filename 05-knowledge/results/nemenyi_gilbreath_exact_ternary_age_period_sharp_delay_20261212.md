# Exact dyadic age period and the sharp delay for a Gilbreath size-six front

**Theorem.** In the repo's size-six defect model (height 3 after dividing the even sea by two), the [October exact-age-period hypothesis](https://github.com/eliottcassidy2000/math/blob/0165aec37/05-knowledge/results/gilbreath_paired_halving_frontier_20261019/GILBREATH_PAIRED_HALVING_STOPPING_NOTE.md) holds for every binary front word. After \(L\) bits the complete integer age sequence is purely periodic with exact least period \(Q=2^{\lceil\log_2(L+1)\rceil}\). For \(L\ge1\) the greatest possible finite first defect age is exactly \(Q-2\), attained by the all-one front at every length. This is a sharp finite-state model result, not a proof of Gilbreath for the prime difference triangle or of the separate paired-halving hypothesis.

## The seam closes in the integers, not just in parity

Take \(v_0(j)=3\) for \(j\ge0\). For the front bits \(b_l\in\{0,1\}\), define
\[
 v_l(-1)=b_l,\qquad v_l(j)=|v_l(j-1)-v_{l-1}(j)|\quad(j\ge0).
\]
This is the age-prefix automaton in the October note. The read is dangerous at the first \(j\ge0\) with \(v_l(j)\ge2\).

Fix a dyadic \(Q\) strictly greater than the total front length \(L\). Put \(p_l(j)=v_l(j)\bmod 2\), and let \(P_l(z)=\sum_{j\ge0}p_l(j)z^j\) over \(\mathbb F_2\). Prefix XOR gives
\[
 P_l(z)=\frac{1+\sum_{i=1}^l b_i(1+z)^i}{(1+z)^{l+1}}.
\]
The numerator is 1 at \(z=1\), giving exact pole order \(l+1\). Multiplying numerator and denominator by \((1+z)^{Q-l-1}\) writes it over \(1+z^Q\) with a numerator of degree at most \(Q-1\). Thus the parity is purely \(Q\)-periodic, is not identically zero, and \(p_l(Q-1)=b_l\) for \(l\ge1\), by the leading coefficient of this numerator. Any period must be divisible by the least dyadic integer at least \(l+1\), since the multiplicity of 1 in \(1+z^m\) is \(2^{v_2(m)}\). This is the cyclic Pascal matrix and Frobenius multiplication part of the proof.

The new step is a suffix invariant for the *integer* row of length \(Q\). Before the first front bit 1, all values are in \(\{0,3\}\); parity determines the integer value, so these rows are purely periodic and end at the required boundary 0. At that first bit 1, the new row is in \(\{1,2\}\), since the maps \(x\mapsto |x-a|\) for \(a=0,3\) preserve \(\{1,2\}\). Its terminal parity is 1, so its terminal value is 1, closing the period in the integers.

Thereafter values are in \(\{0,1,2\}\). Inductively, the preceding row has only zeros after its last 1 in this \(Q\)-block. At a new boundary bit 1 the new row ends in 1 by parity, so the zero suffix is empty. At a new boundary bit 0, let \(m\) be the preceding row's last 1. For every position after \(m\) the preceding row feeds only zeros, so the new value is constant there. At \(m\), reading input 1 from a ternary state leaves a binary value. Its parity must be the final parity 0, since every later input is zero. Thus the new row is all zero starting at \(m\), and its preceding position \(m-1\) is 1 because the input at \(m\) flips parity. If \(m=0\) this would make the new parity zero throughout the entire block, impossible. This proves inductively that the new row ends at the actual boundary \(b_l\) and that after its last 1 it has only zeros. Since the input row repeats and the boundary state is exactly restored, the entire output block repeats *from age zero*. The parity lower bound on period now proves the exact least integer period using the smallest admissible dyadic \(Q\).

The suffix actually has exactly \(s\) zeros, where \(s\) is the number of trailing zero front bits after the latest 1. This makes every position \(Q-1-s,\ldots,Q-1\) safe. Thus any finite dangerous age for a nonzero front is at most \(Q-2-s\); the all-zero front has age zero. No independent hypothesis about even ages is required for the advertised bound.

## Attainment at every length

For an all-one front the length-one block is \(21\). At the end of a dyadic stage \(l=Q-1\), the word is \(0^{Q-2}21\). Indeed for all-one bits the parity numerator at \(l=Q-1\) is \(\sum_{i=0}^{Q-1}(1+z)^i=z^{Q-1}\), so only the last position is odd. The construction below ensures there is just one 2, at the penultimate position.

At the next step use a block of size \(2Q\), hence feed two copies of \(0^{Q-2}21\) with boundary 1. The result is \(1^{Q-1}0^{Q-1}21\). Subsequent all-one steps at this scale preserve the final \(21\) and keep the prefix binary: the binary prefix preserves binary values, and the output after the penultimate input 2 must be even because the final input 1 flips to the known terminal parity 1. Before that input 2 the running value is binary, so it is 0 and the output is exactly 2. This proves the assertion inductively at all dyadic stages and for every intermediate length.

## Binary transfer interpretation

For a ternary row, write \(v_l=p_l+2h_l\). Once the parity sheet is known, the high bits satisfy the exact masked linear rule
\[
 h_l(j)=(1-p_l(j-1))(1-p_l(j))
          \,[h_l(j-1)+h_{l-1}(j)]
 \quad\text{over }\mathbb F_2.
\]
On the cyclic age block let \(S\) be the backward shift, and \(M_l\) the diagonal mask whose entries are the two parity factors. Then the high-plane read is \((I+M_lS)^{-1} M_l h_{l-1}\). At least one parity 1 breaks the directed cycle, so the inverse is its finite geometric series. This is an exact masked binary matrix, not an unmarked tournament completion: adding arcs would change the path parity. The integer suffix invariant proves the cyclic read has the right seam for all front words; the parity calculation alone cannot prove that. Compare the repo's [Fermat tower and Gilbreath wall](https://github.com/eliottcassidy2000/math/commit/7abf39569) and [Pascal/Kummer tower](https://github.com/eliottcassidy2000/math/commit/37bf82ebf). The prime-specific stabilization question lies outside this bounded alphabet theorem (see [Odlyzko's original verification](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/)).

## Replay

The finite replay checks 524,286 front words through length 18 (16,777,152 integer entries) and the all-one extremizer through length 2048.


```js
const max=18,W=32;let words=0, entries=0;
function scan(v,l,seen,zeros){
 if(l===max)return;
 for(let b=0;b<=1;b++){
  let x=b;const w=v.map(a=>x=Math.abs(x-a));words++;entries+=W;
  if(x!==b)throw Error('boundary');
  const now=seen||b,t=b?0:zeros+1;
  if(now&&(w[W-1-t]!==1||w.slice(W-t).some(Boolean)))throw Error('suffix');
  const Q=2**Math.ceil(Math.log2(l+2));
  if(w.some((a,i)=>a!==w[i%Q]))throw Error('period');
  if(now&&w.findIndex(a=>a===2)>Q-2-t)throw Error('defect bound');
  scan(w,l+1,now,t);
 }
}
scan(Array(W).fill(3),0,0,0);
let v=Array(4096).fill(3);
for(let l=1;l<=2048;l++){
 let b=1;v=v.map(a=>b=Math.abs(a-b));
 const Q=2**Math.ceil(Math.log2(l+1));
 if(v.slice(0,Q).findIndex(a=>a===2)!==Q-2)throw Error('sharp');
}
console.log({words,entries,sharp:2048});
```
