# Cap-three safety is a two-clock inequality

Take any finite or infinite sequence of heights in {0,1,2,3} starting with 1. Let I_i be the index of the most recent interior input (1 or 2) at or before i. Let J_i be the most recent 1 in the Pascal wall parity tape at or before i. Index from zero. Then the full left wall stays in {0,1} **if and only if**

    I_i + J_i ≥ i   for every i.

The parity tape is a bijective triangular code. Thus the locations of the interior inputs and the Pascal wall bits are two independent coordinates of the coding problem. The [fixed interior starter with an extreme-only tail](https://github.com/eliottcassidy2000/math/blob/48313f720cc1c14693633711dee30e2f7c051bc4/research/gilbreath-extreme-suffix-wall-code.md) holds I fixed; the inequality gives the general moving-starter rule.

## Proof of the two-clock test

On a prefix through index i let k=J_i+1. This is the first fold at which the entire parity row is even, allowing the empty row, since taking a forward difference shifts the Newton/Pascal coefficients by one. At fold k−1 all entries have odd parity. A depth-(k−1) odd apex is 3 exactly if its k input leaves are all extreme: the [extreme-cone rule](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3d91b2923292b9f7acb075e228697e63c05843/abstract-concepts/gilbreath-cap-three-all-depth-extreme-run-theorem.md) makes the all-extreme apex either 0 or 3, and any interior leaf excludes 3. Thus this all-odd layer has entries 1 or 3.

Assume the previous prefix was safe. If k≤i then all old entries at fold k−1 are 1: the old row has the same all-odd layer, and any 3 in that layer would make its next all-even row nonzero (or would already be a bad wall at the first position). A first nonzero in an all-even row advances one position left per fold through its leading zeros, giving a bad wall. If k=i+1, there are no old entries in the new layer. In either case the new prefix fails exactly if its new final k-window has apex 3: when all apices are 1, all deeper folds are zero and the shallower wall is unchanged. This new k-window is extreme exactly when the trailing extreme run has length i−I_i≥k. Thus safety persists exactly when i−I_i<k, equivalently I_i+J_i≥i. Induction, initialized at the first 1, proves the result.

## An exact threshold for deterministic sparse interior marks

Fix interior positions 0=t₀<t₁<t₂<⋯, with no other interior sites. Choose the input parities after the initial 1 by independent fair bits, and assign the corresponding interior or extreme height. Equivalently take independent fair Pascal wall bits after its first 1. Set L_j=t_(j+1)−t_j−1, the length of the extreme run following mark j (a final infinite run has L_j=∞). Then the infinite wall has positive safety probability **exactly when**

    ∑_j L_j · 2^(−t_j−1) < ∞.

To prove sufficiency, for an index i in this run failure of the clock test means the last K=t_j+1 wall bits are all zero. Its probability is at most 2^(−K). Choose a finite initial segment of wall bits all equal to 1 (positive probability), with the tail sum less than 1/2. Each trailing window crossing that segment is safe, and all other events retain their original fair probabilities. The union bound gives a positive conditional chance of safety.

For necessity discard the blocks with L_j<2(K+1): their contribution is summable because the t_j are distinct integers. Within each remaining extreme block consider occurrences entirely inside that block of one 1 followed by K zeros. The expected count λ is (L_j−K)2^(−K−1), comparable to L_j2^(−K). Different start positions have independent events if their patterns do not overlap, and incompatible events if they overlap. Thus the count has variance at most λ and probability of being positive at least λ/(1+λ), by Cauchy–Schwarz. Any such pattern forces failure. The events for different blocks are independent, and divergence implies infinitely many block hazards almost surely. If a final extreme block is infinite, use disjoint windows of the fixed length K+1 in that block.

Thus the hard boundary for gaps between successive interior marks is around 2^t at position t (not a constant maximum spacing). For example eventual L_j≤2^(α t_j) for α<1 is safe with positive probability, while eventual L_j≥2^(t_j) gives probability zero. This is a synthetic marked model, not a distributional claim about prime gaps.

## Exhaustive finite replay

```js
function checked(A){
 let X=A.slice(),direct=true;
 while(X.length){if(X[0]>1)direct=false;X=X.slice(1).map((x,i)=>Math.abs(x-X[i]));}
 let P=A.map(a=>a%2),w=[];
 while(P.length){w.push(P[0]);P=P.slice(1).map((x,i)=>x^P[i]);}
 let I=0,J=0,clock=true;
 for(let i=0;i<A.length;i++){if(A[i]===1||A[i]===2)I=i;if(w[i])J=i;if(I+J<i)clock=false;}
 if(clock!==direct)throw Error(A);
}
let n=0;function gen(A){checked(A);n++;if(A.length<9)for(let x=0;x<4;x++)gen(A.concat(x));}
gen([1]);if(n!==87381)throw Error(n);
```
