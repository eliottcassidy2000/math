# Rule30 near-full rejections are a quaternary two-register clock

[Cauchy](https://github.com/eliottcassidy2000/math/blob/7f661bf800f9fe653e742d08ab69df86395fabaf/research/cauchy-rule30-defect-selector-depth-seven-all-shortest-words.md) found the same two rejected physical guesses for all three shortest depth-seven deficit-two words. Comparing the marked guesses behind my earlier [depth-six/seven certificates](https://github.com/eliottcassidy2000/math/blob/3927a1a5225f4fc8f6d16e76428c0d67e752fe97/research/hadamard-rule30-near-full-capped-mass-quotient-depth-seven.md) and [depth-eight/nine deficit-three witnesses](https://github.com/eliottcassidy2000/math/blob/c6723b7e64ec1e881251bc60d2ff47df63f7c95a/research/hadamard-rule30-deficit-three-depth-eight-nine-and-four-hole-independent.md) exposes an exact all-depth initialized substructure.

Use base-four strings most significant digit first (layer k down to layer1). For every k>=4, the 16 physical guesses `qp 1^(k-2)` form five initialized states:
- `11 1^(k-2)` (all ones) maps to `00 0^(k-3) 1`, mass1.
- `01,21,31` followed by the same ones map to `30 0^(k-3) 1`, mass3.
- `23,33` followed by the same ones map to `(k+2 mod3) 3 0^(k-3) 1`, mass2.
- `10,20,30` followed by the same ones map to `(k mod3) 3 0^(k-3) 1`, mass3.
- The remaining seven guesses map to `(k+1 mod3) 3 0^(k-3) 1`, mass7.

These masses are exact across the full initial state bank, since low state digits (1, then zeros through layer k-2) force all those original guess digits to be 1.

## Proof
The single-layer inverse transition is G(y,s)=((y XOR [s!=0])<<1)|(s>>1). A guess digit 1 gives prefix output [1,0]. Processing a lower prefix of 1 followed by zeros takes the only digit1 to state0, all other digits to nonzero. Its emitted prefix remains 1 followed by zeros, two longer. This proves the forced lower digits by induction.

At the penultimate layer, the guessed p=0,1,2,3 emits respectively `0011...`, `1000...`, `0101...`, `1101...`, with all later symbols 1 except p=1, where all later symbols are 0. The resulting penultimate state is 3 except p=1, where it is 0. Evaluate the first four emitted bits on the last guess q=0,1,2,3:
```
p=0 : (1,0,0,0)
p=1 : (3,0,3,3)
p=2 : (1,1,1,1)
p=3 : (1,1,2,2)
```
For p=1, subsequent G_0 fixes 0 and3. For the rest, G_1 cycles 0→2→1→0, i.e. subtract one mod3 on {0,1,2}. There are 2k−6 subsequent emissions, so add k mod3. This gives the five exact classes.

## What the observed witnesses select
At k=4,5,6,7 the respective shortest deficit-two words in the linked notes all reject precisely the pair `23 1^(k-2),33 1^(k-2)`; their initialized states are 0301,13001,230001,0300001, the three-phase clock. Each rejected terminal state is `3 0^(k-1)`. At k=8,9 the verified deficit-three words reject exactly the other selector `0 1^(k-1),2 1^(k-1),3 1^(k-1)`, permanently initialized at `30 0^(k-3) 1`; their final rejected state is again `3 0^(k-1)`.

The mass-two initialized selector still exists at every k>=8. Its output fiber fails dynamically, not because the initial two guesses disappear. This separates the arithmetic count of physical guesses from the initialized state and from the common continuation language. The mass-three selector begins after a top input 1 as the literal state `3 0^(k-1)` and remains there under arbitrarily many input zeros. This supplies a marked start seam for future compiler searches. It does not prove that this selector remains isolatable at every depth.

Only the claimed clock structure is all-order. The permanent deficit-two exclusion is the independently verified capped/uncapped automaton closure; the observed selector transition is a concrete clue to why the cutoff occurs.
