# A quadratic cold prefix needs only a linear gap cap

The archive's triangle-as-two-axes construction suggests an increasing-step alternative to [the primorial alternating first-hot family](https://github.com/eliottcassidy2000/math/blob/f12d95b7349cec0c5b1f700a18aa7889593a1752/research/heraclitus_gilbreath_primorial_alternating_first_hot_exact_arc_gate_20261214.md). The relevant feature is not a large covering modulus: it is the small image of a quadratic at every odd prime.

For any desired number j≥0 of cold comparisons and hot half-height 1+3k (k≥1), take full gaps
```
2,4,…,2(j+1), 2(j+2)+6k.
```
Starting at offset zero, the original labels are i(i+1)=2T_i for 0≤i≤j+1. The final label is (j+2)(j+3)+6k. Adjacent cold gaps differ by 2, the last jump is 2+6k, and the maximal raw gap is 2j+4+6k. These offsets are wheel-admissible at every prime:
- At 2 they are all even.
- At 3 the final shift 6k is zero, so every selected residue lies in the image of the same quadratic; it misses one residue.
- At any prime p≥5 the quadratic image has (p+1)/2 residues, by completing the square. Adding one point gives at most (p+3)/2<p.

Thus at raw even cap B≥10, a cold delay of (B−10)/2 is admissible with hot half-height 4. This is a lower bound for the best cap-dependent delay, not an optimal claim. On the interior strip the first excess front has half-height 3k and moves one column left per row until it reaches the chosen boundary, by [the first-hot transfer](https://github.com/eliottcassidy2000/math/blob/c06b227324a5d80d703b2a1b9150e4f5e68cfa18/research/gilbreath_mixed_ternary_first_hot_entry_and_cold_prefix_20261214.md). The shape proof gives no consecutive-prime occurrence; it does not reach the wall at 2.

The same argument permits a bounded number r of displaced quadratic points: choose every displacement divisible by the product of primes ≤2r+1, including 2. For primes >2r+1 the quadratic misses more than r residues, so these displaced points cannot spoil admissibility. This is a finite-exception mechanism, not a statement about arbitrary prime tape.
