# Deobfuscation by testing what survives evaluation: abc and Collatz

The two source trees supply complementary controls. The rational abc reading edition exposes an evaluator that **cannot** distinguish Frobenius decorations on its actual inputs. The Collatz backward-word proof exposes an evaluator whose extra digit **does** distinguish whether two locally valid paths can be extended. Neither is a construction of an absolute shtuka.

## Rational abc: the terminal evaluation is blind to the Frobenius depth

In [WeightedPoint.lean](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/WeightedPoint.lean), the reading of project 11, P.M03901, factors through `evalWitt_liftForm`. At an integer Witt point z it evaluates the polynomial f over a field K of characteristic p at coordinates (z_i mod p)^(p^m). These coordinates are in the prime field, so they are simply z_i mod p. This works for every f over K, not just the terminal form, and does not require its coefficients to be in the prime field because the evaluator acts on the coordinates. It does *not* erase m from the construction or membership proof. The contradiction uses p not dividing bc and the value (bc)^(2κ+1). The [comparison draft](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Integration/Contradiction.lean) identifies the recursive null filtration and prime selection at their original types. Those are useful places to search for a real comparison map. The reading edition is conditional and uncompiled by its own account; MIT's verification is for the original projects.

Control experiment for this form of blindness: over F_(p^f), feed a coordinate α of degree f over F_p and read the coordinate itself. Equality α^(p^m)=α^(p^n) holds exactly when f divides m−n. Probing several degrees records m modulo their lcm, not a global m. In particular the degree-one integer evaluation supplies no such information. This is a test for an interface, not a claim that these extension-field probes are allowed in the original argument.

## Collatz: a one-trit extension guard composes

Use the [source's backward binary words and validity lemma](https://github.com/anotb/collatz-density/blob/main/main.tex). A block of e−1 inverse even steps followed by an inverse odd step sends n to (2^e n−1)/3. For a fixed word of length B with d odd steps the endpoint is 2^B(n−off)/3^d, and the word is legal precisely on n≡off mod 3^d. The quotient must still be a unit mod 3 if a later block is to contain another odd step: when an endpoint is zero mod 3, inverse even steps cannot change that fact. Thus out of the three lifts of the legal input residue mod 3^(d+1), exactly two pass the guard. Example at n=7: words 0100 and 0001 both have length 4, one odd step, and the same legal input class (1 mod 3), but endpoints 36 and 37 respectively. The first cannot take any further inverse odd step.

Let L_d(n) be the least number of binary steps to take exactly d odd steps and end at a unit. Terminal even steps cannot improve this minimum. For d=0 the cost is zero on units and infinity otherwise. For d≥1, the full state is n mod 3^(d+1); nonunits are infeasible. The exact recurrence takes the minimum of e+L_(d−1)((2^e n−1)/3) over e≥1 with 2^e n≡1 mod 3. To compute, reduce 2^e n mod 3^(d+1) before dividing out. For a unit, one of e=1,2 has the required parity; that exponent and the one two larger give quotient residues differing by 2^e n mod 3, so at least one stays a unit. Thus 4d is always sufficient and truncates the search without an assumption about optimal paths.

| Odd steps d | Worst guarded length | First worst residue | Number at worst |
|---:|---:|---:|---:|
| 1 | 4 | 7 | 1 |
| 2 | 7 | 25 | 1 |
| 3 | 10 | 79 | 1 |
| 4 | 12 | 79 | 3 |
| 5 | 14 | 79 | 9 |
| 6 | 17 | 2023 | 1 |
| 7 | 19 | 565 | 3 |
| 8 | 21 | 1654 | 6 |
| 9 | 23 | 2023 | 9 |
| 10 | 25 | 9475 | 19 |
| 11 | 27 | 34585 | 33 |
| 12 | 29 | 26809 | 54 |
| 13 | 31 | 142126 | 63 |

These are maxima over units, not over odd inputs only; every residue also has an odd representative. Independent direct word enumeration agrees through d=5. In particular any positive 3-adic unit **integer** admits a guarded 13-odd-step block within 31 binary steps. Iterate on the actual endpoint to concatenate k such blocks within 31k steps, or pad each block with inverse even steps to exactly 31k. This is a bound on unrestricted backward routing, not a new Collatz convergence or density bound. The paper's real-height, disjointness and counting obligations are separate.

Reproduce the finite calculation with this standalone JavaScript:
```js
let prev = Uint8Array.from([255, 0, 0]);
for (let d = 1; d <= 13; d++) {
  const M = 3 ** (d + 1), row = new Uint8Array(M).fill(255);
  let max = 0, first = 0, count = 0;
  for (let n = 1; n < M; n++) {
    if (n % 3 === 0) continue;
    let a = n, best = 4 * d + 1;
    for (let e = 1; e < best; e++) {
      a = 2 * a % M;
      if (a % 3 === 1) best = Math.min(best, e + prev[(a - 1) / 3]);
    }
    if (best > 4 * d) throw Error("guard failed");
    row[n] = best;
    if (best > max) { max = best; first = n; count = 1; }
    else if (best === max) count++;
  }
  console.log(d, max, first, count);
  prev = row;
}
```

## Atlas connections used to choose the tests

- [Quotient cover vs physical lift](https://github.com/eliottcassidy2000/abstract-structures/tree/main/quotient-clique-cover-vs-physical-lift) suggested testing equality of the legal residue without identifying the endpoint; that produced the 36/37 pair.
- [Witness-preserving projections](https://github.com/eliottcassidy2000/abstract-structures/tree/main/witness-preserving-projections) suggested identifying both a read that necessarily loses the transport and one that preserves the claimed distinction; those are the integer vs degree-f evaluation tests.
- [Certificate polarity](https://github.com/eliottcassidy2000/abstract-structures/tree/main/certificate-polarity) suggested looking for a finite certificate of failure to extend, rather than a certificate for every possible suffix. Here the one blocked lift is the single congruence endpoint≡0 mod 3.

Next source question: locate a comparison between two distinct labeled evaluation charts *before* the integer-Witt evaluation, and test whether it intertwines the marked data on overlaps. A common blind endpoint is not evidence of such an intertwiner.
