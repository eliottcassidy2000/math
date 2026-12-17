# Exactly two six-read five-bit banks certify the prime-2 wall through five million

Extend [Fermat's two adjacent toll repairs](https://github.com/eliottcassidy2000/math/blob/92f2d4b22fa506bcc467b6a63dd831864a71a6bf/research/gilbreath-five-bit-two-adjacent-toll-repairs.md) in the actual consecutive-prime triangle. The first two reads suffice through every prime below **2,634,263**. The minimum fixed full-toll bank for the whole prime prefix through **5,000,000** has **six reads**, and there are exactly **two** minimum banks. Here a bank supplements the low five bits of every path toll; it is not an alternative proof for all primes or a new raw verification record.

## Forced reads and one binary choice

Each coordinate (depth,column) is zero-based, in the same normalized half-gap array starting from the gap 3→5. In the table the earlier mandatory reads have already been restored. The actual entries are supplied so the bank can be used without inferring missing high bits from low residues.

| First failing endpoint with earlier reads | Maximal upper score | Missing sites on one witnessing path |
|---:|---:|---|
| 2,051,893 | 3 | (3, 77,276) = 33 |
| 2,052,059 | 2 | (3, 77,275) = 35 |
| 2,634,263 | 2 | (3, 96,682) = 33 |
| 2,641,993 | 2 | (3, 96,683) = 34 |
| 3,123,931 | 2 | (1, 112,703) = 32 |
| 4,300,487 | 2 | (3, 152,064) = 33 **or** (4, 152,065) = 37 |

The first five paths each have just one remaining underpaid toll and force that individual cell into *any* certifying bank. Induct after restoring each forced cell. The last path is underpaid only at its two displayed sites, so at least one of them is needed. Restoring either one together with the first five makes the forward bound at most 1 at every endpoint through 4,999,999. Therefore there is no other six-read bank, nor any smaller bank. The other candidate for the last read is not implied by the path certificate; both successful alternatives were independently run.

At 4,300,487 the pair of alternatives is not an equality of arbitrary row values: it consists of definite cells on one co-occurring upper-bound path. Neither alternative certifies all primes through ten million by itself. In both cases the next residual failure is at 6,086,809, with a witnessing path containing three further unpaid tolls (7,209984)=42, (8,209983)=33, (11,209984)=32. No minimality beyond five million is claimed.

## Binary-tail Boolean replay and the exact ascent budget

Let g be the true row, f its upper row from truncated or restored sibling charges, and h=(f−g)/2. Both candidate path scores at a cell have the same parity as its true value, so h is a nonnegative integer. With adjacent true heights a,b and missing toll portions Δ_a,Δ_b, exact subtraction yields
```
h' = max(h_left + Δ_b/2 − max(0,b−a),
         h_right + Δ_a/2 − max(0,a−b)).
```
This keeps the actual larger-parent penalty and the missing carry separate. Once the whole true row is binary the missing parts vanish forever. A path's half-slack then pays **exactly one for each transition of its true height from 0 to 1**, and zero for other transitions. A witness arriving with positive half-slack has fewer such upward transitions than its entering budget. With a,b binary, for every s≥1 the threshold set h'≥s is
```
(left_h≥s and not (a<b)) or (left_h≥s+1 and a<b)
or (right_h≥s and not (b<a)) or (right_h≥s+1 and b<a).
```
The true row itself updates by XOR. Thus the binary phase uses word-parallel threshold planes without any rounding. For the five-million replay the true row is binary at depth 130, the largest half-slack there is nine, and both repaired certificates stop with the remaining live threshold empty at depth 323169. At that point every later f stays ≤1. At a failed endpoint, row checkpoints permit a maximizing path to be retraced over short dense windows; the initial nonbinary cone is then replayed with actual tolls in the reported named cells.

## Reproduce

Compile [the C checker](https://github.com/eliottcassidy2000/math/blob/40b3e212813d0974d1926a563197d4934d07600a/research/code/gilbreath-five-bit-binary-tail.c) with ordinary optimizing flags:
```
cc -O3 gilbreath-five-bit-binary-tail.c -o toll
./toll 5000000
./toll 5000000 3 77276
./toll 5000000 3 77276 3 77275
./toll 5000000 3 77276 3 77275 3 96682
./toll 5000000 3 77276 3 77275 3 96682 3 96683
./toll 5000000 3 77276 3 77275 3 96682 3 96683 1 112703
./toll 5000000 3 77276 3 77275 3 96682 3 96683 1 112703 3 152064
./toll 5000000 3 77276 3 77275 3 96682 3 96683 1 112703 4 152065
```
The last two runs print `CERT 5000000 4999999 130 9 323169`. In a failure, the checker prints the failing prime and age, score, source column at the binary-tail boundary, boundary age, maximal boundary half-slack, and missing-toll count, followed by the coordinates and actual values of the missing tolls.

## Three archive moves

- [Unique fixed-prime cover for 78,557](https://github.com/eliottcassidy2000/math/blob/5ae612b81a21301a94741a35cb1ee02df0d3dd63/research/sierpinski-78557-unique-minimal-cover-and-five-candidate-barriers.md): certificate clauses with one admissible prime force every optimum to include it. The first five paths here force their reads for the same reason, then a two-element clause gives the alternatives.
- [Nested weighted Rule 30 covers](https://github.com/eliottcassidy2000/math/blob/5ae612b81a21301a94741a35cb1ee02df0d3dd63/research/rule30-single-parity-weighted-nested-cover-breakpoints.md): thresholds preserve the marked transition counts that an aggregate does not. Here the adjacent h levels determine the shift-or-debit update exactly.
- [First opposite prime ending](https://github.com/eliottcassidy2000/math/blob/5ae612b81a21301a94741a35cb1ee02df0d3dd63/research/gilbreath_prime_first_contact_wider_depth_20261214.md): charge a directional transition at its actual named location. In the binary tail only the ascent 0→1 spends half-slack; charging both directions would produce a false certificate.
