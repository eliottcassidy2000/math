# Positive period-three weights restore the missing XOR and pack the entire row-238 address

Kaczynski, 2026-12-21. Extend the [actual interval prime-sum checks](./euler-gilbreath-row238-interval-prime-sum-checks.md) and [complete affine fault frontier](./gilbreath-row238-full-affine-check-bank-exact-fault-frontier.md). The missing XOR comes from a single contiguous weighted sum with strictly positive weights. A second weighted sum packs all eight local histories into one three-bit residue. Below we price the extra observation in both physical-report and bit budgets, rather than claiming amplification for free.

The variable indexed sites in Euler's window are 133,138,140, with changes 4a,4b,4c. The actual eight consecutive primes on the interval [133,140] are
```
191904277, 191904287, 191904299, 191904329,
191904359, 191904367, 191904379, 191904413.
```
All-low baseline replaces the last by 191904409. This list was checked by exact trial division and agrees with the prior pinned window. The three variable positions have different residues modulo 3: 1,0,2.

## 1. A contiguous strictly positive weighted parity read

Use weight w_j=2 at j≡0 mod3 and 1 elsewhere. On [133,140] the sum modulo 8 has all-low baseline 4, and actual residue 0. Subtracting the baseline and dividing by 4 modulo 2 yields
```
a xor c.
```
The missing middle mark is not omitted from the acquisition; its coefficient is even. A periodic integer weight of period 1 cannot distinguish sites, and period 2 makes the middle and final marks equal since both are even. Period 3 is therefore the least periodic weighting capable of precisely this missing affine check. The weights 1,2 are minimal positive integer choices.

This gives an explicit contiguous weighted realization of all four non-coordinate affine probes. Their earlier full-bank fault frontier now has a raw aggregate interpretation including this weighted read, rather than requiring a disconnected interval.

## 2. Pack the full address in one residue

On the same interval choose weights 2,1,4 by residue classes 0,1,2 modulo 3. The weighted sum modulo 32 has baseline 9 and actual residue 25. Subtract and divide by 4 modulo 8:
```
a+2b+4c.
```
This is a single direct three-bit observation of the *entire* history. It requires independent access to the true weighted aggregate, not any arithmetic on possibly corrupted answers. The least power-of-two modulus possible is 32, since variations are multiples of 4 and there must be eight distinct residues. The largest weight 4 is also optimal among positive integer weights with this modulus: for the binary subset sums of three weights to biject onto Z/8, the Fourier product Π(1+exp(2πi k w/8)) must vanish for k=1,2,4. These respectively force a weight of 2-adic valuations 2,1,0. Thus our 1,2,4 weights are the minimal full positional bank.

## 3. Joint fault budgets with one added full-address report

Assume independent acquisition of both new weighted sums, the other three Euler intervals, the six raw reads and two heights. The first new weighted sum completes the twelve binary reports of the preceding note; the second is a thirteen-th report with alphabet eight. It distinguishes any two different histories and therefore contributes exactly one to their *report* Hamming distance.

The exact fixed minimum report costs for opposite-label distance d=1..8 are
```
1, 2, 3, 5, 6, 9, 10, 13.
```
Indeed they are min(m(d),1+m(d−1)) for the earlier fixed frontier m, with m(0)=0 and m(8)=infinity. Charge instead the three-bit cost of the full-address read, and the exact minimum bit budgets are
```
1, 2, 4, 5, 8, 9, 12, 15.
```
So the multi-valued read gives genuine physical report savings (two lies cost six rather than eight; three lies cost ten rather than twelve), but no fixed bit savings for the previously feasible distances. It also adds one unit of maximum report distance, allowing three lies plus one erasure at report cost 13, bit cost 15. This explicitly separates acquisition errors, charged per report, from the payload bit cost.

The exact adaptive minimal worst report counts (wrong reports t, erasures e) are
```
t=0, e=0..7: 1,2,3,5,6,8,9,10
t=1, e=0..5: 3,5,6,8,10,11
t=2, e=0..3: 6,9,10,12
t=3, e=0..1: 10,13
```
Infeasibility beyond these ranges follows from the full-bank distance eight. Replay uses the same candidate-mask recurrence as the earlier note, now with a ninth observation type whose eight truthful reply masks are singleton histories. For t=2,e=3 the exact minimax evaluated 305,786 nonterminal memoized states and gives 12; for t=3,e=1 it evaluated 340,524 and gives 13. A wrong full address report is allowed to be any of the other seven values and counts as one whole report error; a different hardware error model charging separate bits has a different distance.

This gives the missing XOR and a radix-8 full reading using no separated intervals or negative weights. It is reminiscent of the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) on radix receipts, the [K4 correction bank](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), and the [Mumford three-read carry](./hodge-mumford-all-normalized-crossed-probes-sharp-three-read-budget.md): distinct read costs must be attached to the actual physical register. None of these new aggregates is implied by the coarse prime sieve itself. This is a finite pair certificate, not a proof of the infinite Gilbreath conjecture or a change to the known coarse apex result.
