# Smaller modular alphabet certifies the widened guard under faults

Use the [combined mixed envelope](https://github.com/eliottcassidy2000/math/blob/4f36720970f7f42e64c14fcc5892bd718a8d2d5e/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md) and verify the actual passing row, not all guard verdicts. The [one-query lower bound](https://github.com/eliottcassidy2000/math/blob/12fc27b4227dedf90da38d60351ba219e3588aa3/research/gilbreath_248_guard_modulus_six_certifies_without_exact_pins.md) needs six residues for a single modular interval check. Paying one additional query suffices with a **three-residue alphabet** at fault distances D=1,2,3, and is optimal among modular interval queries of modulus at most five.

Let a,b,c be the deficits of the heights at +16,+41,+98 from their actual values, divided by four, so a,c∈{0,1}, b∈{0,…,5}. Over F3 define A=a+c and B=b. Every linear form in A,B is one permitted weighted interval probe on [16,98]: use the corresponding residues as the weights at +16,+98 and +41, and weight three for nuisance sites and for zero residue weights. Center against the actual sum and divide by four before reducing modulo three.

A=B=0 implies a=c=0, and b is 0 or 3. The latter alternatives make +41 equal to 22 or 10. Both conditions certify the guard with every other supplied switch free. The case 22 is in the exact mark bank; the case 10 follows from the same verified decision diagram via the conditional test below (and from the stronger outside-mark characterization in the six-residue proof).

Use A,B clean; A,B,A+B at distance two; and A,B,A+B,A−B at distance three. Each of the latter four directions is a distinct projective line of linear forms on F3², so any nonzero answer vector (A,B) makes at least three of those reports nonzero. This gives **2 clean queries, 3 with one erasure, and 4 with one lie** using ternary replies, even though a modulus-six read may be repeated just 1, 2 or 3 times respectively.

For the lower bound with any moduli ≤5, use the [sharp noisy alphabet obstruction](https://github.com/eliottcassidy2000/math/blob/7be4f2ec7d6ea156ef466e5a403fcfd1eb798316/research/gilbreath-guard-six-residue-fault-proof.md): with D=2e+s+1 queries, let the first s replies be erased. The first live small-modulus query admits an actual/failing pair with the same reply, and their remaining 2e replies can be reconciled. Thus at least D+1 queries are needed. This exactly matches the stated upper bounds for D≤3, but not necessarily for larger budgets. Repeating full four-query blocks and the analogous remainder banks gives D+ceil(D/3) queries for any D, with no optimality claim past D=3.

To reproduce the needed conditional check, append to the [linked mixed-envelope replay](https://github.com/eliottcassidy2000/math/blob/d45d1326e83d1aebc07ee6074b42ed0dd753eeac/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md). The helper `check` already pins +98 at 4.
```js
for(const value of [22,10])
  if(check(c,hot,{16:6,41:value},h).bad.length)
    throw Error("ternary zero fiber");
for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a||b){
  const w=[a,b,(a+b)%3,(a-b+3)%3];
  if(w.filter(x=>x).length!==3)throw Error("distance");
}
```
