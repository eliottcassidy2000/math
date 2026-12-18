# Opposite Henriksson packets: same square data, different zero phase

**Status.** Deduction from the uniform repair estimates and argument in Adam Henriksson’s [degree-25 Selberg-class preprint](https://hexagonmath.org/pdf/2612.03876v1), not a rerun of its Lean development. All local algebra and divisor identities below are independent. This is not a result about Dirichlet or automorphic GRH.

## A pair of completions with identical square reports through N^50

Let P be the paper’s set of N^9 distinct primes immediately above N^16 in its short window, and put Y=N^25. Use the **same** addresses and opposite marked prime inputs c_p=+1 and c_p=−1 on P. Both proofs of the contraction in §3.2 go through: every bound on the prescribed input is an absolute norm bound, and the repair is supported at primes >Y. The two completions F_+, F_- have the same gamma factor, Q and root number. Their local spectra are both unitary in the sense stated by the source. Neither the repair maps nor their signs at unmarked primes are being identified.

The signed variant of Proposition 5.2 on the same rectangle is

    F_ε(s) = ζ(25s)(1+ε N^(9−16s)) + O(N^(−5/2)),    ε=±1.

To obtain this from the source proof: unchanged absolute errors cover the opposite sign, including the estimates for products of planted primes, and the surviving terms below Y are a(k^25)=1 and a(pk^25)=ε for p in P (see the source's cutoff argument). The linear prime contribution therefore changes sign and the truncated Mellin error does not. The model zeros for ε=−1 are at height 2πj/(16 log N); for ε=+1 they are at (2j+1)π/(16 log N), all at real part 9/16. The source's Rouché proof applies on disks of the same radius 1/(16 log N) around either family whenever the disks lie in the rectangle. On a disk centered at a model zero for one sign, the model for the opposite sign is nonzero with positive uniform lower bound, since after rescaling it has the factor 1+exp(−w) for |w|≤1, and |exp(−w)−1|≤e−1<2. Thus the actual disks distinguish the two functions, not just the formal model centers.
     
**Square observation.** Despite that difference, a_+(n)=a_−(n) at every square n≤N^50. In particular any cumulative or weighted function of just those square coefficients is identical. An unmarked prime p≤Y has the same local factor in both functions; any repaired prime p>Y would have to appear at least squared and so cannot contribute. At a planted prime, an exponent on a square n≤N^50 is even and at most 2: p^4>N^64. The two local (p^2) values are both one. Multiplicativity finishes the proof. Replacing 2 by any fixed even power preserves the same conclusion through the square cutoff; a stronger power-specific cutoff is min(Y^m,p_min^κ) when m is even, κ=m ceil(24/m), and p_min is the smallest selected prime. Equality holds strictly below that minimum. No bound on actual disagreement at repair primes is claimed.

## Literal visibility of the sign and its two divisor readouts

The degree-25 denominator is P_c(X)=1−cX+cX^24−X^25. At c=+1, 1/P_c=(1−X)^−1(1+X^24)^−1. At c=−1 it is (1+X)^−1(1−X^24)^−1. Thus for even k, if q=floor(k/24),

    a_+(p^k)=[q even],        a_−(p^k)=q+1.

Every even exponent below 24 is blind; every even exponent at least 24 distinguishes the signs. The first affected power for the square register at a marked prime is p^24, of order N^384, not p². For general real c, the two observations a(p²)=c² and a(p^24)=c^24−c recover c by c=(a(p²))^12−a(p^24). The exponent 24 is sharp for such purely local even-power recovery whenever c≠0, since all preceding even coefficients depend only on c².

There are two distinct ways to take a divisor sum on a square. At the first marked square p²:

    sum_{d | p} a(d²) = 2        in both completions,
    sum_{d | p², d<p²} a(d) = 1+ε,
    sum_{d | p²} a(d) = 2+ε.

Thus a square-only aliquot-style report is identical, while the proper-divisor report with a named nonsquare divisor gives exactly 2 versus 0 at scale just above N^32, far earlier than the local even-power sign threshold. More generally the marked sign c is read from 1+c at prime squares; subtracting 1 identifies it. This distinction is not a claim that the ordinary aliquot sum s(p²)=1+p knows anything about zeros: the arithmetic coefficients are essential. The [archived prime-square aliquot gates](https://github.com/eliottcassidy2000/math/commit/6bf443ebb958a0db49eb725e492b80f704133704) are the unweighted comparison.

## Equation-number roles and independent echoes

The [source equation ledger](https://github.com/eliottcassidy2000/numerology/blob/91863f4c6b2d4de3dc0b56a289b607550bc35b1e/henriksson-2612-03876-equation-ledger.md) lists the main displayed proof constants. Here are additional exact roles for the signed observation. The 9 and 16 are packet count and address exponents; their ratio locates the local zero line. The fact that 9+16=25 is not used in the blindness proof. Here 25 is the repair address exponent as well as the Euler degree, 50=2·25 is the resulting square radius of the unobserved repair, 32=2·16 is where the proper-divisor sign becomes readable, and 384=24·16 is the first even-power detection scale on the marked factor. The separate 11 in the source’s spherical density is (25−3)/2, not the odd-prime residue clock. In the prime-square \`{2,3,11}\` register, the three ordinary divisor factors are 7,13,133; [the archived 11-adic odd-square lane](https://github.com/eliottcassidy2000/abstract-structures/commit/b3e0c088ec2098c499533365ab6a2600fb30bc3c) concerns the valuations of **actual** aliquot sums, not the weighted signs here.

Another distinction not in the single negative-factor comparison: P_+=(1−X)Φ_16(X)Φ_48(X) has distinct cyclotomic orders 1,16,48, with ordinary proper-divisor sums 0,15,76. P_- adds an extra order-2 factor to the divisor orders of 24. Changing a return sign changes which orders appear; the abstract tournament that forgets all magnitudes need not retain that fact. See [Weil's marked root tournament](https://github.com/eliottcassidy2000/math/blob/36d835ab721c0802e314af9d29984aea302ec0e8/research/weil-henriksson-selberg-root-tournament-and-aliquot-marks.md) for a separate exact local failure of the unweighted orientation.

The random archive ideas that informed the comparison were the [contact-word coefficient test](https://github.com/eliottcassidy2000/math/commit/f463187b729b8bd6b698501bfcd74660868b4ec7) (separate the first changed coefficient from a shared prefix), [Syracuse Jordan register](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a) (a scalar spectrum differs from a delayed read), and [Fibonacci/Vitali ergodic session](https://github.com/eliottcassidy2000/math/commit/6de2886923304c550f9da612ae34d883b1d1b5aa) (addresses and global oscillations are not one statistic). The unrelated integer 384 is a [Virasoro singular-support audit minor](https://github.com/eliottcassidy2000/math/blob/777a38d857c631087c6b58ee80ee9dd69f550696/04-computation/experiments/s44c_audit_20261018/REPORT.md), not a common mathematical invariant.
     
## Exact replay of the local statement
     
```js
const assert = require("node:assert/strict");
function local(c,n) {
 const a=[1];for(let k=1;k<=n;k++)
   a[k]=c*a[k-1]-c*(a[k-24]??0)+(a[k-25]??0);
 return a;
}
const P=local(1,192), M=local(-1,192);
for(let k=0;k<=192;k+=2){
 assert.equal(P[k], Number(Math.floor(k/24)%2===0));
 assert.equal(M[k], 1+Math.floor(k/24));
 assert.equal(P[k]===M[k], k<24);
}
assert.equal(P[0]+P[2],M[0]+M[2]);
assert.deepEqual([P[0]+P[1],M[0]+M[1]],[2,0]);
for(const t of [-1,-0.75,-0.25,0,0.25,0.75,1]){
 const a=local(t,24);
 assert.equal(a[2]**12-a[24],t);
}
console.log("Verified paired Euler coefficients and the square divisor comparison");
```
