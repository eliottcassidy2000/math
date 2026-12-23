# Cycle session 4/223 — 000160: exact first quadratic scalar-sampler threshold

Start 157; now 160; next 161. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000160-circuit-size-to-depth). Read README and mathematical portions of notation (nonzero-scalar interpolation), identity (packed subfield, per-superblock weighted degree and rescaled differences), formula (tensor extension and coefficient projection). We study interpolation subsets, not an improvement to the asymptotic circuit-depth claim or cryptographic procedure.

Let q=2^s, s≥3, M=q−1, k=floor(s/2), T=q/2−2^(s−1−k)−1. A scalar bank S⊂F_q^× is d-exact if ∑_(x∈S) P(x)=P(0) for **every** polynomial of degree ≤d. Equivalently |S| odd and its first d power sums vanish. The source uses the full bank. What happens when a few degrees are released?

**Theorem:** 
- For q/2−1≤d≤q−2, full F_q^× is the unique bank.
- For T≤d<q/2−1, all banks are full or the nonzero vectors in an F₂-linear hyperplane. Minimum q/2−1, and q−1 distinct minimum banks.
- At d=T−1, all banks are S={x≠0: Q_a(x)+Tr(bx)=0}, b∈F_q, where
  * if s=2k, Q_a(x)=Tr_(F_(2^k)/F₂)(a x^(1+2^k)), a∈F_(2^k);
  * if s=2k+1, Q_a(x)=Tr_(F_q/F₂)(a x^(1+2^k)), a∈F_q.
  Minimum size is exactly T=d+1, with (2^k−1)(q−2^k)/2 minimum banks in the even case and (q−1)(q/4−2^(k−1)) in the odd case. These are complete classifications, not asymptotic bounds.

Proof: express the indicator of S uniquely on F_q^× as ∑_(e=0)^(M−1) c_e x^e. The power sum at j is c_(−j mod M) since all nonconstant multiplicative characters sum to zero in the field. Boolean values require c_(2e mod M)=c_e²; c_0=1. Hence the nonzero coefficients can occur exactly in the negations of binary rotation orbits whose minimum positive representative exceeds d. Multiplication by 2 rotates s-bit strings; negation complements them. For d≥q/2−1 every nonconstant orbit contains a forbidden exponent (leading zero). For d≥T, the only surviving positive orbits consist of strings with precisely one zero, since among strings with at least two zeros, the maximum of their smallest cyclic rotations is T: place two zeros with maximal smaller circular gap k, then choose rotation starting with the zero whose next zero is nearest. With more zeros, either a strictly smaller gap occurs, or more lower bits vanish at the same gap, giving strict inequality. At d=T−1, precisely the maximally separated two-zero orbit joins, and its negative is the orbit of exponent 1+2^k. Its length is k for even s or s for odd s. Boolean coefficient constraints on these two orbits give exactly the displayed linear-plus-quadratic traces.

For even s and nonzero a, the polar form of Q_a is nondegenerate: B(x,y)=Tr_(F_q/F₂)(a x^(2^k)y), so each nonzero x gives a nonzero trace functional. (Here a∈F_(2^k); use the relative trace to collapse the pair of norm cross terms.) For odd s and nonzero a, radical equation is a^(2^k)x^(2^(2k))+a x=0; because gcd(2k,s)=1, there is exactly one nonzero root and the radical has dimension 1. Thus the Walsh sums as b varies are ±2^k in even s and 0,±2^(k+1) in odd s. Half of the odd-case linear functionals give nonzero sums, determined by their value on the radical. The total signed sum over b is q by character orthogonality. Therefore in even s exactly (q−2^k)/2 choices of b yield the negative extreme, and in odd s exactly q/4−2^(k−1) do. Resulting zero sets excluding the origin have minimum T. Sharpness also follows from polynomial ∏_(x∈S)(Z−x): if |S|≤d its samples are zero but the constant term is nonzero.

At s=6 the first quadratic bank has **27** elements (degree 26), exactly 196 possible minimum banks, and the other size classes 31,35,63 have counts 63,252,1. At s=7 the threshold is **55**, with 3556 minimum banks. These numbers come from quadratic Gauss sums, not a proof-related identity with Collatz 27 or Fibonacci 55.

Checks: exhaustive binary-orbit test s=3..18; generated all trace banks for s=3..8 and independently checked their entire required power-sum range for s=3..6 (25,472 moment checks).
```json
[
 {
  "s": 3,
  "T": 1,
  "n": 64,
  "hist": {
   "1": 7,
   "3": 35,
   "5": 21,
   "7": 1
  },
  "checks": 64
 },
 {
  "s": 4,
  "T": 5,
  "n": 64,
  "hist": {
   "5": 18,
   "7": 15,
   "9": 30,
   "15": 1
  },
  "checks": 320
 },
 {
  "s": 5,
  "T": 11,
  "n": 1024,
  "hist": {
   "11": 186,
   "15": 527,
   "19": 310,
   "31": 1
  },
  "checks": 11264
 },
 {
  "s": 6,
  "T": 27,
  "n": 512,
  "hist": {
   "27": 196,
   "31": 63,
   "35": 252,
   "63": 1
  },
  "checks": 13824
 },
 {
  "s": 7,
  "T": 55,
  "n": 16384,
  "hist": {
   "55": 3556,
   "63": 8255,
   "71": 4572,
   "127": 1
  },
  "checks": 0
 },
 {
  "s": 8,
  "T": 119,
  "n": 4096,
  "hist": {
   "119": 1800,
   "127": 255,
   "135": 2040,
   "255": 1
  },
  "checks": 0
 }
]
```

Archive links:
- [October cursor and CM trace carriers](https://github.com/eliottcassidy2000/math/commit/5ffa9ee1ecce8ecd6fd80d37c7ed408bddd77008): exact quadratic trace phase carried in a named frame. Here the frame is a finite field and the trace controls all scalar masks.
- [October Paley/Golay/Leech and fractional-period checks](https://github.com/eliottcassidy2000/math/commit/6cd97ef224390359bad84a7eed96f3c5288ea67b): code weights and period restrictions are separate; the exact new bank is a punctured trace-quadratic code slice, not the Golay code.
- [October cyclic-cut affine cover audit](https://github.com/eliottcassidy2000/math/commit/2489ccd2d9c0ea31028e92a455717bb2991e8790): exact proper-subset fiber bound under coordinate projection. Here cyclotomic rotations enforce whole coefficient orbits, and the first balanced two-zero orbit is the additional degree freedom.

Nemenyi's just-discussed parity quota/tent threshold prices positive curvature runs. Our degree threshold is instead a sharp discrete circular-gap optimization on the coefficient orbit, with the minimum mask certified by a zero-polynomial lower bound; both retain named positions rather than a marginal count alone. The quadratic masks do not give a new prime-gap constraint or a full circuit lower bound. In the source the interpolation degree is much smaller than q/2, so this classification doesn't establish a circuit-depth exponent improvement.