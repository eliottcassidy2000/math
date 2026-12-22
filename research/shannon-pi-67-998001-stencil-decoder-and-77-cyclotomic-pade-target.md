# A 998001 digit-window decoder and a composite cyclotomic Padé target for pi

The question is whether infinitely many decimal digits of pi lie outside {6,7}. This remains open. The two Barez preprints linked in the seminar, [Mahler's classification in the algebraic closure of the field of E-values](https://hexagonmath.org/2612.05855v1) and [The digits of e and finite automata](https://hexagonmath.org/pdf/2612.05926v1), are proposed results, not independently established here. The first uses a fixed differential-module slope to construct simultaneous Padé approximants and integral exterior products intersecting polynomial-multiple spaces; the second uses repeated digit blocks, an exponential-scaling real box lemma and a separated-height product estimate. Neither result asserts membership of pi in the requisite E-value field, nor a digit exclusion for high-complexity binary strings. For example [Kristensen's missing-digit approximation theorem](https://doi.org/10.1017/S001309150500057X) permits S-type numbers on this Cantor set; even optimal generic polynomial approximation and every binary word are compatible with the restricted alphabet, as Riemann and others have noted.

Here are two exact additional arithmetic mechanisms, neither of which assumes randomness.

## 1. The 998001 triangular window gives a marked three-digit decoder

Suppose a real x has all digits 6 or 7 after position s, and define b_i=d_i(x)-6 in {0,1} for i>s. Then
    10^s x = integer + 2/3 + sum_{i>=1} b_(s+i) 10^-i.
If a positive integer multiplier M has decimal digits a_j with sum at most 9 (least significant digit indexed by j=0), multiplication of the binary part is carry-free. If 3 divides M then its constant-tail baseline 2M/3 is integral. Hence at every sufficiently late position i the digit of Mx is exactly sum_j a_j b_(i+j).

Choose M=12321=111^2=998001/81 and M'=63. Their decimal digit sums are both 9 and both baselines are integral. The two output tapes are
    c_i=b_i+2b_(i+1)+3b_(i+2)+2b_(i+3)+b_(i+4),
    d_i=3b_i+6b_(i+1).
The first is a triangular Young convolution, and the second one decimal digit reads its pair of input bits uniquely from {0,3,6,9}.

**Exact six-bit census and minimal sidecar.** Over all 64 length-six input words, the consecutive c pair has 42 different reports: 26 singleton fibers, ten double, six triple. A single d read at either endpoint pair makes all 64 distinguishable. An interior pair read gives only 60 reports (four remaining double fibers) at each of the three possible interior positions. One-bit side information can never separate a triple-valued fiber. A single joint (c,d) report has 28 possible values. The endpoint pair is therefore a sharp named three-decimal-observer compiler for six binary coordinates, rather than a heuristic comparison of 64 states.

Proof of the left endpoint decoder: d_0 fixes b_0,b_1. Subtract them from c_0,c_1. The remainder of c_0 is 3b_2+2b_3+b_4; the only ambiguous triple has sum3, coming from (1,0,0) or (0,1,1). Their contributions to c_1 after subtracting b_1 are respectively 2+b_5 and 5+b_5, disjoint. Thus c_1 selects the triple and b_5. Reversal gives the other endpoint.

**All longer windows.** For an input word of length N>=9, two words have equal c tapes iff their difference is constant on each of the three residue classes modulo 3 and the three constants sum to zero. In particular only threefold ambiguity is possible and any single d digit erases it. Indeed let delta be the difference. Multiplication of (1+E+E^2)^2 delta=0 by (1-E)^2 yields (1-E^3)^2 delta=0, so delta is an integer arithmetic progression on each residue class. Its entries are in {-1,0,1}. Each residue has at least three entries, so nonzero slopes are +/-1 with initial value the negative slope. The original convolution and its consecutive differences require the three slopes to sum to zero (e.g. compare equations three positions apart, valid at N>=9). If any slope is nonzero, the slopes are a permutation of (-1,0,1). In the first convolution equation, with initial values A_r and slopes B_r, one has
    3(A_0+A_1+A_2)+2B_0+B_1=0.
But 2B_0+B_1 is then one of -2,-1,1,2, not divisible by3. This is impossible. All slopes vanish and the initial equation becomes the required zero sum. The converse follows since each residue class has stencil weight3. Reading adjacent pair d fixes two of the three constants, so fixes the third.

Write m_r for the number of positions of a given residue r among the N bits. If a residue class of one input is nonconstant, its additive difference must be zero; on constant classes the only choice is to permute the number of one-classes. Hence the precise histogram for N>=9 is:
    triple fibers = 2;
    double fibers = sum_r (2^m_r−2);
    singleton fibers = 2^N−2*double−3*triple;
    total reports = 2^N−sum_r 2^m_r+2.
The five-output boundary N=9 is sharp for this simple classification (N=8 has extra nonperiodic aliases).

**Exact test for pi, with the missing marked anchor.** The necessary local language is that the digit d_i of 63pi lies in {0,3,6,9}, dividing by3 gives bit pair (low bit, high bit), and the high bit must agree with the next pair's low bit. The resulting b sequence predicts every digit of 12321pi by the triangular stencil. Any incompatibility in arbitrarily late windows proves the desired exclusion. Conversely if the two infinite filtered tapes obey these rules after position s and the actual fractional part of 10^s pi is in [2/3,7/9], they reconstruct a binary y in [0,1/9] with
    63*(fractional_part(10^s pi)−y) in Z,
    12321*(fractional_part(10^s pi)−y) in Z.
Their gcd is 9, so the difference lies in (1/9)Z. The anchor interval leaves 2/3, except endpoint rational values excluded by the irrationality of pi. Thus the two tapes plus the anchor are an exact equivalent digit problem. It does not assert the required infinite incompatibilities.

Replay:
```js
for(let N=5;N<=16;N++){
 const M=new Map();
 for(let mask=0;mask<2**N;mask++){
  let b=Array.from({length:N},(_,i)=>mask>>i&1),c=[];
  for(let i=0;i+4<N;i++)c.push(b[i]+2*b[i+1]+3*b[i+2]+2*b[i+3]+b[i+4]);
  let key=c.join("");M.set(key,(M.get(key)??0)+1);
 }
 if(N===6&&M.size!==42)throw Error("42");
 if(N>=9){
  const s=[0,1,2].reduce((z,i)=>z+2**Math.floor((N+2-i)/3),0);
  if(M.size!==2**N-s+2)throw Error("periodic fibers");
  if([...M.values()].filter(v=>v===3).length!==2||
     [...M.values()].filter(v=>v===2).length!==s-6)throw Error("histogram");
 }
}
let sizes=[];
for(let j=0;j<5;j++){
 const M=new Set();
 for(let m=0;m<64;m++){
  let b=Array.from({length:6},(_,i)=>m>>i&1);
  let c0=b[0]+2*b[1]+3*b[2]+2*b[3]+b[4],c1=b[1]+2*b[2]+3*b[3]+2*b[4]+b[5];
  M.add([c0,c1,3*b[j]+6*b[j+1]].join());
 }
 sizes.push(M.size);
}
if(sizes.join()!=="64,60,60,60,64")throw Error("endpoint decoder");
```

## 2. A specifically composite 77-grid Padé target

Building on [Riemann's 7/11 subgroup packet geometry](https://app.slack.com/archives/C0CR5PHT4LR/p1797976356739839) and [Euclid's joint obstruction](https://github.com/eliottcassidy2000/math/commit/d54aabcc973f4b9dae97c1d94b4bf520cc1ba69b), one can dispense with primality of the rational denominator and explicitly prescribe a whole cyclotomic denominator family.

For z=10^k, the two geometric returns are R_7(z^11)=Phi_7(z)Phi_77(z) and R_11(z^7)=Phi_11(z)Phi_77(z). The gcd of Phi_7(z) and Phi_11(z) is 1: any common prime forces ord(z) to divide both 7 and 11 unless z=1 mod that prime; in the latter case the prime must divide both 7 and11, impossible. Hence their exact gcd is Q_k=Phi_77(10^k), of degree 60 in 10^k.

Any rational with denominator dividing Q_k has shifts of period dividing 77k and simultaneous geometric sums zero modulo one on the 7-by-11 shifted grid. If the 77 fractional parts at shift exponents 0,k,...,76k lie in the expanded interval [2/3−eta,7/9+eta] with eta<1/33, the seven-packet sums must be integers equal to 5 and the eleven-packet sums integers equal to 8. The same grid would then have total both55 and56. Thus for any rational p/Q_k one of these shifted phases lies outside the enlarged interval.

If pi really has {6,7} after position s, then every such rational approximation obeys
    |pi-p/Q_k| >= (1/33)10^(-(s+76k)).
Indeed closeness strictly below that threshold keeps every corresponding phase of 10^s p/Q_k within eta<1/33 of the true phase, with no wrap since the interval is far from 0 and1. But Q_k asymptotic to10^(60k), so any infinite family of pi approximations |pi-p/Q_k|=O(Q_k^(-2)) would contradict this, even when Q_k is highly composite. The remaining target is actual pi-specific Padé or continued-fraction approximants on this explicitly prescribed family; no such result is proved.

## Historical dictionary

- [998001 complement lift and binomial decimal squares](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1): the square stamp becomes a triangular convolution before carrying.
- [Guarded Ferrers carry collision](https://github.com/eliottcassidy2000/math/commit/0fb2bd2f6e9cb448ac26cbb75e16c4df2fbc481f): a missing overlap mark is precisely what the endpoint sidecar restores.
- [998001 and the antipodal 64-tiling cube](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0): the new six-bit observation really has 64 input states, 42 paired reports, and a lossless one-digit sidecar. The number 42 is a census, not an assertion of equivalence with an earlier aliquot result.
- [Euler's marked lag-gap observer](https://github.com/eliottcassidy2000/math/commit/b6cfa75a789ef9bd8fcff650f6b5d46451d3f0f7) and the proposed digit-repetition preprint distinguish an explicit block observer from the analytic estimate that must eventually defeat it.

Neither result proves infinitely many non-6/7 digits of pi. They replace arbitrary normality assertions with testable named arithmetic conditions, and the second specifies an infinite composite denominator family whose approximants would suffice.
