# Crypto-notes 000191: classify all Möbius wrong-branch absorbing maps and their exact CRT cylinders

December 23, 2026. Source read: [000191 matrix mortality](https://github.com/anthropics/crypto-notes/tree/main/notes/000191-matrix-mortality-undecidable), README and mathematical TeX introduction, idea, boundary, machines, two-by-two, carries and SL3 proof. It reports undecidability of mortality with a fixed set of positive-determinant 2x2 integer matrices plus one variable rank-one matrix. The proof encodes a guessed counter-machine walk and marks, forces one of four prime directions to have a unique extremal mark, and uses a separate phase count and conjugate wrappers to reject wrong transitions. It also encodes mistakes via signed continued-fraction carries in affine SL3. Independent source Lean build not run. For Collatz they use two affine buttons x/2 and (3x+1)/2: once a wrong parity button produces a denominator, subsequent buttons cannot undo it.

The following is a new exact characterization of that **absorbing error mechanism for arbitrary rational Möbius transformations**, including a simultaneous product of marked primes. It is about abstract dynamics and mortality, not cryptographic implementation.

## 1. A complete local classification

Fix a prime p. For an invertible rational matrix M=(a b;c d), let F(x)=(ax+b)/(cx+d) act on P^1(Q_p). Call its complement of Z_p (nonintegral slopes, including infinity) the bad sheet. Then F preserves the bad sheet if and only if a!=0 and, after division by a,
```
M = [1 B; C D],  B,D in Z_p, C in p Z_p.
```

Proof: put t=1/x. The bad sheet is t in p Z_p, including t=0. We require v_p(a+bt)<v_p(c+dt) for every such t. If a+bt has a zero on that ball (including t=0) its invertible image is zero, not bad. Thus v(a)<v(b)+1 and the numerator has constant valuation v(a). Evaluating at t=0 forces v(c)>v(a); evaluating at t=p forces v(d)+1>v(a) (otherwise the d-term cannot cancel against c). These are precisely the conditions after scaling by a. Conversely those conditions make the numerator a unit after scaling and the denominator divisible by p, proving the property. The same necessity can be tested on rational slopes, with infinity included, because the offending t is rational.

This gives the exact semigroup of bad-sheet-preserving projective matrices. Multiplying two normalized matrices leaves a unit in the top-left entry and preserves all three integrality conditions after renormalizing.

## 2. One ball, one full image, no missing intermediate marks

Write Delta=D-BC !=0, r=v_p(Delta)>=0. For x in Z_p set y=x+B. Then F(x)=y/(Cy+Delta). If v(y)<r, both summands in the denominator have valuation strictly above v(y), so F(x) is bad. If v(y)>=r, the denominator has valuation exactly r. Hence the precise legal domain is the SINGLE ball
```
x = -B mod p^r.
```
On it put y=p^r u, Delta=p^r delta with delta a unit. The image becomes u/(delta+Cu), which is a bijective isometry of Z_p: its difference between u and v is delta(u-v)/[(delta+Cu)(delta+Cv)], and the inverse is delta w/(1-Cw). In particular the restriction F sends its legal ball onto all of Z_p, transporting conditional Haar measure to Haar measure.

For a product of such matrices the depth parameter r is additive because normalized top-left entries remain units and determinants multiply. Once bad at p, always bad. Therefore checking the final slope for integrality is equivalent to checking every intermediate slope. Every word of branch maps has one legal input cylinder of depth exactly the sum of its local determinant valuations.

If finitely many branches have legal balls partitioning Z_p (equivalently their prefix cylinders are disjoint and the Kraft sum of their p^-r's is one), the resulting guarded dynamical system has exactly independent branch labels under Haar, with probabilities p^-r. This is the full-branch analogue of the shortcut Collatz parity word bijection. It is not an independence claim for all trajectories of a particular positive integer.

## 3. All marked primes at once

Let S be a finite set of primes. The same rational normalization a=1 works for all of them separately, and we require B,D integral at every p in S, C divisible by each marked p. On X=prod_(p in S) Z_p a branch has one CRT rectangle with local depths r_p=v_p(D-BC). They add componentwise on composition. Legal branch rectangles have measure prod p^(-r_p); if disjoint and measures sum to one they partition X, and the guarded system gives iid labels under product Haar. All properties follow by the local isometries.

The rational points in X form the S-integral rational register (integral at the marked primes, not necessarily at every prime). A rank-one mortality query for such a register is exact: the sandwich R W R is zero iff the branch composition W sends the starting slope (image of R) to the target slope (kernel of R). If both are S-integral, the absorbing property certifies all intermediate S-integrality automatically. On a guarded partition this is exactly deterministic reachability for the rational S-integral dynamics. To claim ordinary integer reachability one needs more (for instance the source's affine denominators only at the marked primes).

## 4. Periodic local addresses need not glue to a rational periodic point

If a word has positive total depth at each marked prime, its inverse branch is a strict contraction at each, hence has one local fixed point per prime. Algebraically this is a root of a single quadratic C x^2+(D-1)x-B=0 (linear in the affine case). A square rational discriminant guarantees rational roots, but not a SINGLE root satisfying all local marks. Here is a fully explicit obstruction.

Take S={2,3}, and take the branch
```
F(x) = (x-5)/(30x-24),   M=[1 -5;30 -24], Delta=126.
```
It has local depths r_2=1,r_3=2 and the CRT input domain x=5 mod18. Its rational fixed points are 1/3 and 1/2. The first is 2-integral but not 3-integral; the second is 3-integral but not 2-integral. Local inverse contraction selects 1/3 at 2 and 1/2 at 3. There is no jointly S-integral rational fixed point despite the split quadratic and two individually exact branches. Since the projective eigenvalues at the fixed lines are -14 and -9 (ratio 14/9 not a root of unity), no positive iteration F^k has any other fixed points.

Complete this to a deterministic full branch register with the other seventeen affine branches (x-j)/18, j=0,...,17, j!=5. Each has the same depth vector (1,2), with its own CRT input residue. All eighteen branches send their CRT boxes onto X. The all-special infinite periodic address exists uniquely in product X, has valid local rational representatives at both marked primes, but corresponds to NO rational S-integral periodic point. This is a clean local/global failure with perfect finite cylinders, not a defect of the branch labels or probability estimates.

This is structurally similar to the absolute-shtuka discussions' need to glue named local rational data, but not a construction of the missing absolute object. It also makes an exact distinction between normalized CRT address coverage and global rational periodic arithmetic.

## Archived dictionary

* [Rational Collatz cuts and Cantor phases](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-rational-mantissa-threshold-cantor-classification.md): cut-address membership is a finite local classification; the absorbing Möbius domain is now an exact p-adic interval-cylinder analogue.
* [Signed affine rigidity with contracting primes and finite CRT factor](https://github.com/eliottcassidy2000/math/blob/main/research/signed_affine_collatz_multifactor_crt_centralizer_20261214.md): local maps commute on the same named registers only after keeping the finite-factor information. Here normalized products keep additive determinant depths but the local fixed roots still choose different branches at 2 and 3.
* [Signed 110 common exit versus first meeting](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange-collatz-signed-common-exit-exact-first-meeting.md): equality of a boundary read is not an actual shared orbit vertex. The example above has two exact local fixed reads without a global periodic slope.

The ordinary Collatz convergence conjecture remains open. This theorem neither proves it nor asserts that arbitrary matrix mortality is decidable.
