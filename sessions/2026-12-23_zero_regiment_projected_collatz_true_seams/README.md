# Zero-Regiment Calculus audit: a certified half-rail projection and exact residual carry

2026-12-23. Source: James Dean's [Zero-Regiment Calculus Collatz stack](https://github.com/jackyreaps/zero-regiment-calculus/tree/main/collatz), in particular [pure Nat interface](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/CollatzStatement.lean), [enforced descent definition](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentEnforced1D.lean), [projection bridge](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentZRSpaceBridge.lean), and [combined closure theorem](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentCombined.lean). Read the actual source signatures; did not independently rerun Lean CI.

The unconditional result is for a **modified** map with strict downward steps. On the ascending n=3 mod4 rail the modified map substitutes (n-1)/2 for the true accelerated step (3n+1)/2. The pure Nat interface explicitly retains h_odd_descent; the other combined closure retains hDrift and hCap. The universal hCap premise 2*3^k<=2^k*x0 for all k beyond width cannot hold for any fixed positive x0, since (3/2)^k grows. At x0=9,k=4 it already fails (162>144). Thus no proof of standard Collatz follows from sorry-free projected descent alone. The useful repair target is an actual common orbit meeting between each projected successor and the original root, not another proof that the projected map decreases.

## 1. Exact two-ended signed projection seam

Let s in {+1,-1}, S_s(n)=oddpart(3n+s) for positive odd n, where oddpart strips every factor of 2. Define the ascending shortcut T_s(n)=(3n+s)/2. On the ascending rail n+s divisible by 4 one has the exact affine identity T_s(n)+s=3(n+s)/2. Write
    n=2^(m+1) q-s, q odd positive, m>=1,
    p=(n-s)/2=2^m q-s, a=3^m q.
For s=+1, p is exactly the source's projected successor. For s=-1, p is its reflected counterpart. Both are smaller than n (n>1). The root takes exactly m ascending odd steps; its projected root takes m-1. The next accelerated S_s step cools both, giving
    z=S_s^m(p)=oddpart(a-s),
    u=S_s^(m+1)(n)=oddpart(3a-s).
These formulas follow by repeated affine ascent and factoring 3(2a-s)+s=2(3a-s). Let v=v2(a-s), w=v2(3a-s). Since a is odd, exactly one of v,w equals 1 and the other is at least 2.

**Good seam v=1.** Then z=(a-s)/2, and
    u = oddpart(3a-s)=oddpart(2(3z+s))=S_s(z).
Therefore
    S_s^(m+1)(n)=S_s^(m+1)(p).
The modified edge is certified by an actual shared future on exactly half the q classes for every fixed m (a-s=2 mod4). For s=+1, this proves that a vertex-minimal standard Collatz counterexample cannot lie in that half of the ascending rail: p<n and would terminate by minimality. This is a genuine transfer to the true map, not an assertion that the projected edge is a single true step.

**Bad seam v>=2.** Then w=1, so the exact first-cooled separation is
    u=3*2^(v-1)*z+s.
It retains a named shifted dyadic reserve v-1. While the current exponent e>=3 in an integer y=3^r*2^e*z+s, the next true Syracuse step has valuation exactly two and sends it to 3^(r+1)*2^(e-2)*z+s. Thus for 0<=j<=floor((v-2)/2),
    S_s^j(u)=1_s+3^(j+1)*2^(v-1-2j)*z, 1_s=s.
At exponent 2 the next step instead has valuation at least three; exponent 1 returns to an ascending rail. This is a literal finite carry register, not a global convergence argument.

The signed test is crucial: for s=-1, n=5 has p=3, m=1,q=1,a=3,v=2,z=1,u=5, and the true S_- has the 5<->7 cycle. A projected descent map agreeing on its contractive branch still collapses both, but the bad seam never bridges 5 to 3's actual terminal orbit. Thus the bare formal pattern of projected strict descent cannot prove convergence of either signed dynamical system. The missing plus-side seam needs actual arithmetic.

## 2. Extra true descent from the bad reserve on the plus rail

For s=+1, the bad seam u=(3^(m+1)q-1)/2. If v>=2j+1 for j>=1, the first j-1 quarterings are exact and the j-th is at least a quartering (possibly stronger at exponent two). Hence
    S_+^j(u)-1 <= (3/4)^j (u-1).
It is enough for descent below n that
    J(m,j) q > K(j),
    J(m,j)=2^(m+2+2j)-3^(m+1+j),
    K(j)=2^(2j+2)-3^(j+1).
This is exact integer rearrangement of the displayed real bound. For the high-reserve class v>=2j+1, q is the unique residue q0=(3^m)^(-1) mod 2^(2j+1), with 1<=q0<2^(2j+1); testing J>0 and J*q0>K certifies every lift of that class. For every m a finite j with J*q0>K exists because 4/3 grows exponentially. No uniform bound on v for arbitrary odd q follows.

Examples: m=1 use j=1,V=3,q0=3; m=2 use j=2,V=5,q0=25; m=3 use j=4,V=9,q0=19; m=4 use j=5,V=11,q0=177. In each case the entire high-reserve class descends truthfully, not just in the projected kernel.

For orientation: among the odd starts, half are immediately contractive; a further quarter have the good seam; a third of the remaining quarter have q=0 mod3, hence n=2 mod3 and a smaller odd preimage (2n-1)/3. The latter also excludes them from the possible minimal-counterexample pool. By CRT the m=1,V=3 and m=2,V=5 high-reserve classes with q not divisible by3 have odd-start densities 1/24 and 1/192 respectively. Thus at most 23/192 of odd starts (23/384 of all positive integers) remain not discharged by these particular induction gates. This is only a density of local gate profiles, NOT a proof that those uncovered starts diverge or that all other starts terminate unconditionally. Higher m high-reserve classes and other prior certificates can further reduce it.

Finite verification: 6,144 plus-rail (m,q) cases, m=1..24 and odd q<=511, gave exactly 3,072 good and 3,072 bad seams; all closed-form trajectories matched actual S. 82 high-reserve cases in that bank descended with the bound. Independently checked eight CRT lifts per m (192 high-reserve examples, with large parameters) and every one descended. The theorem is analytic for arbitrary m,q; the checks are controls.

## 3. Transfer dictionary and next target

- [Collatz affine endpoint-content laws](https://github.com/eliottcassidy2000/math/commit/77aed30fb60819b4adf7a1e2b8207d2ab4d8e189): compare named endpoints after removing the same outgoing residue, not merely which modulus pages touch.
- [Composable descent packets and first-crossing bias](https://github.com/eliottcassidy2000/math/commit/b5856050379c343303db3e4bea32074ac1c44af8): the certified common-future seam is a legitimate induction handoff, whereas the bad carry reserve is a separate packet still to close.
- [March Collatz curvature reset](https://github.com/eliottcassidy2000/math/commit/78c6574c3ebef14b66fc7a925d1a17be9b1e1db9): the affine n+s clock plus exact dyadic reserve gives a concrete realization of the alternating multiplication/division geometry, rather than calling a noninjective scalar projection a proof.
- For Gilbreath, the analogous requirement is to recover the actual folded boundary from a coarse colored difference register: matching parity or an unmarked rectangle is not equivalent to a true first-hit certificate. For arithmetic tensor/local-global gluing and tournament tiling compression, retaining the named carry and the common actual endpoint is the missing transport obligation. These are explicit methodological analogies only.

The exact remaining Collatz question is how to certify all positive bad-seam low-reserve classes by an actual smaller join/first descent, particularly when the reserve resets at exponent one. The source's Lean-verified odd-descent premise remains open; the new result closes an explicit subfamily.
