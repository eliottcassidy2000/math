# Only logarithmically many endpoints survive a Rule 90 record test

**PROVED using the linked timing bounds.** Fix \(C>0\) and
\(\alpha=21/40\). For the actual prime half-gaps, run the tests below
through endpoint \(X\). The number of surviving endpoints, taking the
union over **all** permitted entrance depths, is at most
\[
                            \log_2 X + O_C(1).
\]
In particular every sufficiently late \([X,(2-\epsilon)X]\), for
fixed \(0<\epsilon<1\), has at most one. For a suitable fixed \(C\)
every sufficiently late first failure of type \(6\to4\to3\to2\)
would survive. We do **not** prove there is no survivor. No effective
threshold for the asymptotic count is claimed.

The tests do not check that the earlier integer wall is binary. A
survivor would entail some nonbinary value as explained in the
[earlier relaxation](gilbreath-orientation-switch.md). Multiple
survivors on the same integer word are possible. The new ingredient
relative to that relaxation is a test on the parity word alone
once \(a,u\) have been chosen.

## Three tests, plus one on bits

Use odd primes \(q_0=3,q_1=5,\ldots\), half-gaps
\(g_i=(q_{i+1}-q_i)/2\), and \(D\) for adjacent absolute difference.
Take \(w_t=(D^t g)_0\bmod2\), computed by Rule 90 in sheared
coordinates. Test \(N\ge3\) as follows.

1. Require \(w_N=0\). Let \(s\) be the last earlier 1 in \(w\).
   Put \(a=N-s\).
2. The first multiple of 3 in row \(s\) must be at site \(a\).
3. For some \(2\le u\le\min(s,C N^\alpha(\log N)^{\alpha-1})\),
   require every entry of row \(u\) supported in gaps \([a,N]\)
   to be divisible by 3.
4. For that \(u\), the bit word \(w_u,\ldots,w_{N-1}\) must contain
   **no \(a\) consecutive zeros**. Thus the run ending at \(N\)
   makes a new record since \(u\).

Test 3 here is **weaker** than imposing the
[orientation decoder](gilbreath-six-collatz.md) on row \(u-1\).
That decoder requires the whole preceding row on these gaps to be
1 modulo 3. Its differences give test 3. For the direct branch, tests
1 and 2 follow from the last earlier wall 1, and the
[three-decrease timing theorem](gilbreath-three-decreases.md) gives
the depth cutoff. We retain test 2 because it fixes a unique endpoint
for a given last odd time.

## Why the record is necessary

Let \(x_h=(D^h g)_{a-1}\), \(y_h=(D^h g)_a\) for \(u\le h\le s\).
Tests 2 and 3 imply \(3\nmid x_s\) and \(3\mid y_h\) throughout.
Since \(x_{h+1}=|x_h-y_h|\), divisibility of \(x_h\) by 3
is unchanged at every step up to \(s\). Thus \(x_h\ne0\)
throughout. This is the same boundary column as in the
[integer neighbor bound](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-TWIN-PATH.md#why-earlier-safety-breaks-the-displayed-return).

If \(a\) zero bits start at \(h\) and end before \(N\), then \(h\le s\).
At a first failure all these earlier wall integers must be zero.
Two consecutive zero integers in a column force their common
right neighbor in the earlier row to be zero. Iterating across the
triangle gives \(x_h=0\), impossible when \(h\ge u\).
This is where the distinction between zero parity and zero height
matters. We infer the necessity of test 4 for a first failure. In the
counting proof we use only the bit test itself.

## Spacing without knowing the entrance

Take two survivors \(N<M\) with data \((s,a,u)\), \((t,b,v)\);
choose any witnessing depths. Then \(t>N\), since otherwise the last
odd time and hence the first multiple in test 2 would coincide.
Set \(d=\max(u,v)\) and assume \(d\le s\).

If the gap intervals \([a,N]\), \([b,M]\) overlap in at least \(d\)
gaps, every window of \(d+1\) gaps in their union lies in one of
them. Each such apex is zero modulo 3, by test 3 propagated to
the **common** depth \(d\).

The union now forces \(a=b\). Indeed if \(a<b\)
then \(D^t g_{b-1}\) has all its supporting gaps \([b-1,M-1]\)
inside that union, contrary to test 2 at \(M\). If \(b<a\) use
\(D^s g_{a-1}\) instead. But equality is impossible too. The first
survivor supplies \(a\) consecutive zero bits \(w_{s+1},\ldots,w_N\).
They lie in \(w_v,\ldots,w_{M-1}\) and contradict test 4 at \(M\).
Hence the overlap has fewer than \(d\) gaps, giving
\[
                b\ge N+2-d,\qquad M\ge 2N+3-d.                  \tag{1}
\]
This step permits differing depths. It does not need their uniqueness.
It works equally with any **common** fixed modulus \(m\ge2\) replacing
3 in tests 2 and 3.

For primes, \(s\gg_\delta N^{1-\delta}\) for every fixed
\(\delta>0\), by [Rule 90 inversion and prime mismatch](gilbreath-orientation-switch.md#the-test).
Thus for \(M\le 2N\) we have \(d\le s\) eventually, and for all
successive large survivors
\[
                M\ge 2N-O_C(N^\alpha(\log N)^{\alpha-1}).
\]
They grow at least geometrically with ratio \(3/2\) eventually.
The losses in \(\log_2 M-\log_2 N\ge1-O_C(N^{\alpha-1})\)
therefore sum to a finite amount. Telescoping proves the count.
This last step works with any fixed power cutoff less than one.

## A single shallower row suffices, with a different screening rule

**PROVED.** Here is a version that avoids computing row \(s\) even
at a single site. Fix a nondecreasing integer schedule \(R(N)\)
eventually above the permitted entrance cutoff and \(O(N^\alpha)\),
for instance its ceiling rounded up to the next power of two.
After test 1 require \(R=R(N)\le s\), and use just these data.

* Among \(0\le j\le N-R\), the **last** nonmultiple of 3 in
  \(D^R g\) must be at \(a-1\). A missing last nonmultiple rejects.
* The parity word \(w_R,\ldots,w_{N-1}\) must contain no run of
  \(a\) zeros.
* For each fixed last odd time \(s\), retain only the **first**
  endpoint passing the preceding checks.

Any late first failure of the stated type passes the first two checks
by propagation of the strip and the nonzero boundary up to \(R\),
and by the record test. If some earlier endpoint \(N'<N\) passed
at the same \(s\), its zero strip at \(R(N')\) would force
\(D^s g_{N'-s}\) divisible by 3. But the first failure requires this
entry to be 1. Thus retaining the first hit is safe. Each raw hit
uses only one depth in addition to the parity word. In a band with
constant \(R\) all hits use the same depth.

The spacing proof still works. Now \(t>N\) follows by first-hit
selection. At any common depth \(d\) between \(\max(R(N),R(M))\)
and \(s\), the last nonmultiple up to \(N-d\) is still \(a-1\).
Indeed a suffix of multiples stays a suffix of multiples when shortened,
and its adjacent nonmultiple persists by a single fold. Likewise
the second marker is \(b-1\). If \(b<a\), the first marker would
lie inside the second suffix. If \(a<b\le N+1-d\), the second marker
would lie inside the first suffix. Equality is ruled out by the record
test as before. This gives (1) with \(d=\max(R(N),R(M))\) and the
same \(\log_2 X+O(1)\) count. This formulation does not require a
separate reconstruction for each \(u\). A nonzero marker is still
an integer observation, which parity alone cannot supply.

## Reproduction

Run the [integer checker](../04-computation/experiments/gilbreath_eight_orientation_clock.py)
with and without Python optimization. It checks the weaker common-row
test and separately the more restrictive orientation decoder, with all
depths \(2\le u\le s\) and no analytic cutoff.

    python3 04-computation/experiments/gilbreath_eight_orientation_clock.py
    python3 -O 04-computation/experiments/gilbreath_eight_orientation_clock.py

**FINITE-EXACT.** Among the \(4^9\) words with initial 1 and nine
further gaps from \(\{1,2,5,6\}\), tests 1–4 retain 101,851 endpoints
counted across words. Of 12,709 same-word survivor pairs, 162 meet
\(d\le s\) using the least witnessing depths. For example
\(1,1,1,6,2,6,5,6,5,1\) survives at 5 and 9, attaining (1)
with \(d=s=4\). Requiring the orientation strip as well gives
66,523 endpoints and 3,853 pairs. The single-row version with
\(R=2\) below 7 and \(R=3\) thereafter retains 45,450 endpoints
and 353 pairs, 26 satisfying the spacing premise. It preserves all
15,393 tested incidences with binary earlier wall and
\(2\le u\le R\le s\) passing tests 1–3. These are integer controls,
not counterexamples on primes.
