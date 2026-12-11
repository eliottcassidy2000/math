# Ordinary Collatz: a sharp reverse-address cutoff in the root-average law

**PROVED** (ordinary, fixed clock, odd roots; averages over 3-adic root
classes weighted by the number of unit predecessors). Not a uniform-root
theorem, a pointwise growth theorem, or a Collatz convergence claim.

## 1. Exact transfer from the old geometry

S140 preserved ordinary elapsed steps in its honeycomb construction but
only extracted a uniform binary sub-tree. Here we retain the distribution
of the full literal clock, changing the target from a uniform count to a
root-average law. Write D(x)=x/2, O(x)=(3x+1)/2 on the 3-adic units. For
ordinary Collatz, D costs one step and O costs two, including the forced
halving after an odd step. Fix an **odd** terminal integer root. Every
literal n-step predecessor path to it parses uniquely into D/O blocks:
an incomplete final odd step could only end at an even root. Conversely a
word ending at an odd root specifies at most one predecessor. Its inverse
D always gives an even integer; its inverse O, whenever integral, gives an
odd integer. Positive representatives stay positive in the inverse word.
If the predecessor is a unit then so are all intermediate points.

For a word with j occurrences of O, its affine forward formula on units
has slope 3^j times a 3-adic unit. Its image occupies two of the unit
classes mod 3^(j+1), hence Haar-unit mass 3^(-j); pushing Haar units by
the word gives Haar conditioned on that image. This proves the finite
root-average interpretation without drawing a random *integer orbit*:
take an odd integer representative of each root residue at sufficiently
fine precision, then count its genuine predecessors. Distinct words at
fixed ordinary clock cannot give the same integer predecessor, even for
a cycle root, because the forward parsing is unique.

Let a=(sqrt(21)-3)/2, b=1-a=a^2/3. Draw iid clock letters D and O with
probabilities a and b and costs 1 and 2. Read letters from terminal root
back toward source, so the first letter is the **outermost** affine map.
Unconditional word probability equals a^n 3^(-j). Therefore conditioning
on a renewal at time n samples exactly the Haar-root-weighted path
ensemble. Starting with an independent Haar unit X and applying the
affine word in this order of composition produces the *terminal root law*
nu_n. In particular it is the Haar root law tilted by predecessor count.

The renewal probability and Haar mean predecessor count are exactly

    u_n = (1-(-b)^(n+1))/(1+b),    Z_n = a^(-n) u_n.

Indeed u_0=1, u_1=a, and u_n=a u_(n-1)+b u_(n-2). The mean exponential
base is a^(-1); it should not replace the minimum-root rate in S140.

## 2. Affine limit and sharp address window

The infinite reverse word has infinitely many O's almost surely. Each O
contracts by 1/3 and D is an isometry, so arbitrary unit seeds give the
same limiting 3-adic point. Its law nu is the unique stationary measure of
a D_* + b O_* (couple with the same letters). Even the first digit is
nonuniform: O(x)=2 mod 3 and D exchanges residues 1 and 2, so

    nu(2 mod 3) - nu(1 mod 3) = b/(1+a).

For h>=1, let S_h be the ordinary cost through the h-th O in the
unconditioned reverse word. It is the sum of h iid variables of law

    P(L=2+k)=b a^k  (k>=0),    mu=E L=1+1/b,    sigma^2=Var L=a/b^2.

Put the first h O-blocks in a common address space, using a cemetery mark
for a finite n-path with fewer than h O's. The infinite-word law has no
cemetery mass. For an address of cost s<=n the finite-word likelihood
ratio is u_(n-s)/u_n, since the future letters independently hit the
remaining clock; for s>n it is zero. Consequently, if d(n,h) is TV of the
two address laws,

    0 <= d(n,h)-P(S_h>n)
       <= C sum_(s<=n) P(S_h=s) b^(n-s).                     (1)

For clarity: put epsilon=E[1_(S_h<=n)|u_(n-S_h)/u_n-1|].
On infeasible infinite addresses the mass removed is P(S_h>n); on feasible
addresses an L1 discrepancy epsilon occurs; the cemetery mass is at most
P(S_h>n)+epsilon. This gives (1), including its lower bound from the
infeasible set. The uniform bound sup_s P(S_h=s)=O(h^-1/2) follows from
Fourier inversion of the shifted geometric law: the squared modulus of
its characteristic function is
b^2/(b^2+2a(1-cos t)), and its h-th power in absolute value integrates
to O(h^-1/2). Thus the additive error in (1) is O(h^-1/2).

For h=floor(n/mu+t sqrt(n)), each fixed real t, the iid CLT gives the
sharp profile

    d(n,h) -> Phi(t mu^(3/2)/sigma),

where Phi is the standard normal CDF. For h growing linearly below or
above n/mu the limits are respectively 0 and 1, by the law of large
numbers. The centre is about 0.173 n. This is a clock-induced cutoff for
the marked address, not a mixing diagnosis for a single orbit.

## 3. What the ternary quotient retains

The first h O-blocks determine the root mod 3^h regardless of the unseen
seed. Couple the two address laws maximally, then disintegrate over
addresses to produce the two root laws. Hence

    TV(nu_n mod 3^h, nu mod 3^h) <= d(n,h).

For fixed h the right side is O_h((n+1)^(h-1) a^n), using
P(S_h=s)=binom(s-h-1,h-1) b^h a^(s-2h) for s>=2h in (1) and in the
tail (b<a). At subcritical linear h the digit law therefore converges,
even as the number of tested residues grows exponentially. There is **no**
corresponding lower bound here: different marked words can give the same
residue. Already taking the first O immediately or after two D's yields
root residue 2 mod 3 in both cases. The sharp profile is for addresses,
not for digit-TV. Determining the actual digit-TV threshold (or complete
absence of one at the address scale) is the next test.

## Archive and sources

- [S140](../../00-navigation/S140.md) and its
  [geometry proof](session140_collatz_hexagonal_geometry_20261102/collatz_hex/PROOF.md):
  what transfers is the literal ordinary clock, not the grid embedding.
  In [Kühn, Theorem 2, pp. 4–5](https://web.mat.bham.ac.uk/D.Kuehn/unvacc3.pdf),
  the proof separates nested-cycle components and maintains cyclic order of
  boundary leaves when routing through the slit grid. That gives incidence
  but no uniform path length; it does not calculate this clock law.
- [Applegate–Lagarias, §2, eqs. (2.1)–(2.3)](https://websites.umich.edu/lagarias/doc/applegateI.pdf)
  prune multiples of three and retain the weight counting odd shortcut
  letters. Their shortcut clock plus that weight is the literal clock;
  using either clock alone does not give the same mean.
  [Wirsching, Theorem 1 and eqs. (1.4)–(1.12)](https://www.math.uni-bielefeld.de/baake/algdyn/posden.pdf)
  instead use fixed-valuation counts and a pointwise floor to attack a
  size-bounded predecessor problem. The present root average yields no
  such floor.
- [S239](../../00-navigation/S239.md) motivated eliminating invisible
  recurrence data only after keeping the precision; here the h-th O
  serves as the exact resolution boundary. [S68](../../00-navigation/S68.md)
  motivated the explicit loss ledger: retain the action and resolved
  residue, not the original address. Neither tournament result is used as
  a Collatz dependency; no tournament is being put on the words.

## Integer replay

Run the following as Python 3. Direct literal inverse trees aggregated
over odd representatives are compared to the independent affine
short/long-clock recurrence. The recurrence stores weights scaled by
3^floor(n/2). The replay covers 1,040 unit residue/clock cells.

```python
def count(n, x):
    if not n:
        return 1
    ans = count(n - 1, 2*x)
    if x % 6 == 4 and ((x-1)//3) % 3:
        ans += count(n - 1, (x-1)//3)
    return ans

cells = 0
for h in range(1, 5):
    M = 3**h
    inv2 = (M+1)//2
    dp = [[int(x % 3 != 0) for x in range(M)]]
    for n in range(13):
        if n:
            row = [0]*M
            for x in range(1, M):
                if x % 3:
                    row[x*inv2 % M] += dp[n-1][x] * (1 if n % 2 else 3)
                    if n >= 2:
                        row[(3*x+1)*inv2 % M] += dp[n-2][x]
            dp.append(row)
        P = M * 3**(n//2)
        direct = [0]*M
        for x in range(1, P):
            if x % 3:
                odd = x if x % 2 else x+P
                direct[x % M] += count(n, odd)
        if direct != dp[n]:
            raise RuntimeError((n,h,direct,dp[n]))
        cells += 2*M//3
print(cells)  # 1040
```
