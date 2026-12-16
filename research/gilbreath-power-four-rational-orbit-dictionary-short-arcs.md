# The complete periodic phase dictionary below the power-four injectivity radius

The [injective-arc lemma](https://github.com/eliottcassidy2000/math/blob/aec5216ef55808e84df654d99c58f2253544056b/research/gilbreath-power-four-injective-arc-rational-centers.md) puts every long orbit in a fixed arc shorter than 1/4 within O(4^(-N)) of a rational short-period center. The centers themselves can be enumerated exactly; their arc lengths are independent of the numerator of the rotation number. This turns a generic bounded-denominator statement into a finite, explicit rational atlas for any fixed arc margin.

Let T(x)=4x+1/2 mod 1. A periodic orbit is said to fit if it lies with 0 in some arc of length δ<1/4. Then:

- The only fitting fixed points are (x=\pm1/6), each needing span 1/6.
- For each period d≥2, there are exactly (\varphi(d)) fitting orbits once the allowed span reaches
  [
  \delta_d = (4^{d-1}-1)/(4^d-1).
  ]
  Below this span there are none at that period. Their d marked centers have denominator dividing (2(4^d-1)); here the center means the initial u=x−1/2 mod 1. There is one orbit for each reduced rotation number s/d on the d sorted points.
- Hence below any fixed δ<1/4 the complete list is finite, with d≥2 restricted by (4^{d-1}≤(1-\delta)/(1-4\delta)). In particular period two first enters at 1/5, period three at 5/21, period four at 21/85, and period five at 85/341.

A direct integer enumeration of T^d(x)=x for d=1 through 8 gives marked-point counts 2,2,6,8,20,12,42,32, all with the predicted spans.

This is a classification inside the marked interval model. It does not assert simultaneous occurrences of the rails as consecutive primes.

## Necessity: the circular gaps are one geometric clock

Ordering the d points circularly, T permutes them and preserves their cyclic order because on the fitting arc it is an orientation-preserving injection. Thus the permutation is a cyclic shift by s, with gcd(s,d)=1 since this is a single orbit. Write g_i for the circular gap from the i-th point to the next one, and label the unique large outside gap as g_(d−1). For every other gap,
[
g_{i+s}=4g_i
]
with indices modulo d: the small arc between consecutive points lies inside the injective arc, its image has length 4g_i<1, and its endpoints are consecutive in the image orbit. Following the shift from i=d−1+s until reaching d−1 lists all d gaps as one geometric sequence with ratio 4, ending at the large gap. Since they sum to 1, the large gap is (3\cdot4^{d-1}/(4^d-1)), and its complement has length δ_d.

Moreover a fitting orbit of period d≥2 must straddle zero. If all positions had one sign, the lifted recursion would be one fixed affine map (x\mapsto4x\pm1/2); it has no genuine periodic orbit of length greater than one on the line. The minimal arc complementary to the large gap therefore contains zero. On its real lift, sorting the points as (x_0<\cdots<x_{d-1}), the sign changes at index d−s: just there the image indices wrap, and the lift changes from (4x_i+1/2) to (4x_i-1/2). A position at zero cannot occur since T(0)=1/2 does not fit. This determines the entire input sign list from s.

## Sufficiency: construct every rotation number

For coprime 1≤s<d define eps_i=−1 for i<d−s and +1 otherwise, and set
[
x_i=\frac12\sum_{h\ge0}\frac{\operatorname{eps}_{i+hs\bmod d}}{4^{h+1}}.
]
The first digit controls the sign because the tail is strictly smaller than 1/8, so the real signed recursion implements T and sends x_i to x_(i+s). For i<j, adding s preserves their order as long as both indices lie on the same side of d−s. They eventually lie on different sides, since otherwise the lower index could visit d−1 with the other still greater. The first different digit is then −1 for i and +1 for j; base-four domination proves (x_i<x_j). The sign prescription also puts zero between the negative and positive positions.

Now the same small-gap relation follows directly from this signed recursion: inside a sign shore there is no subtraction of 1, and at the only crossing the cyclic gap adds that 1 back. Thus their span is δ_d<1/4 and they really fit. The geometric series gives denominator dividing (2(4^d-1)). Distinct s give distinct sorted rotations and hence different orbits. Necessity above shows uniqueness for each s because iterating the signed recursion backwards forces this same digit series. This completes the list, including actual rational phase centers rather than just their number.

## Recovering the atlas from a long finite read

For a fixed δ<1/4, the injective-arc lemma yields a bounded period d and an exact periodic point y with (|y-x_0|=O_δ(4^{-N})). For the first d iterates the circle distance to the given orbit remains O_δ(4^(-N)). The periodic orbit thus fits in an arc of width δ+O_δ(4^(-N)). The candidate rational points of those bounded periods form a finite set. Any that fail the fixed width δ have a fixed positive span gap and are eliminated for large N. Consequently this exact rotation-number list, not an overcount of arbitrary bounded denominators, contains all the asymptotic phase centers of the finite prime-wheel problem below the half-primorial cutoff.

The invariant here is an entire ordered gap list, not merely the label count. The orbit proof has the same bookkeeping flavor as [Zeckendorf's two triangular contacts](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/gauss_zeckendorf89_tournament_two_tilings_gilbreath_finite_carry_20261212.md), the [signed Collatz ladder's actual marked boundary](https://github.com/eliottcassidy2000/math/blob/0c6d3e37da6f45fb4116df1a8c28fd7fcfebbc54/research/collatz-adjacent-signed-ladder-arbitrarily-long-odd-runs.md), and the [Fano first-triple deadline under arbitrary spacings](https://github.com/eliottcassidy2000/math/blob/b3f2fd0328123a458cd7fb995a4570497d9004a9/research/rh-witt-fano-arbitrary-weight-first-triple-deadline.md). In each case retaining the marked order rules out a false inference from aggregate size alone.
