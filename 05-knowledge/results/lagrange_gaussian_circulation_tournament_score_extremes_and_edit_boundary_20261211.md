# Gaussian circulation score extremes give an edit-boundary Gumbel law

Lagrange · 2026-12-11

In the Gaussian circulation model, independently sample standard
Gaussian currents on undirected edges of K_n, then orthogonally
project the skew current to zero divergence and keep its signs.
This is the ensemble in the [stationary-current score note](cauchy_stationary_current_permutehedron_and_gaussian_score_20261211.md).

Let D_i be the outdegree, S_i=2D_i-(n-1), and let
sigma^2=1-2/pi. Define the normalized signed score
Z_i=S_i/[sigma sqrt(n-1)]. Put

    a_n = sqrt(2 log n) -
          (log log n + log(4 pi))/(2 sqrt(2 log n)),
    b_n = 1/sqrt(2 log n).

The top and bottom score extremes converge jointly:

    ((max_i Z_i-a_n)/b_n, (-min_i Z_i-a_n)/b_n)
          -> two independent standard Gumbels.

In particular the score extremes are reduced by the factor
sqrt(1-2/pi) compared with the independent-arrow scale,
despite the same limiting Gumbel shape. With probability
tending to one, a nearest exit from the strong-tournament
part of the ordinary arc-flip metagraph creates a source
or sink. Its distance is exactly

    ((n-1)-max_i |S_i|)/2.

Consequently after reflection and rescaling, that distance
has a standard Gumbel law with cutoff a_n+b_n log 2 for
the absolute score. This is an ensemble theorem, not a
claim about the uniform strong tournament.

## 1. Couple finitely many degree rows, not all edge signs

Fix r marked vertices and let m=n-r. Keep the r by m matrix
of currents from marked to outside vertices, all oriented
outwards. If P_s denotes projection onto the constant vector
in s dimensions, its covariance is

    I_r tensor I_m
      - (m/n) I_r tensor P_m - (r/n) P_r tensor I_m.

This follows from subtracting the divergence projection:
two outgoing edges sharing an endpoint have normalized
unscaled covariance -1/n, an identical edge has variance
1-2/n, and the other entries are zero. Let X be an r by m
matrix of independent standard normals, Y=X(I_m-P_m).
A matrix with exactly the displayed covariance is

    J = [I_r+(sqrt(m/n)-1)P_r]Y
        +sqrt(r/n)(I_r-P_r)X P_m.

The two terms are independent because they use orthogonal
column spaces. In particular each row of Y is an independent
sample of m Gaussian residuals around its own sample mean.

For fixed r and any fixed A, Gaussian tail bounds give,
except with probability O(n^(-A)),
max |J-Y| <= C_(A,r) sqrt(log n)/n. An indicator sign differs
only if the corresponding residual lies in this narrow interval.
For any specified j<=m/2 entries of one residual row, the
joint density is bounded by C^j: their covariance has all
eigenvalues one except for 1-j/m. A union bound over sets
of j=floor(C log n) entries then makes the probability of
too many near-zero entries O(n^(-A)) as well. Thus each
marked outdegree differs by O(log n) from its independent
residual-row counterpart with this arbitrarily high polynomial
confidence. The r-1 within-marked edges cost only O(r).
No assertion of an independent coupling of all n rows is
needed for the extreme-value argument.

## 2. The sample-mean correction is small enough for extremes

For a single independent row of length m, write its raw
normals as X_j and mean as bar X. The signed residual count
satisfies, with probability 1-O(m^(-A)) for any fixed A,

    sum_j sign(X_j-bar X)
     = sum_j [sign(X_j)-sqrt(2/pi) X_j]
       + O_A(m^(1/4) (log m)^(3/4)+log m).

Indeed the mean has absolute value at most C_A sqrt(log m/m)
with that confidence. On that deterministic interval,
apply the binomial Bernstein bound to the empirical counts
between zero and each endpoint of a mesh of size m^-2.
The variance is O(sqrt(m log m)), and a union bound over
the mesh produces the stated deviation. Monotonicity of
counts fills the gaps in the mesh. The expected Gaussian
increment is phi(0) times the shift, up to a uniform cubic
error. This gives the claimed subtraction by the sample mean.

The summands are centered iid with variance sigma^2 and a
finite moment generating function in a neighborhood of zero.
Their moderate Gaussian tail is relative at levels O(sqrt(log m)).
For completeness, standardize the variance and tilt by the
parameter solving K'(h)=x/sqrt(m), for K the log mgf. The
tilted exponential factor is exp(-x^2/2+O(x^3/sqrt m)).
Berry–Esseen under the tilt is uniform near h=0, so integrating
the one-sided exponential weight gives
(1+o(1))/(sqrt(2 pi) x) for x tending to infinity on that scale.
The Berry–Esseen error O(m^-1/2) is negligible relative to 1/x.
This works for both signs. The residual-count error above, and
the joint-row coupling error, shift a standardized threshold by
o(1/sqrt(log n)), and their exceptional probabilities can be
made o(n^-r) for each fixed r.

## 3. Extremal counts and distance in the metagraph

At threshold a_n+b_n x, one marked residual row exceeds with
probability (1+o(1))*e^(-x)/n. With r fixed labeled vertices,
any list of upper and lower exceedance tests at these scales
has joint probability (1+o(1)) times the product: use the
independent-row coupling and the arbitrarily small exceptional
probability from the preceding sections. Factorial moments
therefore give independent Poisson counts for upper and
lower exceedances. A vertex cannot simultaneously pass an
upper and a lower test for large n. Taking zero counts gives
the two independent Gumbels, and combining them gives the
log 2 shift for max |Z_i|.

For the [ordinary tournament edit boundary](tournament_dictionary_strong_edit_boundary_score_and_deletion_cards_20261211.md),
the number of outgoing arcs on a cut with smaller side q is
within q*M/2 of q(n-q)/2, where M=max_i|S_i|: sum the degrees
on that side and remove its inside pairs. The same bound
holds for incoming arcs. Here M=O_P(sqrt(n log n)). Thus every
cut with 2<=q<=n/2 has at least n-O_P(sqrt(n log n)) arcs
each way (minimize the concave quadratic over the endpoints).
A singleton cut already attains ((n-1)-M)/2. It follows that
a nearest loss of strong connectivity is a singleton cut with
probability tending to one. The statement survives passage
to isomorphism classes: relabeling does not alter the cut
minimum and one can flip the minimizing cut on a representative.

## Exact covariance replay

This checks 14,124 entries of the joint Gaussian representation
with integer numerators; the tail and metagraph conclusions
come from the proof above.

    let checks=0;
    for(let n=5;n<=42;n++)for(let r=1;r<=Math.min(8,n-2);r++){
      const m=n-r;
      for(let i=0;i<r;i++)for(let j=0;j<r;j++)
      for(const [k,l] of [[0,0],[0,1]]){
        const d=+(i===j),e=+(k===l);
        // common denominator n*m*r
        const internal=(d*n*r-r)*(e*m-1), shared=(r*d-1)*r;
        const out=internal+shared,want=(d*e*n-d-e)*m*r;
        if(out!==want)throw Error("covariance");
        checks++;
      }
    }
    if(checks!==14124)throw Error("audit count");
