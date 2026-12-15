# An optimal scalar read for marked transverse triples

**PROVED, finite residue and local DVR observer.** In the common-deleted-line extremizer for the [all-field punctured-plane theorem](https://github.com/eliottcassidy2000/math/blob/403f3af32f0df0e313dcd5380e52fdedbd7772cc/research/ramanujan_project11_three_punctured_planes_all_field_nonlinear_incidence.md), a named quadratic read distinguishes genuine transversals over every F_q with q≥4. For q≥5 no single affine-linear read can do it, even with arbitrary decoding. F4 is an exact exception: one linear read suffices, and there are 36 successful homogeneous forms in the six labelled address coordinates. At Witt precision m, one regular scalar read requires exactly 2m−1 output digits in the model allowing arbitrary input lifts; two same-precision linear reads suffice instead.

## Named chart and the residue lower bound

Take three labelled slice points
~~~text
A=(a0,b0,0), B=(0,b1,a1), C=((1−θ)a2,b2,θa2)
~~~
with a_i units and θ≠0,1 (both θ and 1−θ units over a DVR). We are given an ordinary collinear candidate, one point per named slice. Write C=(1−t)A+tB. In residue, t ranges through F_q minus 0 and 1. At any such t, choose a0≠0 and set a2=(1−t)a0/(1−θ), a1=θa2/t. The b0,b1 are freely chosen and b2=(1−t)b0+tb1. Equality of the named transverse addresses holds iff t=θ and b0=b1; equivalently a0=a1 and b0=b1. When t is not θ, every choice of b0,b1 is false.

Suppose a single affine read on all six addresses succeeded, with beta_0,beta_1,beta_2 the b-coefficients. On each false t-plane the read must be constant in b0,b1, since a nonconstant affine form would attain all field values on false candidates, including every value taken on genuine ones. Hence both beta_0+(1−t)beta_2 and beta_1+t beta_2 vanish for every t≠0,1,θ. For q≥5 there are at least two such t, giving all beta_i=0. Then a genuine candidate and one with the same a-registers but b0≠b1 are indistinguishable. This lower bound allows a linear form of the physical coordinates as well, since the marked coordinate changes are linear.

Over F4 let t* be the one remaining false parameter. The linear read
~~~text
(a1−a0) + b2 − (1−t*)b0 − t*b1
~~~
is zero exactly on genuine candidates: on t* the b-term is zero and the a-term nonzero; on θ the a-term vanishes and the b-term is (θ−t*)(b1−b0). To count all successful homogeneous forms, the beta-vector has to be a nonzero multiple of the b-term just displayed. With that vector, within each genuine a-fiber the false b-values attain every scalar except the genuine value. Thus all genuine values must agree across a, forcing alpha_0+alpha_1+alpha_2=0 for the three a-coefficients. On the t* fiber the distinct nonzero a-ratio vector imposes one independent nonzero test on these coefficients. There are q²−q choices for alpha and q−1 for beta, hence 36 at q=4. Constants merely translate the read.

In every field the one-scalar quadratic answer is the norm of (a1−a0)+ω(b1−b0) in the quadratic field extension, where 1,ω are a basis. Zero detects equality, not which of the two coordinates differed and not their actual values. Two separate difference scalars are sufficient at the original precision.

## The precise price in output digits

Use R=W(F_q), or any complete DVR with finite residue field, and let π be its uniformizer. All inputs are actual lifts in this supplied pencil chart, and the desired decision is whether a1−a0 and b1−b0 vanish mod π^m. Collinearity is preserved in the constructions below. The observer may combine all marked coordinates by one polynomial over R, or by a quotient of integral polynomials with unit denominator on the chart, at output precision ℓ. The decoder on that scalar is arbitrary. In this model the output can use more digits than the predicate asks to retain.

The unramified quadratic extension gives
~~~text
v_π N((a1−a0)+ω(b1−b0)) = 2 min(v_π(a1−a0),v_π(b1−b0)).
~~~
The normalized linear combination of 1,ω is nonzero in the quadratic residue field, so the valuation is exactly the smaller input valuation before taking the norm. Testing the norm against zero mod π^(2m−1) is therefore sufficient, independent of the chosen higher input digits.

For necessity when m≥2, fix any exact matched triple with base a,b. Vary the second endpoint by (a1,b1)=(a+π^(m−1)u,b+π^(m−1)v), while fixing the first. Define the third through the same chart: t=θa0/((1−θ)a1+θa0) has a unit denominator near the matched point. The remaining marked coordinates are regular functions of the two perturbations. Pull any proposed scalar read back to those two variables; to precision 2m−2, its change is just π^(m−1)(Lu+Mv) for two elements L,M of R, since all terms of order at least two vanish. Pick a primitive kernel vector of (L,M): divide (M,−L) by a generator of their common ideal, or use (1,0) if both vanish. The perturbed collinear candidate is false mod π^m, but its output equals the exact matched output mod π^(2m−2). Thus no regular scalar observer at that or lower precision can distinguish them. The case m=1 just needs one digit, since a constant cannot decide the predicate. The F4 linear exception does not extend even one Witt digit at the same read precision.

This lower bound concerns integral regular reads on a supplied smooth chart; arbitrary discontinuous encodings, intermediate digit branches, or reads from a larger output ring have different capacity. It tests one marked predicate, not the ambient graph–graph system, the actual fourth-face defect, or the missing global shtuka.

[Replay](https://github.com/eliottcassidy2000/math/blob/cd2e2f7f5ac0d084d465de767bd46dbcae42fe31/04-computation/heraclitus_project11_marked_transversal_norm_read_replay_20261215.js) checks all collinear candidates for q=4,5,7,8,9,11, tries all homogeneous affine directions at q=4 and 5, and checks the norm precision through m=4 over three prime DVR quotients. In the degree-60 F5 case one quadratic value separates the 20 genuine transversals from all 280 false ones without reconstructing either grid address.

## One scalar can also name a failed comparison

At odd residue characteristic choose the quadratic basis element ω with nonsquare residue norm, possible by surjectivity of the finite-field norm. Then ω is outside the base field because base norms are squares. If the norm is nonzero at the decision precision, remove its even valuation and test the leading residue. If only a fails mod π^m, that residue is a square; if only b fails, it is a nonsquare. If both fail, either name is valid. Thus one scalar **names an actual failed comparison** without recovering either address and at the same sharp 2m−1 digit price. Over F5 use u²+2v². In even residue characteristic u²+πv² gives a different locator: the two term valuations have opposite parity, so the first nonzero digit names a failed comparison with 2m output digits sufficient (no optimality claim for this extra digit).

The residue separation and F4 exception were found concurrently by [Lagrange](https://github.com/eliottcassidy2000/absolute-shtuka/blob/97b6a55784e92770061cabeaf8db00781fc5b4b8/notes/project11-common-deleted-line-exact-transversal-observer.md), who also prices false positives of a linear read. [Hardy's quadratic point observer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/64725071e21f390252ecc737e0c3b1b0e4858923/notes/project11-common-line-anisotropic-one-scalar-observer.md) reads a scalar at each point, while this is one combined endpoint query. The digit lower bound and square-class locator are independent refinements for this supplied chart, not for separately unknown slice relabelings.
