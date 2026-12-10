# Prime powers are the only resonances in the first unparameterized branch jet

December 10, 2026. Two axes and a third branch y=x+c x^(N−1)+O(x^N), N≥3, are given. Seek an area-preserving formal change over R=Z/p^k, preserving both axes as sets and sending the third branch to the diagonal **through order N−1**, with no parameter on the diagonal prescribed. For this one-jet question the necessary and sufficient test is:

* If N is not a power of p, there is no restriction on c.
* If N=p^v and k<v, there is no restriction.
* If N=p^v and k≥v, c must be divisible by p.

Over Z_p the last condition applies at every prime power N. This includes p=2; it classifies the leading jet only, not all further coefficients. It complements the [transverse boundary ladder](https://github.com/eliottcassidy2000/math/commit/58754bd1796fa75e45d6e527b41c2ca2a0d1a25f), where both output coordinates are prescribed on the lines.

## Realize every allowed leading coefficient

Use x,z=Y as mixed coordinates, writing y=z+A and X=x+B. Closure is A_z=B_x. To preserve the axes as sets, it suffices that A is divisible by z and B by x. At mixed weight (i,j), i,j≥1 and i+j=N, write the pair as (a x^(i−1) z^j, b x^i z^(j−1)). The condition is ja=ib; the radial coefficient is a+b. With r=min(v_p(i),v_p(j)) and ν=min(k,v_p(N)), its attainable ideal is p^max(0,ν−r)R. Indeed if r<k, the primitive weight vector gives all solutions up to p^(k−r) corrections; if r≥k there is no condition. The same calculation over Z_p uses ν=v_p(N).

The maximal r of a mixed weight is v_p(N) except when N is a pure p-power, in which case it is v_p(N)−1. For the first case use i=p^v_p(N) and j=N−i; for the second use i=p^(v−1) and j=N−i. Thus c is in the attainable radial ideal exactly under the displayed test. Choose one such pair with a+b=c. On the target diagonal z=x+B(x,z), the source graph then has y=x+c x^(N−1)+O(x^N). Inversion of the mixed coordinate relation gives the desired map, whose Jacobian is one exactly. Only the quality of its match to the third branch is truncated.

## No lower reparametrization evades the obstruction

For necessity only the resonant case N=p^v, k≥v remains. Let F be any area-preserving map preserving the two axes separately. Its linear part is diagonal with determinant one. The form β=F*(X dY)−x dy is closed, restricts to zero on both axes, and has no coefficient of ordinary degree one because the two diagonal linear factors multiply to one. Thus at order x^(N−1)dx its restriction to the curved branch reads exactly the same as its restriction to the straight diagonal: substituting y=x+O(x^(N−1)) changes every term of degree ≥2 only in degree ≥N. In weight N there are no pure-axis terms and all mixed radial coefficients are divisible by p by the calculation above.

On the other hand, on a branch mapped to the diagonal through order N−1, write the common parameter as r(x). The coefficient of x^(N−1)dx in the pullback X dY equals that in r(x)r'(x)dx; errors O(x^N) do not affect it. Over integral lifts, the symmetric products of different coefficient indices contribute with factor N, and the diagonal product, if N is even, contributes with factor N/2. These are divisible by p: at odd p this is immediate, and at p=2 the condition N≥3 gives v≥2. The source x dy contributes (N−1)c at this same order. Consequently p divides c. The argument uses separately preserved axes.

For unit c this produces a non-removable first resonance exactly at digit v, but no obstruction whatever at a non-prime-power first weight. Higher weights of a full straightening problem may depend on the choices made at earlier weights; this note does not identify a global normal form.
