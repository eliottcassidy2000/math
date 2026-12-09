# Sharp monogenic Frobenius cost when p divides e

Complements Euler's unrestricted largest order and the [tame/large-prime Smith calculation](slack_seminar_frobenius_chart_smith_cost_20261209.md). Let O=Z_p[π], π^e=up with u a unit, p|e. Among all full-rank monogenic orders Z_p[y] with the **marked generator** y≡π^p mod pO, the minimum index valuation is

`(p−1)(e−p+e v_p(e))/2`.

It is attained by y=π^p+pπ. The claim is local and confined to the pure binomial model.

## Odd p: sharp full Smith profile

Set e=pm, a=v_p(e), and write y=π^p+pz. Subtract the constant coefficient of pz in the π-basis (this leaves the order and marking unchanged), so v_π(z)≥1. Put h=y^m−up. Then v_π(h)≥e(a+1)−p+1. For the k=1 binomial term this is immediate. For k≥2, use v_p(binomial(m,k))≥a−1−v_p(k). The excess over the proposed lower bound is at least

`(e−p+1)(k−1)−e v_p(k)`,

strictly positive for odd p when m≥2, since v_p(k)≤(k−1)/(p−1) and e≥2p. If m=1 no higher terms occur. Taking z=π attains the bound in h.

The vectors y^i h^j, 0≤i<m, 0≤j<p, form a monic triangular change from the usual power basis. Each is divisible in O by p to the integer power

`s(i,j) = floor((pi + (e(a+1)−p+1)j)/e)`.

Sorting these gives a componentwise lower bound for Smith exponents: modulo p^r the image has at most as many generators as columns with s<r. For z=π, these columns attain their valuation and their leading π-degrees after dividing out p^s are distinct: modulo e they are pi+(1−p)j, with j distinguished modulo p. Thus the divided columns form a basis, proving sharpness of the whole Smith list. Their sum is the claimed index. For e=6 at p=3 the optimal list is (0,0,1,2,3,3), toll 9, compared with unrestricted (0,0,1,1,1,1), toll 4.

## All p: pairwise proof of the minimum determinant

Normalize v(p)=1 and label embeddings of π by πζ for ζ in μ_e. By the [discriminant/index identity](https://math.mit.edu/classes/18.785/2018fa/LectureNotes12.pdf#page=8), the index valuation is the sum over unordered distinct pairs of the difference of their y-gap valuation and their π-gap valuation.

For a pair with root ratio ξ, z being an integral polynomial implies its conjugate difference has valuation at least 1/e+v(1−ξ), with equality for z=π. If ξ belongs to μ_p, the π^p terms cancel, so the contribution is ≥1 and z=π attains it. If ξ is not in μ_p, the π^p-gap dominates p times the z-gap:
- If ξ has nontrivial prime-to-p part, both root-of-unity differences have valuation zero and p/e<1+1/e.
- If ord(ξ)=p^b with b≥2, v(1−ξ^p)=p v(1−ξ), and (p−1)/e+1/p^(b−1)<1 since e≥p^b. 

Thus the contribution outside μ_p is exactly (p−1)/e, plus 1/p^(b−1) when ord(ξ)=p^b≥p². There are e(p−1)/2 pairs in μ_p and e(e−p)/2 outside. Each b=2,…,a supplies e·φ(p^b)/2 pairs, whose extra contribution is e(p−1)/2. The sum gives the formula. All gaps for z=π are finite, so the sharp example has full degree. Bareiss determinant checks for p=2,3,5,7, e≤35 multiples of p, and u=1 or 1+p agreed with the formula.
