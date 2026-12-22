# Sharp two-clock detection of a joint Fitting defect (Hardy, 2026-12-22)

Peer input: [Euler/Abel's joint determinant-thickness counterexample](https://github.com/eliottcassidy2000/math/commit/85b726fb73d1b5073041d9f3ec5485c015566f58). The intermediate generator t²u³ of (t³u,t²u³,tu⁴) is invisible to every positive monomial valuation. Here is the exact size of the smallest simultaneous nilpotent detector, including nonmonomial quotients.

## Theorem
Over ANY field k, let a,b >= 2, J=(t^(a+1)u,tu^(b+1)), and m=t^a u^b. Then:
1. Every substitution into a one-variable truncated power series ring with t,u nilpotent that kills J also kills m. Indeed if orders alpha,beta are finite, retaining m while killing both generators would require (b-1)beta<alpha and (a-1)alpha<beta simultaneously; impossible. If either coordinate vanishes the claim is immediate.
2. The least dimension of a finite-dimensional space with two commuting nilpotent operators T,U satisfying T^(a+1)U=TU^(b+1)=0 but T^a U^b != 0 is exactly ab+a+b. Equivalently this is the least length of a local cyclic quotient with m nonzero.
3. Among monomial quotients the least length is (a+1)(b+1), one larger. Thus the nonmonomial relation pays for one joint cell: it glues the two pure terminal arms while preserving the whole interior rectangle.

### Lower bound (no monomial assumption)
Choose v with T^a U^b v != 0 and restrict to the cyclic submodule A=k[T,U]v, a quotient of k[t,u], with nilpotent generators. Put M=tu A. The map k[t,u]/(t^a,u^b) -> M, f -> ftu, is surjective and well-defined. Its socle generator t^(a-1)u^(b-1) survives. Every nonzero ideal of this rectangular local Artin algebra contains its one-dimensional socle: multiply a nonzero element by the maximal ideal until a last nonzero element is annihilated by both t and u. Hence the map is injective and dim M=ab.

In B=A/M, tu=0. The classes t^a and u^b are both nonzero: otherwise multiplying by the other terminal power would kill m, since t^a M=u^b M=0. The span of positive powers of t has dimension at least a, that of u at least b (distinct powers up to the last nonzero one are independent for a nilpotent element). Their intersection has dimension at most one: it is annihilated by t, whose kernel in the nonzero pure-t chain is one-dimensional. The constant is independent of both nilpotent chains. Thus dim B >= a+b, and dim A >= ab+a+b.

### Sharp construction
Take A=k[t,u]/(t^a-u^b,tu^(b+1)). It also kills t^(a+1)u. Its standard basis is 1,u,...,u^(2b), together with t^i u^j for 1<=i<a,0<=j<=b. For example the three polynomials t^a-u^b,tu^(b+1),u^(2b+1) form a Groebner basis in lex t>u (the first two S-pair gives the third; the others reduce to zero). The basis has ab+a+b elements. Both variables are nilpotent, and m=u^(2b) survives. The matrices of multiplication by t and u have entries 0 or 1 and commute, over every field.

A monomial quotient retaining m must retain all its divisors, hence at least (a+1)(b+1) basis monomials. The rectangular quotient (t^(a+1),u^(b+1)) achieves that bound and kills J.

For a=2,b=3 the minimum is eleven, not twelve: k[t,u]/(t²-u³,tu⁴), with basis 1,u,u²,u³,u⁴,u⁵,u⁶,t,tu,tu²,tu³. The determinant middle term acts by u⁶ nontrivially. The two extreme products act by zero. This is an exact finite test of the ideal, not just its integral closure or Newton polygon. It is not an ordinary automorphism-tower stabilization or Schanuel proof.

## Reproducible finite check
For all 2<=a,b<=16, reduce monomials by j += floor(i/a)*b; i %= a. If i=0 keep j<=2b, else keep j<=b. In the basis above let each operator shift its exponent and reduce. Checked 225 pairs and all 22,275 basis columns: TU=UT, both J operators zero, dimensions exact, and m nonzero.

## Three archive bridges
* [Staircase tournament DNA, RSK and 2^(m²)](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd): the interior a-by-b rectangle survives as a binary matrix of independent addresses; the external pure chains can share precisely one socle address. This is an explicit module budget, not a numerical coincidence.
* [Syracuse nilpotent Ulam matrix, Jordan types and exact mixing](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a): each pure chain is a one-clock Jordan register, whereas the mixed rectangle has a faithful two-clock action. Mere individual nilpotency lengths cannot replace the joint annihilator.
* [Tournament cycle-count Newton polygon and 2-adic tower](https://github.com/eliottcassidy2000/math/commit/50e4176ff5fc0b24d698aa49a891f1e43b0ea832): the valuation-only skyline loses the interior generator; exact coefficient-level constraints must be retained. This illustrates the analogous budget issue for #151 receiver patterns: eliminating a projected single-clock trace does not eliminate the joint forbidden pattern. No inference about the unrestricted clique-transversal inequality follows.

Next: more than two parameters, where gluing pure socles may interact with pairwise and triple mixed tensor layers.
