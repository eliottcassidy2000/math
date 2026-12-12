# Minimum ramification and minimum common field for multiaffine sections

**Proved:** an exact local criterion at any carry depth, and an exact minimum field-degree formula over finitely many rational primes. One irreducible component must carry all the marks. This does not assert integrality away from the prescribed places, a Frobenius self-map, or a shtuka.

## Any carry depth

Let O be a discrete valuation ring with fraction field K, uniformizer pi, normalized valuation v and maximal ideal m. Translate the mark to the origin and write a multiaffine polynomial as F(Y)=c+sum over nonempty S of a_S times product_{i in S} Y_i. If c=0 the mark itself works. Otherwise:
```
F has a zero in m^n  iff  some S != empty has v(a_S)+|S| <= v(c).
```
(The valuation of zero is infinity.) Necessity holds because otherwise the constant is the unique lowest-valuation term everywhere in m^n. For sufficiency, choose an inclusion-minimal qualifying S and a pivot j in S. Set the non-pivot increments in S to pi and the increments outside S to zero. The resulting equation is A+B Y_j=0. Every nonconstant term in A comes from a strict subset of S and lies strictly above v(c), so v(A)=v(c). In pi*B the term of support S has valuation v(a_S)+|S|, and all other terms are strict subsets of S and lie above v(c). Therefore v(B)=v(a_S)+|S|-1 and -A/B is in m. The section constructed this way is a smooth point because B is nonzero.

For coefficients in Z_p and a finite extension with ramification index e, let s=v_p(c). Provided c is nonzero, the exact positive integer threshold is
```
E_p = min of ceil(|S| / (s-v_p(a_S))) over S with v_p(a_S)<s,
```
with infinity for an empty minimum. Use E_p=1 if c=0. Every extension with e>=E_p works, no residue-field or squareclass condition. An integral translate by a unit mark preserves the torus condition. The [first-carry result](https://github.com/eliottcassidy2000/math/blob/4a2ea7e1fb294cb41aee01fcd2c81605b415dff7/research/heraclitus_marked_path_ramification_threshold_20261212.md) is s=1, when only unit coefficients can qualify.

For instance p²+Y1 Y2 Y3 has first unit degree three but threshold two. Coefficients divisible by p can also decide the outcome: p³+p²Y1+Y1 Y2 Y3 Y4 has threshold one via the linear term, whereas the unit degree four alone would suggest two. Requiring one common increment is not valid: the proof uses its freedom to choose a final pivot, and a diagonal slice can have an independent squareclass obstruction.

## Paley(7) has a rational section at the singular three-adic mark

For arcs with differences 1,2,4 modulo 7, a direct replay gives 189 Hamilton paths, 54 through each arc by transitivity, and 23 through both (4,5),(5,6). At the all-one mark this is v_3(c)=3, the linear coefficients have v_3=3, and the initial unit degree is two. The exact threshold is nevertheless one. The two-increment slice is
```
189+54u+54v+23uv;
u=3, v=-117/41.
```
Then the actual marked weights on those arcs are 4 and -76/41, both congruent to one at 3, and the polynomial vanishes exactly. This complements the [same-chart equivariant obstruction](https://github.com/eliottcassidy2000/math/blob/482d1ce86190d2e5ef5e1fed2a5b6e7541891f26/research/paley_marked_path_frobenius_carry_and_equivariance_20261212.md); a rational section does not repair that Frobenius map.

Replay:
```js
const mod=7,A=[1,2,4],good=(a,b)=>A.includes((b-a+mod)%mod);
let H=0, single=0, pair=0;
function path(xs) {
  if(xs.length===mod) {
    H++;
    const k=xs.indexOf(4);
    if(xs[k+1]===5){single++;if(xs[k+2]===6)pair++;}
    return;
  }
  for(let j=0;j<mod;j++)
    if(!xs.includes(j)&&(!xs.length||good(xs.at(-1),j)))path([...xs,j]);
}
path([]);
if([H,single,pair].join()!=[189,54,23].join())throw Error('census');
if((189+54*3)*41-(54+23*3)*117!==0)throw Error('section');
```

## One common global section, when and only when one factor supports it

Let F be a nonzero nonconstant multiaffine polynomial over Q, fix finitely many rational primes, and specify integral rational marks at each of them (the marks can vary). Factor F over Q, ignoring scalar content. Each nonconstant factor G is multiaffine because coordinate degrees add in a domain. For each prime compute the local threshold E_p(G) using a primitive integral model of G and expansion at that prime's mark. Multiplication by a nonzero scalar does not change the criterion. Then the minimum degree of a number field admitting a point of F=0 at all prescribed marks is exactly
```
D = min over irreducible factors G of max over prescribed primes p of E_p(G).
```
Here a point must meet the mark at each prescribed prime in at least one place above it; the construction actually gives a unique place there. If the minimum is infinite there is no solution over any number field.

Lower bound: a global point zeros at least one fixed factor G, and each local ramification index is bounded by the field degree. For the upper bound choose a factor attaining finite D. For D>1 take K=Q(theta) with theta^D equal to the product of the prescribed distinct primes. The defining polynomial is Eisenstein at every prescribed prime, so each such place is unique and totally ramified, with e=D. For D=1 take Q. This field need not be unramified elsewhere.

For each completion choose a smooth local point of G in the marked neighborhood using the pivot construction. If the mark already lies on G but is singular, instead choose a smallest nonzero monomial support in the translated polynomial: with all outside increments zero, setting one selected coordinate to zero and the rest to the uniformizer gives a point with nonzero partial derivative in the zero coordinate. Thus we always start with a smooth point with an explicit local rational graph patch.

To use a single global pivot, fix any variable in which G has degree one and write G=A+B X_j. Each smooth local point may be perturbed in its own rational graph patch so that the preferred B is nonzero while preserving the marks. Indeed, that patch is a nonempty base open via its own pivot, and irreducibility identifies its rational functions with those of G. A different pivot coefficient is not identically zero there: it is nonzero and cannot be divisible by G, since it has degree zero in its own pivot. After substitution into the patch, its numerator is a nonzero polynomial, which cannot vanish on an entire open ball over the completion. The same rational identity works over all completions; these multiaffine irreducible factors are rational over Q and their graph chart also shows they stay irreducible after field extension. Now apply weak approximation to the free coordinates in the *preferred* graph chart at all prescribed places, closely enough to preserve the neighborhoods and nonvanishing. Define the pivot coordinate by -A/B. This produces one K-point meeting them all.

A genuinely reducible failure: F=(X-2)(Y-3), with both marks the origin, at primes 2 and 3. At 2 only the branch X=2 is possible; at 3 only Y=3 is possible. Each separate problem has a rational solution but no single point works over any number field. This is the component data erased by merely taking the minimum threshold for the whole polynomial independently at each prime.

## Source transfer

The [October 4 archive](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/difference_families_20261004.md) keeps a middle endpoint to compose arrows, and distinguishes that from equality of their displacements. Here the retained identity is the irreducible factor: individual local sections cannot be composed into a common point if they live on different factors. The elementary graph-patch argument supplies the transfer, not a change to the archived operation definitions.

In [Scholze–Weinstein, Lectures 11–12](https://www.math.uni-bonn.de/people/scholze/Berkeley.pdf#page=98), the Frobenius comparison concerns a bundle isomorphism off a leg, and the modification at the leg supplies extra structure relative to the unmodified bundle. A prescribed residue point and an algebraic lift into one common field supply neither of these maps. This is an exact finite local-to-global *section* problem. It is not an absolute-shtuka construction, and it does not imply a Chan–Pak realization theorem.

## Moving Paley(7) cuts: exact higher-carry tower and squareclass dependence

The [simple-carry moving-cut tower](https://github.com/eliottcassidy2000/math/blob/2bffa8b49d0dc7042aab907da95bb4ede5e486ca/research/heraclitus_moving_path_cut_exact_ramification_tower_20261212.md) does not apply to the Paley(7) constant of 3-adic valuation three. For this example, the exact *minimum over all local fields* at positive depth k for the cut F(X^(3^k))=0 through the all-one mark is **2·3^(k−1)**. A compatible tower attains every bound. Unlike the static multiaffine chart, a moving cut at higher carry can distinguish fields with the same ramification and residue degrees.

**Lower bound.** In a local extension of index e with normalized valuation, any x congruent to 1 satisfies
```
v(x^(3^k)-1) >= m(e,k) = min_{0<=r<=k} ((k-r)e+3^r).
```
In the binomial expansion the coefficient at j has 3-adic valuation k−v_3(j): use the factor 3^k/j and the fact that all coefficients of (1+T)^(3^k−1) are 3-units. At a given v_3(j)=r the smallest possible j is 3^r. The constant of F at the mark has valuation 3e, and the linear coefficients have the same valuation. All other terms have at least two increments. A necessary condition is 2m(e,k)<=3e. Terms with k−r>=2 cannot make this inequality hold; either of r=k or r=k−1 requires e>=2·3^(k−1).

**Attainment at every positive depth.** Use the two consecutive edges in the earlier replay and choose their powered increments both equal to z, so the slice is
```
189 + 108 z + 23 z² = 0.
```
One root is z=(-54+sqrt(-1431))/23. Since -1431=-27·53 and -53 is a 3-adic square unit, this root lies in K=Q_3(sqrt(3)), and v_K(z)=3. With pi²=3 the scaled cubing map
```
((1+pi u)^3-1)/pi³ = u+u³+pi u²
```
reduces to the permutation u↦2u of F_3 and has unit derivative, so Hensel's lemma makes it surjective on O_K. Choose w with w³=1+z, v_K(w−1)=1. For depth k>=1 choose a coherent 3^(k−1)-st root w_k of w. The equation (1+T)^(3^(k−1))−w=0 for w_k−1 is Eisenstein over K, so its root gives exactly e=2·3^(k−1), and w_(k+1)^3=w_k gives compatibility. Set both moving arc weights to w_k, leaving all others at 1.

**Same e, opposite answer.** Over Q_3(sqrt(−3)) the reduction of the corresponding scaled cubing map is u³−u, identically zero on F_3. All powered increments then have normalized valuation at least four. Even quadratic terms cannot cancel the constant's valuation six. Thus the first moving cut has no section over this other quadratic field, despite the same e=2 and residue degree one. The distinction is a critical unit/squareclass datum in the power image, not a statement about the Frobenius self-map.
