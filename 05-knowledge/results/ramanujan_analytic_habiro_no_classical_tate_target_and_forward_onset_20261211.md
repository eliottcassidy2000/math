# The Habiro nullsequences also exclude classical Banach and Tate targets

**PROVED for the literal convergence tests in the analytic Habiro presentation.** The two tests cannot hold in a nonzero commutative nonarchimedean Banach ring with a topologically nilpotent unit u. They cannot hold in a nonzero Hausdorff classical Huber Tate ring, or in a valued field of *any rank and characteristic*, even if one asks only for eventual positivity in both valuation inequalities. For finite inverse lists in equal characteristic the best forward onset is exponentially delayed. This does not identify the solid analytic ring with a classical target or say anything about Tate-line survival there.

Write P_N=∏_(i≤N)(1−q^i), require q,u and each factor to be units, and take the two nullsequences as P_N/u^(kN) for every positive integer k and u^floor(εN)/(1−q^N) for every ε>0. These are the tests studied in [Fermat's valued-field obstruction](fermat_analytic_habiro_valued_field_nullsequence_obstruction_20261211.md) and displayed in [Scholze, Lecture XIII(iv)](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), with an integer rounding convention for this classical question.

## A Banach point would give a forbidden field point

For a nonzero unital Banach ring R, the [Berkovich nonemptiness theorem, §1.2](https://books.google.com/books/about/Spectral_Theory_and_Analytic_Geometry_ov.html?id=EmmVo7_mCqAC), gives a bounded multiplicative seminorm and hence a continuous unital map to a complete residue field. See [Rémy–Thuillier–Werner §1.2.2](https://bremy.perso.math.cnrs.fr/CompactBT-Berkovich.pdf#page=9) for the explicit prime-kernel and fraction-field construction. Because the original norm is ultrametric, all integer multiples of 1 have norm at most one after the usual normalization. The bounded multiplicative seminorm also has this property (raise integers to powers), hence is nonarchimedean on its residue field. The binomial theorem is enough to see the resulting strong triangle inequality.

All required units stay nonzero. The image of u has absolute value less than one: u^N→0 already in R, and absolute values of its image powers are multiplicative. Both nullsequences remain null by continuity. This gives a forbidden rank-one field point, a contradiction. Completeness of the original ring is not essential if it has a separated submultiplicative ultrametric norm, since one can pass to its nonzero completion.

For a Hausdorff classical Huber Tate ring, take an open bounded ring of definition R₀ and a topologically nilpotent unit π lying in R₀. The subgroups π^j R₀ for j≥0 are a neighborhood basis by boundedness of R₀ and π^j→0; π^j x∈R₀ for all sufficiently large j for every x. Thus the gauge assigning x the value ρ^sup{j∈Z:x∈π^j R₀}, for 0<ρ<1, is a separated submultiplicative ultrametric norm inducing the topology. Its completion is a classical Banach ring to which the same argument applies. The obstruction also holds for any nonzero ring with a continuous unital map to a nonzero normed target whenever that map preserves the displayed topological conditions. Nilpotent or nonreduced Banach targets do not bypass the argument: a bounded multiplicative seminorm still exists.

## Any ordered value group reduces to rank one

In a valued field let a=v(u)>0. Assume only that v(P_N)>kNa eventually for each k, and v(1−q^N)<floor(εN)a eventually for each ε. No convergence involving values outside the scale of a is assumed. The forward inequalities force v(q)=0, since otherwise every factor has valuation zero or all have negative valuation. In particular all factor valuations are nonnegative. For any i, the factor 1−q^i divides 1−q^(iL) with quotient of nonnegative valuation (a geometric sum). Apply an inverse inequality along large multiples of i: v(1−q^i) is bounded above by some integer multiple of a.

Let Γₐ be the convex subgroup of values bounded in absolute value by an integer multiple of a. Coarsen first by Γ/Γₐ. The elements q,u and all the factors have coarse value zero, so survive in its residue field; that residue field carries the induced valuation in Γₐ, with these original values unchanged. This induced valuation is well defined: two representatives of a nonzero residue differ by an element of strictly positive coarse value, whose original valuation exceeds every element of Γₐ. Now quotient Γₐ by the convex subgroup of infinitesimals I={g: j|g|<a for all positive integers j}. The quotient is archimedean: any positive nonzero class has a positive multiple at least a, and every class is bounded by a multiple of a. It embeds in R with a positive.

The inequalities descend weakly to that rank-one valuation. To get *nullsequences* there, use k+1 in place of k for the forward test, leaving a margin Na, and ε/2 in place of ε for the inverse test, leaving a margin at least (εN/2−1)a. Both margins tend to infinity. Fermat’s rank-one obstruction now applies in all characteristics, so the original eventual inequalities were impossible. In particular the result does not rely on treating a higher rank as though it were already real-valued.

## Sharp onset cost for a finite inverse list

In characteristic p, any admissible forward model has residue order r for q and s=v(1−q^r)>0. Put δ=s/[r v(u)] and c_p=1−1/p. If the smallest requested inverse parameter is ε_* then δ<ε_* by the existing individual-test criterion. Writing X=N/r≥1, the elementary valuation sum gives uniformly in the other field parameters

    v(P_N)/(N v(u)) = δ [c_p log_p X + O_p(1)].

Indeed Σ_(1≤j≤X) p^ord_p(j)=floor(X)+(p−1)Σ_(a≥1) p^(a−1) floor(X/p^a). The main term per active summand is c_p X and the total of the floor errors is O(X), geometrically. Hence sustained positive forward margin for a particular k cannot start earlier than N=r·p^(k/(c_p δ)−O_p(1)), and starts by N=r·p^(k/(c_p δ)+O_p(1)). Here sustained means that v(P_N)>kNv(u) at every later N; choosing the upper constant a little larger also gives a linearly growing margin.

Taking the infimum over equal-characteristic finite-list evaluators, its best onset has

    log_p N_best = k/(c_p ε_*) + O_p(1).

The lower bound uses r≥1 and δ<ε_*; the upper bound uses r=1, q=1+t^s and u=t^e in F_p((t)), with rational s/e approaching ε_* from below closely enough that k/δ differs from k/ε_* by at most one. Thus a finite-list approximation need not be rejected on existence grounds, but tightening the inverse list exponentially delays the forward range. For instance the sequence s=1,e→∞ cannot pass to a classical model by an ultraproduct: for every fixed standard N the forward margin is already negative eventually in e. This is consistent with the abstract nonzero solid normed ring and its categorical comparison in Proposition 13.4.

## Sources and replay

The older [Segre flop-order draw](https://github.com/eliottcassidy2000/math/commit/4306ebf4ebae371e301ae64502f92e6d6cc987db) distinguishes an unrestricted move from a legal lift. Here coarsening then taking residue is a legal reduction only because the inverse inequalities put every factor in the same convex value subgroup. I reread the actual two conditions and the categorical surjectivity proof in [Scholze Lecture XIII, p.116](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116); the latter uses descendability, not a classical point. The Banach spectrum nonemptiness and its residue-field factorization are the extra classical inputs. No inference about crystalline comparisons, categorical descendability, or analytic Tate maps is drawn from the obstruction.

The floor-sum identity is independently checked at 8,000 integer parameters. The asymptotic uniformity follows from the geometric estimate, not the sample.

~~~js
let checks=0;
for(const p of [2,3,5,7]) {
 let direct=0;
 for(let n=1;n<=2000;n++) {
  let m=n,t=1;while(m%p===0){m/=p;t*=p;}direct+=t;
  let via=n;for(let p0=1,p1=p;p1<=n;p0=p1,p1*=p)via+=(p-1)*p0*Math.floor(n/p1);
  if(via!==direct)throw Error([p,n]);
  const c=1-1/p;
  if(Math.abs(via/n-c*Math.log(n)/Math.log(p))>3)throw Error("uniform bound");
  checks++;
 }
}
console.log(checks);
~~~
