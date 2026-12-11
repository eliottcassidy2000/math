# Pollock: neither integral reader survives colliding outer residues on the cube-inner branch

In the degree-27 opposite-composition setup of [Gauss's good-reduction obstruction](./gauss_pollock_degree27_good_reduction_two_denominator_digits_excluded_20261211.md), suppose the monic inner and outer factors are integral, all parameter roots are in an unramified extension at 3, and the outer cubic has **exactly two distinct reductions**. Assume additionally that \(\bar u=v^3\) for a monic cubic \(v\). **Neither reader can be integral, regardless of the other reader's denominator depth.** The noncube branch is not ruled out. Section 4 treats triple coalescence separately. This argument in fact does not require unramified splitting.

## What survives collision

Work on each true outer fiber separately. Since the three labels of the integral reader have distinct reductions, that reader is constant as an exact label on any residue cluster. Each exact label occurs only three times in a true fiber, so each cluster has at most three roots. The cube reduction makes every cluster size a positive multiple of three, hence exactly three. Thus \(v\) is simple on the two relevant outer levels. These two levels, after cube-root Frobenius, lie in \(\mathbb F_3\); a repeated and a simple root of a cubic with precisely two distinct roots are both rational.

An integral read \(k\) is constant on each of the six distinct residue clusters. Its reductions distinguish the three actual labels, so all three lifts in any representative true fiber have the same exact value of \(k\). Consequently \(\bar k-k_{\rm label}\) vanishes to order at least three at the residue. In characteristic three this implies \(\bar k'\) vanishes to order at least three there; the derivative has degree at most 12 but at least 18 zeros counted with multiplicity. Hence \(\bar k=h^3,\ \deg h\le4\). On each simple \(v\)-fiber, \(h\) maps the three residues bijectively to the three label roots, commuting with Frobenius (up to the harmless cube-root permutation).

## Two distinct outer residues force additive \(v\)

In the \(1+2\) chart, each level would require exactly one rational root of \(v(t)-U\). If \(v\) is additive up to translation, a simple level has either 0 or 3 rational roots. If it is not additive, translating and scaling input and output over \(\mathbb F_3\) puts it in the form \(t^3+t^2\); that form has exactly one rational value (2) with exactly one rational preimage. Either way the two distinct levels are impossible.

In the irreducible chart, each level requires zero rational roots. The nonadditive normal form misses only one rational value, so \(v\) is additive. The only additive simple monic cubic that misses two rational values is \(v=t^3-t\), up to output translation, and the two levels are \(U=\pm1\).

## All nine integral reduction charts in that frame

Put \(U=t^3-t\). A degree-at-most-four \(h\), on the fiber \(U\), becomes \(c(U)+a(U)t+b t^2\), with \(a,c\) affine. The fiber has \(\operatorname{tr}t=0\) and \(\operatorname{tr}t^2=2\). Label trace 1 forces \(b=-1\). On either level \(U=\pm1\), \(1-t^2\) has characteristic polynomial \(X^3-X^2-2\). Indeed the elementary symmetric coefficients of the three \(t\)-roots are \(0,-1,U\). For their squares they are \(2,1,U^2\); shifting and negating gives trace 1, middle coefficient 0 and product 2. Translating \(t\) by a rational element preserves the fiber, so for each prescribed linear coefficient \(a\) there is exactly one constant \(c=1-a^2\) with the required characteristic polynomial. Uniqueness also follows because two distinct constants add a nonzero rational translation to a label set, and such a three-point orbit would have trace zero.

Thus all solutions are
\[
 a(U)=a_0+a_1U,\qquad
 c(U)=1-a_0^2-a_1^2-2a_0a_1 U,\qquad h=c(U)+a(U)t-t^2
\]
with \(a_0,a_1\in\mathbb F_3\). These nine possibilities satisfy the pointwise label constraints. The full divisibility keeps the collision multiplicities and eliminates all of them, as follows.


## The repeated outer level already kills the nine profiles modulo 3

Let \(U_*\) be the repeated nonzero outer level in the normal frame, \(U_*\in\{1,-1\}\). Write \(P(X)=X^3-X^2-2\) for the reduced monic irreducible chart. The exact integral read implies the monic degree-27 polynomial \(w(u(t))\) divides the chart polynomial evaluated at \(k(t)\) over \(\mathbb Z_3\): it vanishes at the 27 distinct parameter roots in the setup, and long division by a monic polynomial is integral. After reduction, \(\bar w(v^3)=\bar w(v)^3\) and \(P(\bar k)=P(h)^3\), hence \(\bar w(v)\mid P(h)\). In particular \(P(h)\) vanishes twice at each of the three roots of \(v(t)-U_*\). At those roots \(P'(h)=h\ne0\), so \(h'\) vanishes.

Now \(v'(t)=-1\) and
\[
h'(t)=a(U)-c_1+(1-a_1)t,\qquad c_1=-2a_0a_1.
\]
On the repeated fiber this is linear in \(t\); three roots force \(a_1=1\) and \(a(U_*)=c_1\). But then \(c_1=a_0\) in characteristic three, whereas \(a(U_*)=a_0+U_*\ne a_0\). Contradiction. No lift computation and no bound on the other read are needed.

## Triple coalescence also fails: one fixed coefficient modulo 9

Suppose instead that the outer cubic has only one reduction, and still \(\bar u=v^3\). Shift the outer variable so \(\bar w=U^3\). The three roots of the simple \(v\)-fiber now each carry nine distinct parameter roots, three from each true outer fiber. An integral read takes just one exact label on all nine at each residue. Thus the reduction of \(k\) minus that label vanishes to multiplicity at least nine. Its derivative therefore vanishes to order at least nine at each residue (the ninth-power term differentiates to zero). This gives \(\bar k=h^3\), and \(h\) minus its corresponding label has multiplicity at least three at each of the three residues. The same derivative argument now gives \(h'=0\) and \(h=at^3+b\), since \(\deg h\le4\).

The three labels are distinct, so \(a\ne0\), and an affine change of \(t\) over \(\mathbb F_3\) makes \(h=t^3,\ \bar k=t^9\). Rescale the outer variable to preserve monicity of the inner and outer lifts. Since cubing permutes the chart roots and \(v=0\) sees all three labels, \(v=t^3-t^2-c\), \(c=1\) or \(2\). Choose references \(k_0=t^9,\ u_0=(t^3-t^2-c)^3,\ w_0=U^3\) over \(\mathbb Z_3\). The actual chart polynomial at either label bank is \(P_j(X)=-40X^3+25X^2+32259X+2j\) for \(j=2,4\).

Use [Heraclitus's fixed-coefficient argument](./heraclitus_pollock_integral_chart_no_mod9_lift_20261211.md). Modulo 9, changing the coefficients of \(k_0\) by \(3K_1\), \(\deg K_1\le13\), changes \(P_j(k_0)\) only through \(3P'_j(k_0)K_1\), of degree at most 22 modulo 9. Changing \(u_0,w_0\) changes their composite through \(3(w_0'(u_0)U_1+W_1(u_0))\); the derivative term vanishes modulo 9 and the other term has degree at most 18. The degree-27 leading coefficient of \(P_j(k)\) modulo 9 is therefore \(-40\), and the degree-24 coefficient of the monic remainder is independent of every lift:
\[
 [t^{24}]\big(P_j(t^9)+40(t^3-t^2-c)^9\big)=40(-\tbinom 93)\equiv6\pmod9.
\]
The only other degree-24 contribution in the ninth power chooses one constant term and is divisible by 9. This contradicts divisibility, and completes the integral-read exclusion for all colliding outer reductions on the cube-inner branch.


## Triple coalescence with unramified splitting: at least one reader needs three digits

Now assume the parameter roots are unramified. Euler's repeated-level depth-one obstruction applies unchanged, for either two or three coalescing outer fibers and without an assumption on the other reader: each residue over a repeated outer value has at least six roots across the coalescing fibers. Some exact label repeats, making the primitive \(K=3k\) have a double reduced root there. The reduced Taylor read at that residue is then constant for the entire combined cluster. All exact labels on it coincide, so the repeated outer level would spend at least 18 degrees of \(K\), impossible.

In triple coalescence both reads of depth at most two would now have depth exactly two. Let \(K_j=9k_j\) be primitive. At any residue of the common level there are at least nine parameter roots: at least three from each true outer fiber. Thus some exact label occurs at least three times in that combined cluster, separately for each reader. Each \(\bar K_j\) has at least a triple zero. Fix an actual representative \(a\) and write the roots as \(a+3z\). Taylor expansion mod 27 gives the reduced reads as
\[
 k_j(a+3z)\equiv k_j(a)+(K'_j(a)/3)\bar z \pmod{3},
\]
since the reduced first and second Hasse derivatives vanish at the triple zero. In particular both label reads are affine in the **same** first digit.

On a single true fiber, a residue cluster has at least three distinct ordered pairs of labels. The affine pair has at most three possible values (one nonconstant individual read is injective in its digit, and has only three labels). Thus every true fiber has exactly three clusters with three pairs apiece. If both slopes were nonzero at any cluster, that cluster would identify the two entire label triples by an affine map. This is impossible: ratios of differences would be in \(\mathbb F_9\cap\mathbb F_{27}=\mathbb F_3\), so the triples would be affine \(\mathbb F_3\)-lines, contrary to trace 1. Thus at every cluster exactly one reader is constant. Within a true fiber the three triples partition the \(3\times3\) label grid. A whole row and a whole column cannot both belong to this partition, since they intersect; the constant reader must be the same on all three clusters. These slope conditions are the conditions on the *combined* clusters. The same reader therefore has only one exact label per nine-point cluster (distinct label reductions), and its primitive polynomial \(\bar K_j\) vanishes to order nine at each of three residues. Degree at most 13 is impossible.

Hence for unramified triple coalescence in the cube-inner branch both readers need at least two digits, and at least one needs three. The two-residue branch also needs both depths at least two under unramifiedness; the depth-(2,2) case there is not excluded by the argument above.
