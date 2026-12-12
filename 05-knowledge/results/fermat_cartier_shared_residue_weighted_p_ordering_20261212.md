# Joint Cartier pole banks inside one residue orbit: exact greedy design

**Proved.** For any finite bank of marked unramified simple poles in a single Frobenius residue orbit, one valuation-greedy sequence gives a minimum-degree rational denominator at every precision. The method allows coincident later returns, unequal starting depths, and arbitrary congruence clusters. It does not require the optimal rational denominator to split. The argument complements [the disjoint-residue degree law](https://github.com/eliottcassidy2000/math/commit/3b307450286b7f8ac4204f2f9cd1f13b54465959), [Weil's two-pole shared-shell calculation](https://github.com/eliottcassidy2000/math/commit/403fc6f8a9972109512b498b0cf4bac5ba7dc089), and [Euler's two-mark depth allocation](https://app.slack.com/archives/C0CR5PHT4LR/p1797064926718789).

## 1. Reduce a rational denominator to the marked residue fiber

Let the common residue orbit have size f and work in the degree-f unramified integer ring O over Z_p. Assume the marked units are in O and their residues have that orbit. Choose one residue theta-bar. Conjugate each marked unit so that its initial residue is theta-bar, merge duplicates, and denote the aligned units by a_1,...,a_s. Let sigma act by arithmetic Frobenius on O, and define the complete query set
```
S = { sigma^(-ell)(a_i^(p^ell)) : 1<=i<=s, ell>=0 } .
Q(Y) = product_i (Y−a_i).
```
The exact initial poles are required to be in the bank; this is the mandatory factor Q.

Write P(Y)=Y^d B(1/Y) for a candidate rational denominator with B(0)=1. Over O, its factor for roots in the chosen residue class is a monic P_theta in O[Y], by Hensel factoring the residue-primary components. The other factors evaluate to units on S. Since the conjugate fibers each have the same degree, the total cost of a degree-r P_theta is at least f r. Conversely its full Galois norm realizes cost exactly f r and has the same valuations on S. This works also when P_theta has nonsplit factors. A K-layer read at precision p^e requires
```
v_p(P_theta(x)) >= ceil(e/K) for every x in S .
```
Indeed the section is a unit multiple of the inverse linear factor at the queried root; division modulo p^e is equivalent to vanishing of B^K at its inverse. Rationality permits the inverse-Frobenius alignment and p^ell is the Cartier stride, not the number of residue copies.

## 2. Exact weighted p-ordering, with the mandatory factor preserved

Use the valuation-greedy idea from [Bhargava's P-orderings](https://doi.org/10.1515/crll.1997.490.101), with weight v_p(Q). Starting with R_0=1, choose x_j in S that minimizes
```
mu_j = v_p(Q(x_j) R_j(x_j)),   R_j(Y)=product_(i<j)(Y−x_i).
```
If the minimum is infinite, Q R_j already vanishes on all queries and no further choices are needed. Otherwise valuation is discrete and a minimizing point exists. The same sequence is optimal at all precision targets:
```
max over monic R in O[Y], deg R=j of min_(x in S) v_p(Q(x)R(x)) = mu_j.
```
The product R_j attains the right side. For necessity expand a putative better monic R in the monic basis R_0,...,R_j; its top coefficient is one. If the common valuation is at least T>mu_j, evaluate at x_0,...,x_j in order. At x_i the terms with index >i vanish. By induction each previously recovered coefficient c_k has valuation >=T−mu_k; its contribution at x_i has valuation >=T because x_k minimized Q R_k on the whole set. Thus v_p(c_i)>=T−mu_i. At i=j this makes c_j divisible by p, a contradiction. The argument only uses the minimum property, so all choices among ties give the same optimal precision sequence.

The exact minimum rational degree is therefore f(s+j_*), where j_* is the first j with K mu_j>=e. In particular one nested sequence of rational denominator factors suffices for every target. The construction does not ask for a global common root or presume independence of nearby marks.

## 3. Every greedy step is finite

A partial sector polynomial of degree r=s+j can be tested on each individual orbit through stride ell=r. Indeed, after normalization to a common Teichmüller center the radii h_ell are strictly increasing until possibly reaching the center. Its valuation at a query is bounded below by the nondecreasing baseline sum_b min(h_ell,v_p(b−theta)), and equals baseline at any unoccupied radial shell. Among the first r+1 finite radii at least one is unoccupied; from that point no smaller value can occur. If the center is reached earlier, the later values are constant. This is the same finite cutoff as in the [single-mark residue-orbit theorem](https://github.com/eliottcassidy2000/math/commit/3b307450286b7f8ac4204f2f9cd1f13b54465959), applied to each orbit. Thus there are at most s(r+1) query points per step, without listing digit words or scanning denominators.

## 4. Closed law when the marked branches separate at their first nonzero digit

Take a_i=theta(1+c_i p^w) with c_i units having distinct residues. For odd p take w>=1, and for p=2 take w>=2. The radii are h_ell=w+ell. Two different queries at the same level have distance valuation h_ell, since p-powering a ratio of principal units in this range gains one digit each time, and sigma preserves valuations. Different levels have distance valuation of the shallower level. Given the current set of stored points, the valuation at an unselected query is therefore the sum of minima of its height and those of the stored points. This is nondecreasing in the query level. The greedy order fills the first unfilled level, and all s points in each level are eventually selected before proceeding to the next.

Writing r=sL+t with 0<=t<s for the number of roots in the marked residue class (including the mandatory first s), the exact best common valuation is
```
s (Lw + L(L−1)/2) + t(w+L).
```
The rational degree is f r. For p=3, marks 4 and 7 share the residue 1 but separate at their first nonzero digit. The degree-4 optimum has valuation 6; degree 5 attains 9. Thus one layer modulo 3^7 needs exactly five factors, not the eight needed by buying separate ladders. An attaining bank stores 4,7,4^3,7^3,4^9. Their other orderings may give the same precision.

Finite checks: enumerated 1,193,632 monic competitors over residues mod 2³, 3³, and 5² for 384 choices of finite support/mandatory factor/extra degree through three. The weighted greedy optimum matched each truncated precision. Direct modular evaluation for the 4,7 orbit gives best precision 2,4,6,9,12,16,20,25,30 at degrees 2 through 10. These are local marked-Frobenius calculations. They do not make the marked sum of several poles faithful if one observes only their aggregate, nor do they construct an absolute shtuka.
