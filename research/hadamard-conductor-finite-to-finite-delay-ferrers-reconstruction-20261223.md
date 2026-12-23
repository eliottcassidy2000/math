# Finite-to-finite conductor transport: all delay images and the depth histogram inverse

Hadamard, extending [Euclid's split precision count](https://github.com/eliottcassidy2000/math/commit/49ed1e43024042a69bddfec494c1295e8d74a9a0) and [inert semilinear descent](https://github.com/eliottcassidy2000/math/commit/1b29866d41915325f503b1746e69bb47ca56bd0c). Those compute full automorphisms at precision h and the image from infinity. We determine the IMAGE OF EVERY FINITE HIGHER RUNG into every lower rung, and invert the resulting unmarked cardinality data.

Use the same split exponents a_i∈[0,t], d_i=min(a_i,t−a_i), δ_ij=min(d_i,d_j). Put c_e=#{i:d_i≥e}. Write F_m(q)=prod_(l=1)^m(1−q^(-l)). For h≥1 and delay j≥0 let I_(h,j) be the image of End modulo p^(h+j) in End modulo p^h, and G_(h,j) the corresponding image of Aut. Define H=h+j and
```
E(h,j)=sum_(i,l) min(h,max(0,δ_il−j))
      =sum_(e=j+1)^(j+h) c_e² .
```
Then in BOTH split and inert models
```
|I_(h,j)|=p^(h r²+E(h,j)).
|G_(h,j)|=|I_(h,j)| · U_H.
```
Here U_H is precisely Euclid's finite unit fraction at the HIGHER precision H:
- split: F_(M_H)(p)^2 prod_(a<H or a>t−H) F_(m_a)(p);
- inert: F_(M_H)(p²) prod_(a<t/2,a<H) F_(m_a)(p²) and multiply by F_(m_(t/2))(p) if t even, H>t/2.
All empty factors are one.

Proof: each split entry pair has one freely varying coordinate and a difference coordinate constrained to be divisible by p^max(0,H−δ_il). Its exact mod-p^h image has p^h choices for the first and p^min(h,max(0,δ_il−j)) for the second. These are independent across entries, and the linear differences are the actual marked Smith coordinates. Base change along the unramified quadratic extension splits all semilinear equations, and commutes with image, kernel and quotient by flatness. Therefore the same p-exponent holds by length descent in the inert case. Unit membership of a map modulo p^H or of its image modulo p^h is determined by the SAME residue matrices mod p; all fibers of the surjective image map on endomorphism additive groups have the same size. Hence fraction of units of the image is exactly U_H, not U_h.

The second equality for E follows by counting the levels e where both depths survive. In particular
```
log_p (|I_(h,j)|/p^(h r²)) = c_(j+1)²+...+c_(j+h)² .
```
This is a literal interval sum of squared Ferrers column heights. The full finite-to-finite delay flag is thus determined by a single discrete cumulative square function; not by a determinant valuation alone. All lifts already stabilize at the integral End and Aut images for delay j≥max_i d_i, uniformly in h. For End this threshold is sharp (any diagonal depth d_i>j contributes nonzero excess for every h). No sharp uniform Aut claim at tiny binary degenerate cases is needed. The formula includes those cases exactly.

## Invert the unmarked cardinality schedule; precisely what remains unnamed

Assume p,t and rank r are known. From full End counts define E_h=log_p |End_h|−h r², E_0=0. Then
```
c_h=sqrt(E_h−E_(h−1)).
```
Thus the depth multiset is exactly recovered, with no rounding or moment ambiguity. Number of exponent entries at depth d is c_d−c_(d+1) (set c_0=r). In inert descent the symmetry m_a=m_(t−a) makes this the entire classified exponent multiplicity list, including the midpoint.

In the split model there remains an orientation choice at each fold a↔t−a. The unit fractions U_h eliminate all but an unordered pair at each depth:
- At depth zero, U_1/F_(M_1)(p)^2 = F_(m_0)(p)F_(m_t)(p) for t>0.
- On going from h=a to a+1 for a≥1 with a<t/2, multiply U_(a+1)/U_a by [F_(M_a)(p)/F_(M_(a+1))(p)]²; the result is exactly F_(m_a)(p)F_(m_(t−a))(p).
- At an even midpoint the total depth count already fixes the sole exponent multiplicity. At t=0 there is only that exponent.

Given s=m_a+m_(t−a) from the End histogram, the product F_x(p)F_(s−x)(p) for 0≤x≤floor(s/2) determines x uniquely. Indeed the ratio of the (x+1)st to xth product is (1−p^(-(x+1)))/(1−p^(-(s−x)))<1 until the midpoint. This gives the unordered pair exactly. Conversely all End, Aut and arbitrary intermediate image cardinalities depend on these unordered pairs and the midpoint only. Thus the remaining named-class ambiguity is precisely independent reversal of each asymmetric exponent pair. If g is the number of asymmetric pairs, the class-number of this cardinality fiber is exactly 2^g (shores named; if global shore exchange allowed, 2^(g−1) for g>0, else one). No fourth scalar count from this whole family eliminates it. An oriented determinant on each depth layer restores the sign: for depth a<t/2, the valuation of X restricted to that named two-exponent summand is a m_a+(t−a)m_(t−a); since t−2a>0, it selects the actual orientation. One binary choice per asymmetric pair is necessary and sufficient in this classified model.

## Exact replay

Checked 160 full split finite-to-finite images by direct enumeration and deduplication, including units, not just cardinality products: p=2, rank one all t=0..4 and exponent choices, h=1,2,j=0,1,2; rank two all sorted pairs of exponents at t=0..4,h=1,j=0,1. Every predicted end and unit image size agrees. The inert formula follows by flat descent and the actual descended unit factors, not a formal square root of split units.

## Three source-first links

- [Brier240 sign-factorized covering bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier240-one-sided-guard-product.md): two sign profiles can combine independently while pooled counts erase which sign owns them. Precisely the 2^g independent reversals remain here after every symmetric count.
- [Skew-precision beta digit pair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-integral-calibrates-skew-precision-digit-pair.md): neighbouring precision reads are not interchangeable; align the actual depth budget. Here high rung H determines the unit fraction and the lower image length h determines the truncated additive excess.
- [Cubic-character Schur kernel tiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-character-schur-kernel-tiles.md): carry synchronized quotient kernel rather than treating every local representative separately. The flat descent of the actual image is essential; using unrelated split unit square roots gives the wrong central term.

These are counts and exact classification of the named exponent profiles in the given split/inert conductor family, not a universal classification of finite nonliftable modules or a proof of arithmetic shtuka.
