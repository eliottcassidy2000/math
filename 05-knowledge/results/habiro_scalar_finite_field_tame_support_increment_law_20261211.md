# Finite-field scalar Habiro products: exact tame support and an independent increment law

2026-12-11. Extend [Fermat's character-valued digit law](fermat_habiro_character_valued_pochhammer_digit_law_20261211.md) from the prime field to every finite residue field. The support over an extension field generally **is not** the product of admissible valuation and residue-unit marginals. It is a particular subgroup that couples them. The class at a random position in the sequence becomes uniform there and independent of every fixed window of following class increments. The increments have a joint, exactly computable p-adic law; they are not asserted mutually independent. This is a scalar model, not a realization in the analytic Habiro stack or an identification of a Tate or Artin object.

## Exact support on the tame quotient

Let k=F_(p^f), p odd, D=p^f−1, q=ζ(1+cπ^a), with a≥1 and c≠0, and let t be the order of ζ. Fix 0≤r<t and set N=tM+r. The tame class is in G=(Z/D)×k× by valuation and leading coefficient: taking D-th powers is bijective on principal units. Write P_r=∏_(h=1)^r (1−ζ^h), cancel the fixed factor (0,P_r), and denote the resulting class by V(M). Fermat's identity is

    V(M) = (a S(M), (-t²)^M c^S(M) U(M)),
    S(M)=Σ_(1≤j≤M) p^v_p(j),    U(M)=∏_(1≤j≤M) overline(j/p^v_p(j)).

The exact support, with uniform limiting law, is

    H = { (a s, c^s u) : s in Z/D, u in F_p× } ⊂ G.

In particular its cardinality is (p−1)·lcm(D/gcd(D,a), ord(c F_p×)). Equivalently the valuation and the image of the residue unit in k×/F_p× run on the same cyclic clock, with the F_p× factor free. This recovers the product rule over the prime field but explains the additional constraint over extensions.

Here is the digit proof of equidistribution. If b_i are the digits of M from least to most significant, S(M)=Σ_i b_i w_i, where w_0=1 and w_i=p^i+i(p−1)p^(i−1). This follows by iterating S(pM+b)=pS(M)+(p−1)M+b. The digit b at position i contributes to V the element

    (a w_i b, c^(w_i b) ((−1)^i(−t²))^b b!).

All digit elements lie in H. Fix a nontrivial character on H. At any position i that is a multiple of 2fD, one has w_i=1 modulo D and i even. The normalized character sum over b at that position has magnitude strictly less than one. Indeed all summands would otherwise agree with their b=0 value, one. The b=1 term would force the character of (a,c(−t²)) to be one, and successive digit quotients would then trivialize its restriction to the entire F_p×. Those elements generate H. At all other positions use the trivial bound of one. The strict spectral bound on one position in each block of 2fD gives a power-saving count error by factoring complete base-p blocks. The argument works with any fixed higher digits and any starting digit phase; decompose an initial interval into at most p−1 aligned blocks at each size. Thus V(M) is uniform on H up to O(X^(1−η)) for some η>0 over M<X. Every class in H occurs, and the pointwise formula rules out every class outside it.

## Independence of the starting class and the joint window law

Define the increment as V(M+j)/V(M+j−1) in the product group, with division in the second coordinate. For v=v_p(M+j), and b the first nonzero base-p digit of M+j, the exact increment equals

    I(v,b) = (a p^v mod D, (−t²) b c^(p^v)).

Fix a window j=1,…,J. As M ranges over an initial interval, the joint law of V(M) and the J increments converges with power-saving counting error to the product of:
- uniform measure on H;
- the pushforward of Haar m∈Z_p by (I(v_p(m+j), first_nonzero_digit(m+j)))_(1≤j≤J).

To prove it, first fix M modulo p^h. Unless some M+j is divisible by p^h, the entire window is thereby fixed. Increments can be discarded on exceptional classes with counting error O_J(X/p^h+1). The high digits of M in each remaining class still satisfy the same uniform power-saving estimate, uniformly in its low digits (their contribution simply translates H). Summing the high-digit errors costs O(X^(1−η) p^(hη)); the imbalance of the low classes costs at most O(p^h). Take p^h comparable to sqrt(X). This also shows that replacing the truncated window law by Haar costs O_J(X/p^h).

There is a finite rational computation for the Haar part. Choose p^h>J. In each class of m modulo p^h at most one offset is divisible by p^h. All others have known v and b. At the possible exceptional offset the additional valuation v−h is geometric, the first nonzero digit uniform in F_p×, independent of that valuation. Since I depends on v only modulo f, sum a geometric series. For a single increment the explicit probability for v≡s mod f and b=u is p^(−s−1)/(1−p^(−f)), for 0≤s<f and u∈F_p×; combine entries if they produce the same class.

### Example and finite check

Take p=3, f=2, t=1, a=2, and c primitive of order eight. Encode the unit by its exponent relative to c, so F_3× has exponents 0 and 4. The support consists of the eight pairs (2s mod 8, s or s+4 mod 8), s=0,1,2,3. The independent one-step limit gives probability 3/8 each to (2,1) and (2,5), and 1/8 each to (6,3) and (6,7). The direct integer recurrence over 0≤M<3^10 produced all eight starting classes, with counts between 7300 and 7462 (uniform expectation 7381.125). The four one-step counts in the order just listed were 22143, 22144, 7381, 7381.

The same high-digit argument works simultaneously for finitely many scalar steps with the same p, t and M: replace H by the image of the common pair (S modulo D, U in F_p×) together with the displayed common (−t²)^M unit factor, or absorb that factor into the common F_p× coordinate. In particular their starting tame classes share a single clock; adjoining more models does not make the classes independently uniform.
