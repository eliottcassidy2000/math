# Deep marks force an exact monomial height regime in every rank

Extend the [exact rank-two marked threshold](https://github.com/eliottcassidy2000/math/commit/dad6d2c9f3029555d6734b999e1e5865bc5d072c) and [unmarked projective evaluation norm](https://github.com/eliottcassidy2000/math/commit/ae5989cd697fb384aa3964dd33c45e76404275c1). Let D=p^K, degree bound d>=1, and keep the comparison point fixed at zero modulo p^e. Define H(d,K,e) as the worst, over integer t divisible by p^e, of the smallest sup coefficient norm of a nonzero P of degree <=d with P(t)=0 mod p^K.

* In the shallow range (d+1)e<=K, let m=floor(p^(K/(d+1))) and t be its largest multiple of p^e. Then m/2 <= t <= H(d,K,e) <= m; the displayed t has shortest norm exactly t by the digit argument. If (d+1)|K both bounds give the exact answer m.
* In the deep range (d+1)e>=K, the exact answer is **p^max(0,K−de)**. The fixed section X^d already works with coefficient 1 once de>=K. Thus local precision beyond K/(d+1) does not just narrow the uncertainty gradually: it gives a different constructive short section and a different height exponent.

For the deep upper bound use p^max(0,K−de) X^d at all t=p^e s. To attain it choose t=p^e. If de>=K there is nothing to prove. Otherwise set B=p^(K−de)<=p^e. Suppose all nonzero coefficients of P have absolute value <B and i is the lowest index with nonzero coefficient c_i. Its valuation is <K−de and <e. In P(p^e)/p^(ei) all higher terms have valuation >=e, so the lowest coefficient cannot cancel. Hence v_p(P(p^e))=ei+v_p(c_i)<K. This rules out all smaller coefficient boxes at that chosen mark.

The fixed evaluation row is the entire finite input to this test, so the threshold explicitly says how much of that row must be kept before a new small-section mechanism is guaranteed. It is a model calculation for the quantitative comparison requirement, not a construction of absolute shtukas or a height inequality for rational points.
