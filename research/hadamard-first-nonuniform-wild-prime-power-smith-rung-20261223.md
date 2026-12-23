# Pass212 — first nonuniform prime-power Smith rung
Roots: cyclotomic denominator towers, cyclic blind digits, four-phase anchor Smith carry. Pure math generalizing pass211.

Assume n=p^a odd, p∤k, alpha's first nonzero formal coefficient modp is m=p+1 (the first larger even order), and the primitive-p comparison has valuation v_(ζ_p-1)(α(ζ_p))=p+1. Then p-primary critical group is
C_(p^(a-1)) ⊕ (C_(p^a))^(p-2) ⊕ C_(p^(a+1)),
where C1 is omitted. This is the first exact two-sided redistribution of the uniform depth budget.

Proof: as before R=Z_p[[t]]/(t²Q), with Q distinguished monic degree p−1, rank R=p+1. Its augmentation ideal identifies with S=Z_p[[t]]/(tQ) by multiplication by t, a free rank-p lattice. Let F_a=(1+t)^(p^a)−1. The torsion quotient is coker multiplication F_a/t on S. Write z=F_1=p t U0(t)+t^p; since t^(p+1)∈p t²R, z²∈p t²R. Thus z^(p−1)/p∈t²R, and binomial expansion gives F_2=p F_1 U for a unit U. Subsequent iterates multiply again by p times a unit. Dividing the identity by t corresponds exactly to the map on S (tR≅S), so F_a/t is p^(a−1)(F_1/t) times a unit.

At a1, quotient S/(F_1/t) identifies with W/(tQ), W=Z_p[ζ_p], t=ζ_p−1, because F_1/t=Φ_p(1+t). The assumed alpha valuation implies tQ has valuation p. Hence W/(t^p) has additive p-rank p−1, total exponent sum p, and elementary valuations one repeated p−2 and two once. On the free rank-p S, this means multiplication F_1/t has Smith 0,1^(p−2),2 as valuation profile. Scaling by p^(a−1) gives precisely claimed profile, including the asymmetric a−1/a+1 pair. Order remains p^(a p), but the determinant misses both extremal marks.

Concrete example p5,n25,k11,D={1,3,6,7,8,10,11,14,15,16,18}. Binomial expansion of α mod5 at X=1 gives leading coefficients [0,0,0,0,0,0,2] through order6. Reduction at ζ5 in basis 1,ζ,ζ²,ζ³ has coefficients [110,0,-5,-5]. Divide by5: its value and first derivative at1 vanish mod5, second binomial coefficient nonzero, so valuation6. Predicted (and derived) p-primary factors 5,25,25,25,125. The total depth equals five factors of 25, yet free comparisons have unequal individual defects. This is exactly the user's gluing motif of separate orders 1,3 rather than determinant order4, now on a literal circulant arithmetic lattice.
