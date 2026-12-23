# First group-algebra zero rungs in the projective plane of directions F_p^2

Ordered circle 31/223, source 000213 README at a9d52cd52f439085d5bcb306a8c318cd258878e9. Standalone algebraic geometry of direction multiplicities, not a strengthening of the general additive-basis theorem.

Work in F_p[G] for G=F_p^2. Let v_i be nonzero vectors; F=product_i(X^(v_i)−1). Scaling any v_i by a nonzero scalar multiplies its factor by a unit: for 1<=a<p, X^(av)−1=(X^v−1)(1+X^v+...+X^((a−1)v)), and the second factor has nonzero augmentation a in this local ring. Thus vanishing depends only on the multiplicities of the p+1 projective directions.

**Theorem.** For a pool of N<=2p−2 factors:
- If N<p, F is nonzero.
- If p<=N<=p+2, F vanishes iff either a direction occurs at least p times or all p+1 directions occur.
Beyond these rungs the criterion is not sufficient in general. At p=5,N=8 there are exactly 90 direction multiplicity vectors vanishing without either condition; at p=7,N=10 there are none, but at N=11 there are 224. These finite examples are in the stated projective representatives.

**Proof of reduction to binary homogeneous forms.** Write x=X^(1,0)−1 and y=X^(0,1)−1, so the ring is F_p[x,y]/(x^p,y^p). If N<p, the lowest homogeneous piece is a nonzero product of nonzero linear forms, degree N, and no monomial can belong to the ideal (x^p,y^p). For N>=p, use the invertible substitutions u=log(1+x), w=log(1+y), truncated before degree p; they give the same truncated-power ideal F_p[u,w]/(u^p,w^p), since each coordinate is its original variable times a unit. For v=(a,b), modulo total degree p the group element equals exp(a u+b w), truncated before degree p. This follows from the formal exp/log identities in degrees below p, whose denominators are invertible. Therefore X^v−1=L_v E_v + R_v with L_v=a u+b w, E_v a unit (constant 1), and R_v of degree at least p. Replacing any one factor by R_v gives total degree at least p+N−1>=2p−1 and hence zero in the rank-two truncated ring. Exactly, F vanishes iff P=product L_v belongs to (u^p,w^p). Note this log argument is specific to the two-dimensional total-degree ceiling.

For N=p+s, s=0,1,2, membership means P=u^p A+w^p B with A,B homogeneous of degree s. Evaluate at rational projective points: since a^p=a in F_p, the homogeneous form Q=u A+w B, degree s+1, has as zeros all rational roots of P. If Q≡0, every rational projective point is a root of P, so all directions occur. Otherwise at most s+1<=3 distinct directions occur. For one or two directions change basis to u,w; membership is exactly an exponent >=p. For three directions use GL_2 and nonzero scales to write P=u^a w^b (u+w)^c. If all a,b,c<p, with total N<=2p−2, some term survives: the integer t satisfying max(0,b+c−(p−1))<=t<=min(c,p−1−a) exists. The expansion term u^(a+t)w^(b+c−t) has nonzero binomial coefficient binom(c,t) mod p. Thus no other vanishing is possible.

Conversely p occurrences from a direction give its pth power zero. All projective directions give the Dickson product u^p w−u w^p up to nonzero scale, zero in the truncated ring, and further factors cannot restore it. This establishes every statement of the theorem.

**Exact witnesses past the threshold.** Use reps (1,j), j=0,...,p−1, then (0,1). At p=5,N=8 the vector (0,0,1,2,3,2) has neither condition but vanishes. At p=7,N=11 the vector (0,0,0,1,4,4,1,1) is another exact witness. Enumerated all multiplicities in the group ring by direct cyclic shift and subtraction, p=2,3,5,7, p<=N<=min(2p−2,p+4): 75,433 pools, counts reported above. No result is claimed for every p at p+3 or p+4. The sharp three-direction argument explains why a fixed diagonal/axis circuit cannot see the first genuine four-direction cancellation.

## Archive connections
- March [dihedral group-algebra determinant and Fibonacci resonance](https://github.com/eliottcassidy2000/math/commit/136932d530c2ed4f71373e92d296f221b77b9fcc): retain actual projective factor directions, not only a total multiplicity.
- August [THM-3028 three-slot resultant](https://github.com/eliottcassidy2000/math/commit/c5cd354fb2ce38481fccee85b0f68cf27c503132): elimination degree distinguishes two slots from three; the present three slots have an exact nonzero binomial witness, while four can cancel.
- December [one projective line repairs four-color deletion collisions](https://github.com/eliottcassidy2000/math/commit/fb30024f60221f7df119a52a6a5997788ba81e50): the full line is itself a complete vanishing certificate in the group algebra, quite different from a partial four-color rank profile.
- Peer [axis-plus-diagonal additive circuit fiber](https://github.com/eliottcassidy2000/math/commit/238af0b46217919b9d4158babfae52e19c7bcf8d), Slack 1797997728.315469: the three-direction count over F_p^2 has no extra vanishing below the degree ceiling, consistent with retaining actual integer multiplicity. It is not the same as unsigned subset-sum representability.

These are exact small-degree projective group-ring statements. No claim about the minimal number of arbitrary bases or modulus-six case.
