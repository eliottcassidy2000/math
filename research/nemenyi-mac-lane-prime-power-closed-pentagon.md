# Neményi's two transports at every prime power: coherence, closure, and the 3/5 split

Start from the archived [actual Airy field and pentagon](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) and its [divided pressure slope at five](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/CLOSURE_AND_ASSOCIATORS.md). In the fixed isothermal chart with (Z')²=z, use the Airy stress with q=z(c+dy), p=p0+dxy, c>|d|. Unit steps on y=1 still give the companion A(2); sampling the normalized deviator at m equally spaced unit-circle angles gives A(2cos(2π/m)). The result below extends the arithmetic closure comparison without asserting that the real sample directions deform one into another.

## Full prime-power closure

Let m=p^s, p odd, r=(m-1)/2, and define the monic F_m by
`F_m(u+u^(-1)) = sum_(j=-r)^r u^j.`
Put B_m=Z_p[X]/((X-2)F_m(X)), R_k=B_m/p^k and A(X)=[[X,-1],[1,0]]. Then F_m(2)=m and
`A^m = I+F_m J,  J=[[1,-1],[1,-1]];`
`F_m g=F_m g(2)` in B_m.
For the matrix identity, F_m has the r distinct roots 2cos(2πj/m), 1<=j<=r, and at each root A^m=I. Divide entrywise by F_m, then evaluate the remaining coefficients at X=2, where A(2)^m-I=mJ. This gives the asserted exact identity without any spectral branch splitting.

Write d=(u_1-u_0)(2) for the pressure-slope reading of a marked initial value in R_k². The state closes in the glued ring iff d=0 mod p^k. It closes on both separate factors iff d=0 mod p^max(0,k-s): the polygon factor always closes at length m, while the translation factor sees only p^s d. So separate-factor closure overcounts the actual closed states by **p^min(s,k)**, and the missing divided slope is exactly d/p^max(0,k-s) modulo p^min(s,k) on those states. These are counts on the same glued initial module, not independently chosen initial states. The real origin of the marked variable is the pressure slope of the Airy field.

The same ratio appears in the operator period. In R_k, A has order p^(s+k), since (A^m)^b=I+bF_m J and F_m is primitive. On the separate factors the pair has order p^max(s,k). For the polygon factor, mod p the polynomial is (X-2)^r because the Laurent sum is u^(-r)(u-1)^(m-1); also (A-I)²=(X-2)A, so the nilpotence index of A-I is m-1. This forces order p^s already mod p, while A^m=I at every depth. The translation factor has order p^k directly.

## A literal 3-to-5 threshold in compressed associativity

Choose four positive consecutive block lengths summing to m. Regard their transfers as graph spans retaining both adjacent sample values. Mac Lane's pentagon is always coherent: all five bracketings are canonically the same ordered marked record, exactly as in the earlier archive. A different demand is to make **all five parenthesizations regular after eliminating a block from its endpoint values**.

The Dirichlet eliminator of length ell is C_ell(X)=U_(ell-1)(X/2), with C_ell(2)=ell. It is a unit in R_k iff p does not divide ell, since B_m mod p has the single scalar point X=2. Across the five parenthesizations, every proper consecutive interval of the four blocks occurs as a leaf or intermediate block. Thus all those eliminations are regular exactly when the three interior cumulative positions are distinct nonzero residues mod p (the start and end both have residue zero). This is possible iff **p>=5**; for p>=5 the block lengths (1,1,1,m-3) do it. The final length m is always singular in this compressed sense.

At p=3 and m>=9, the best a compression can do is three regular bracketings out of five. Each individual block must first have nonzero length mod 3; summing to zero forces two residues +1 and two residues -1. Every length-three sum then passes, but a length-two sum passes exactly for equal signs. Thus ++-- (or its reversal) has three surviving bracketings, +--+ has two, and +-+- has none, together with their sign reversals. The first case is physically realizable with lengths (1,1,2,m-4). In all cases retaining the adjacent-value state restores the full pentagon. Neither the pressure-slope obstruction nor the failure of endpoint elimination is a failure of Mac Lane's coherence identity, and no absolute shtuka is claimed.
