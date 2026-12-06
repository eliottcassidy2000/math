# Midpoint Green geometry: logarithmic prime streams, eight quadratic sheets, and metagraph return

## 1. Turn the pair kernel into an equation

Put k=1/2. For real u use the unit vector
    h_u(t)=1_(t≥u) exp(−k(t−u)).
Then ⟨h_u,h_v⟩=exp(−|u−v|/2); on u=d log p this is the supplied (min(p,q)/max(p,q))^(d/2) kernel. Any given stream family with the same Gram admits this as an isometric model of its span. This does NOT identify its original coefficient basis with point samples in t. In particular taking every 27th coefficient is a projection in that original basis; it is not replacing a point u by u/27 in this model.

If mu=sum_i a_i delta_(u_i), then g=sum_i a_i h_(u_i) solves (partial_t+k)g=mu with zero incoming signal. Its L² norm is exactly the signed pair energy:
    ||g||²= sum_(i,j) a_i conj(a_j) exp(−|u_i−u_j|/2).
On the full line the pair kernel is also the Green function of −partial²+k², with a derivative jump of −1 at its source. These two elementary equations specify what the geometry can solve. The distance here is logarithmic: a fixed difference in u is a ratio, not a fixed difference of primes. Compare the [previous two-phase Gram](../zeta_second_harmonic_tournament_moment_20261206/README.md), which measured angles and has rank two, rather than this Green kernel.

**Absolute energy is a block-mass problem.** For nonnegative a_i set m_j=sum_(u_i in [j,j+1)) a_i. The full positive energy is comparable to sum_j m_j², with absolute constants. The lower bound is exp(−1/2) times that sum (keep only pairs in the same block). For the upper bound use exp(−max(|j−l|−1,0)/2) for every pair from blocks j,l, and apply 2m_j m_l≤m_j²+m_l²; the resulting row sum is bounded. The same criterion applies to the *absolute* pair sum for signed weights by replacing a_i with |a_i|; it need not decide the energy of the signed sum.

For example, for first-prime weights a_p=p^(−sigma)(log p)^beta and fixed d>0, the prime number theorem gives
    m_j asymptotic up to constants to exp((1−sigma)j/d) j^(beta−1).
Thus the unprojected absolute energy is finite exactly if sigma>1, or sigma=1 and beta<1/2. Multiplication of every stream by a uniform factor 1/sqrt(27) cannot change any convergence threshold. Real 27th-coefficient thinning is subtler: individual norms are only the diagonals of its Gram matrix. A fraction of the original diagonal does not determine the projected pair terms. If those diagonals already diverge, the absolute projected energy diverges too; in other cases one needs the projected cross kernel or a cancellation theorem. The supplied 1/27 individual asymptotic is not used as a uniform lower bound on all the pair terms.

**A signed correction that really works for a specific zeta normalization.** For d>0 fixed take
    mu = sum_p (log p)/p delta_(d log p) − (1/d) 1_(t≥0) dt .
Then the zero-incoming solution of g'+g/2=mu is in L², unconditionally. For x=exp(t/d) and a=d/2, it is exactly
    g(t)=x^(−a) integral_[1,x] y^(a−1) d(theta(y)−y+1),
where theta(y)=sum_(p≤y) log p. Use the classical [first Chebyshev bound](https://arxiv.org/abs/2211.00840) theta(y)−y=O(y exp(−c sqrt(log y))). Partial integration bounds the endpoint by O(exp(−c sqrt(log x))); the integral has the same type of bound with a possibly smaller c after splitting at sqrt(x). Hence g(t)=O(exp(−c_d sqrt(t))) at large t. Truncating the centered source at time T yields the same g before T and a pure exponential tail from g(T), so the finite-window outputs converge in L². The discrete source alone would tend to 2/d and would not be in L². This is a literal cancellation of the mean density, not a rescue by thinning, a claim about every prime weight, or RH.

## 2. Put a point on every line without losing the line

Start with the chosen blue/black metagraph slice. Give each actual line e a positive length l_e in a specified logarithmic scale and a transport U_e in an orthogonal representation of the recorded port marks. Blue and black remain tags; assigning either color a transport must be justified or labeled an experiment. Use named flags so distinct parallel lines and loops are not silently identified. The simple-edge formulas below also apply to the underlying incidence construction with parallel contacts added rather than overwritten.

Along an edge solve −f''+k² f=0, using the edge gauge in which the two endpoint vectors are x and y transported to that gauge. The unique solution and its energy are
    f(s)=(sinh(k(l−s)) x+sinh(ks) y)/sinh(kl),
    integral_0^l (||f'||²+k²||f||²)
        = a_l(||x||²+||y||²)−2 b_l ⟨x,y⟩,
    a_l=k coth(kl), b_l=k csch(kl).
This is the massive [Dirichlet-to-Neumann graph operation](https://arxiv.org/abs/1907.03035). All retained variables are real, with gauge changes orthogonal. Edge energies and harmless positive pinning at isolated vertices give a positive definite precision matrix. Solving Qx=f for injected sources is then a well-defined inverse problem. The actual midpoint readout on a line is
    f(l/2)=(x+y)/(2 cosh(kl/2)).
In particular the midpoint is not in general the arithmetic mean. Its attenuation records length.

Subdivide every line at its midpoint. Original vertices no longer touch each other, nor do midpoints initially touch each other. In the resulting precision write Q=[[D_V,B],[B^T,D_M]], with the diagonal blocks diagonal on vertex/edge slots (scalar multiples of I in each vector block). Eliminating original vertices yields an **exact weighted line graph**:
    Q_M = D_M−B^T D_V^(-1)B.
Two distinct midpoints in a simple slice have a nonzero link exactly when their original lines meet, and the link is the product of their two half-edge contacts at that vertex, times the inverse local diagonal. If parallel edges share two endpoints their two contributions add and can cancel; mark both incidences if both must be recovered. If instead we condition on the original vertex states, midpoint noises are independent. Thus “near midpoint” means either conditional independence or a mediated relation, not an unspecified closeness.

For scalar signs, after dividing by the positive strengths, the signs of successive midpoint couplings around a cycle multiply to the original cycle holonomy (use minus the off-diagonal precision). For orthogonal matrices the ordered normalized blocks compose to that holonomy up to a change of frame. Forgetting the endpoint incidences or keeping only magnitudes can hide this return.

**A solved inverse test on a native outline.** The [two blue triangles sharing the 29–29 edge](../metagraph_interacting_blocks_20261129/TRIADS.md) supply two length-two routes between the same owners. Use just those two routes for the test, retaining the actual lines but assigning equal lengths l and scalar marks as explicit experimental data. Eliminating the internal vertices yields a cross-endpoint precision
    −b_(2l)·(s_1+s_2),
where s_i is the product of signs along route i. Equal route signs give a coupling of magnitude 2b_(2l); opposite route signs give exactly zero, hence zero endpoint response to a source at the other endpoint on that two-terminal network. The marked midpoints still detect the loop sign. Restoring the shared chord adds its own coupling separately. This is not a claim that the actual blue lines carry those signs by default, or that path-count offsets vanish. It is a concrete comparison showing which additional return must be recorded.

Why not just put exp(−shortest path/2) on an arbitrary graph? On K_(2,3) with all edges of length l, put r=exp(−l/2). The compression to the constant directions on the two shores has diagonal entries 1+r² and 1+2r², and cross entry sqrt(6)r. Its determinant is (1−r²)(1−2r²), negative if l<log 2. The naive shortest-path matrix can fail to be a Gram at all. Green gluing keeps positivity instead of merely choosing the shortest route. This extends a one-dimensional Riemannian length to a metric graph with explicit junction conditions, not a claim that the zeta zero space is a smooth manifold.

## 3. The arithmetic signs, the golden quintic, and the octant

The three square classes −1,5,−7 are independent over Q. They give the eight quadratic sheets of Q(i,sqrt(5),sqrt(−7)); the characters on unramified primes are respectively the mod-4 sign, the quadratic character mod 5, and (p/7) by reciprocity. CRT gives exactly six unit residues modulo 140 per sign triple. These are three commuting sign flips, an abelian C2³. It is reasonable to use them as three experimentally declared signed channels on the metric graph; it is not reasonable to read them off blue or black without a port construction.

The [golden quintic](../golden_quintic_recursive_colors_20261203/QUINTIC.md) has affine F20 action on five labels; sqrt(5) is its unique quadratic subfield. On the four multiplier values its quadratic character forgets half the multipliers, and it forgets the translation completely. The splitting field only ramifies at 5 (its generating polynomial has discriminant 5^7). Adjoin i and sqrt(−7). Their biquadratic field has no common nontrivial subfield with this splitting field, since every nontrivial subfield there ramifies at 2 or 7. The actual group is therefore F20×C2² of order 80, with abelianization C2³. Each sign tuple admits ten full group moves. Using permutation matrices on the five golden labels and keeping the two additional signs gives explicit orthogonal transports; the midpoint network can distinguish order-sensitive products that the eight sign colors cannot.

The half-log is literally an eightfold sector in a different sense. For L=log x,
    integral_0^(L/2) u du=L²/8
is one fundamental wedge of the square [−L/2,L/2]². The constraints are two sign choices and one ordering of two coordinates. The operations are square symmetries D4, nonabelian and not the arithmetic C2³. This is the precise geometric reading of the leading integral from [the Schoenfeld analysis](../schoenfeld_level11_torsion_flags_20261129/README.md); it does not impose eightfold orbits on zeros. The useful commonality is a shared size before one asks which local moves and ordered compositions survive.

**What to try next on the tournament proof bank.** Store separate midpoint tags for the marked external-response profile and the absolute count shift, rather than fitting transport from H. Select two routes with a matched boundary, compute the actual ordered port products, and ask whether the first disagreeing loop term can be converted into a physical shift without altering the continuation data. The Gaussian equation can certify a cancellation in the transport model; the actual tournament counts and edges must independently certify a legal move. Likewise the centered prime example proves a genuine signed cancellation for its stated weights, but projects none of that arithmetic onto an unverified 27-view.

Replay: node replay.js checks the metric edge elimination, the signed midpoint cycle, the diamond comparison, the K_(2,3) negative test, and all eight CRT sheets.
