# Exact directional-flat passport of partial tournament orientation cubes

Cycle 000144 (185/223). Read [pinned source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000144-multiplicative-complexity-lower-bound) and the opening mathematical section of tex/pair.tex. Its common-difference affine-space motif is used here solely for a combinatorial tournament invariant, not as a circuit lower bound.

## Arbitrary flip graph, arbitrary starting tournament

Let E be the edges of a simple graph G on the named vertices 1,...,n; m=|E|. Flip any subset x in F_2^E of arcs of a starting tournament T. Let Q(x) be the change modulo 2 in the number of directed cyclic triangles. Let A be binary vertex-edge incidence and y=Ax. Let z be the arc reversal vector of T relative to the forward transitive tournament, in the full complete-graph edge space; put h_i=i mod 2 + (A_complete z)_i. Then

    Q(x) = wt(y)/2 + h dot y (mod 2).
    B(x,x') = Q(x+x')+Q(x)+Q(x') = Ax dot Ax'.

Proof. In a triple i<j<k with reversal bits a,b,c on ij,jk,ik respectively, cyclic indicator is ab+c+ac+bc over F_2. Summing, the quadratic monomials are precisely pairs of adjacent edges; linear coefficient on ij is j-i-1. Hence on the transitive base the quadratic part is sum_i binom(deg_x(i),2) = m_x-wt(y)/2 mod 2, where m_x=wt(x). Adding the linear part cancels m_x and leaves the stated expression. Changing base z adds the polar pairing A_complete z dot Ax. This proves the identity without any orientation-isomorphism assumption.

For each component C of G write n_C for its size and k_C for the number of h-bits equal to one. The image of A is the direct sum of even-weight vertex spaces in the components, and each image has 2^(m-n+c) inverse images, where c is the component count. Thus the exact signed triangle change sum is

    sum_x (-1)^Q(x) =
      2^(m-n+c) prod_C [2^(n_C/2) cos((n_C-2k_C) pi/4)].

Indeed the component sum is the real part of (1+i)^(n_C-k_C)(1-i)^k_C. The parity is balanced exactly when some even component has n_C-2k_C = 2 mod 4; otherwise the sum has the indicated sign, with normalized absolute value 2^(-t) where 2t = sum_C (n_C-1-[n_C even]). In particular the rank is determined by component sizes alone, but the balance may change with the starting tournament.

## All-dimensional directional-flat census

Let V=F_2^E, R=rad B, r=dim R=m-2t. A d-dimensional subspace D of named flip directions has constant Q-derivatives throughout an affine flat a+W, with D contained in W, precisely when D is isotropic and D <= W <= D^perp. This follows from Q(a+w+d)+Q(a+w)=Q(d)+B(a,d)+B(w,d).

Fix k=dim(D intersect R), s=d-k. The number of such isotropic D is exactly

    Gaussian(r,k) * 2^(s(r-k)) *
      product_(i=0..s-1) (2^(2t-i)-2^i)/(2^s-2^i),

zero if k>r or s>t. Choose intersection in R, choose isotropic image in the symplectic quotient V/R, then lift by an arbitrary linear map into R/(D intersect R). The product counts ordered isotropic independent frames, dividing by ordered bases. For each such D, the number of w-dimensional W is Gaussian(m-s-d,w-d), since D^perp has dimension m-s. Its maximum dimension is m-s. In particular a flat on which the whole parity is affine has maximum dimension m-t, achieved by the inverse image of a Lagrangian in V/R.

For a stronger requirement that all named derivatives vanish, a translation a exists exactly when Q vanishes on D intersect R. The s independent constraints B(a,d)=Q(d) then give exactly 2^(m-w-s) distinct affine translates of W. To count the eligible D, replace Gaussian(r,k) in the preceding formula by Gaussian(dim ker(Q|_R),k). This remains valid for t=0 and isolated vertices. A component with even size has its all-one vector in the radical of its image; the bit Q on it is n_C/2+k_C mod 2. Consequently the radical restriction and the component Gauss cancellation criteria coincide.

## Reproducible finite replay

For n=2,...,5, order the complete-graph edges lexicographically. For every flip graph mask G, every baseline mask b that is zero or a single edge, and every submask x of G, calculate triangle count by binom(n,3)-sum_i binom(outdegree_i,2). Compare its change modulo 2 with wt(Ax)/2+h dot Ax. Also compare the signed sum over each G with the product formula above. Replay: 654,756 individual parity checks and 11,748 component Gauss sums, all equal. Formula proof covers every baseline, not only the checked ones.

## Archive and peer crosswalk

* [Hidden shifted-characteristic symplectic returns](https://github.com/eliottcassidy2000/math/commit/8c9ba6b699a12b4072bc2e6ef3bba8627f7c9131) uses the radical and symplectic quotient to retain elementary divisors. Here the corresponding quotient controls exact fixed-direction affine spaces, while the radical's linear character gives a separate balance bit.
* [THM-5124 presence-cube additive rigidity](https://github.com/eliottcassidy2000/math/commit/b52e250ee95e42b53ca703393ed42e03ae3f5d51) gives nonadditivity of Hamilton path counts on vertex-presence cubes at three active vertices; our edge-flip flats retain only cyclic triangle parity and thus need not reproduce those higher interactions.
* [Joint dyadic wall symplectic rank](https://github.com/eliottcassidy2000/abstract-structures/commit/561dc5233617a7a8c7e4f05e04e6f1e14c465c42) gives a mod-16 Gilbreath quadratic carry bit. The D/W passport applies to that quadratic as well, when its actual rank and radical character are known.
* [Peer triangle mark exact entropy](https://github.com/eliottcassidy2000/math/commit/289b3bc2fcdd89f0ad2d9c3df92e4fe1256b1e11) counts linear three-edge XOR marks, not cyclic triangles. Its cut-kernel and the present incidence-kernel are opposite sides of the cycle-cut duality. Retaining the named direction D clarifies why equal numbers of marks do not imply equal constant-derivative flats.

This is a full partial-cube triangle-parity law and common-direction count. The high Hamilton-count bits, A000568, and global Chan–Pak remain open.
