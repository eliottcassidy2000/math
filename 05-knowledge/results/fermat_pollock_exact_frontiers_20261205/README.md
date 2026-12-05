# Fermat circle cap and a longer exact Pollock interval

Both universal problems remain open. This note records exact finite and structural advances without treating excluded regions or local solvability as global proofs.

## Fermat: a uniform 100,000,000-step inward cap

Let M_n=2^(2^(n−1)), so F_n=M_n²+1. In a second positive representation write the larger coordinate M_n−u. Then the square required in the other coordinate is 2uM_n+1−u². Continuing the [previous circle cap](../fermat_circle_cap_20261203/README.md), **for every n≥9 no second point has 1≤u≤100,000,000**. This is a finite certificate uniform over infinitely many n. It does not assert a second point exists.

Use 31 primes. At each prime the sequence M_n is periodic from n=9 with period dividing 12, verified by M_9=M_21. For each possible offset residue record the 12-bit mask of phases for which the required expression is a square. Intersect the masks. The following replay checks primality by trial division, the period and every offset. Independently scanning beyond the claimed cap with this bank gives its first surviving local offset at 104255810, phase bit 3 (n≡0 mod 12); this is only a local survivor.

    const P=[3,7,11,13,31,5,41,29,37,73,109,113,313,337,433,449,521,577,
      1093,1153,1613,3457,4733,15361,5153,6337,13441,23041,26881,10753,11701];
    const T=P.map(p=>{
      for(let i=2;i*i<=p;i++)if(p%i===0)throw Error("not prime");
      let m=2;for(let i=1;i<9;i++)m=m*m%p;
      const start=m,A=new Uint16Array(p),sq=new Uint8Array(p);
      for(let r=0;r<p;r++)sq[r*r%p]=1;
      for(let j=0;j<12;j++){
        for(let r=0;r<p;r++){
          let v=(2*r*m+1-r*r)%p;if(v<0)v+=p;
          if(sq[v])A[r]|=1<<j;
        }
        m=m*m%p;
      }
      if(m!==start)throw Error("phase");
      return A;
    });
    for(let u=1;u<=100000000;u++){
      let m=4095;
      for(let i=0;i<P.length&&m;i++)m&=T[i][u%P[i]];
      if(m)throw Error("surviving offset "+u);
    }

Two structural limits on turning this into a proof:
- For any fixed finite prime bank choose u=8 times the product of its odd primes. Then 2uM_n+1−u² has a unit square root over every tested p-adic field for every n: it is 1 mod each odd p, and 1 mod 8. This u is in the real inward range for large n. Even unlimited power precision at a fixed set of primes cannot reject all offsets.
- No fixed rational function of finitely many fixed-depth earlier Fermat numbers can output a proper factor at infinitely many indices. For fixed r, set X_n=2^(2^(n−r)); all those inputs are polynomial in X_n, and F_n=X_n^(2^r)+1. Write the resulting rational function A/B in coprime integer polynomials. A nonzero integer Bézout combination forces B(X_n) to divide a fixed constant whenever the output is integral, so B must be constant for infinitely many integral outputs. Now divide X^(2^r)+1 by the rational polynomial output. Clear denominators in the quotient and remainder. A nonzero remainder of smaller degree cannot be divisible by the output at arbitrarily large X_n. Thus the output polynomial divides the irreducible cyclotomic polynomial over Q and is constant or proportional to it. Either case gives a fixed divisor of infinitely many pairwise coprime Fermat numbers if the factor is proper, a contradiction. Likewise any fixed polynomial gcd probe not divisible by the cyclotomic polynomial has gcd dividing a fixed resultant, and hits only finitely many indices.

Sources on status: [Crandall–Mayer–Papadopoulos](https://www.reed.edu/physics/faculty/crandall/papers/F24.pdf), [current small-index factoring and test table](https://64ordle.au/fermat/small/).

## Pollock: finite five-term coverage increases past 7×10^16

Use T(i)=i(i+1)(i+2)/6 and omit zero padding. An independent two-buffer bitset computation found **zero uncovered positions** for four rows (at least one row of index at most 128) in each 100,000,000-sized tile starting at 280000000000, 280100000000, 280200000000, 280300000000 and 280400000000. It builds the set of ordered triple-row sums T(i)+T(j)+T(k), i≤j≤k, in the tile plus a left overlap of T(128) rounded outward to a word boundary. Shift by T(0),…,T(128) and OR the bitsets. Coverage uses set bits only and no claim is made from unfilled positions. Reproduce with the [previous exact checker](../pollock_middle_axes_20261203/LOWER.md), invoking
    /tmp/pollock-middle-window tetra 280000000000 280499999999 128 100000000 2
in its directory after compiling as specified there.

Join the previous four-row interval [343868,280000000000] to the new tiles. With C=343867 and L=280499999999 the translation [T(i)+C+1,T(i)+L] costs at most five rows; consecutive intervals are gapless as long as i(i+1)/2≤L−C. The final index is 748998, yielding the inclusive five-row endpoint **70031624833082999**. Below C+1 use the inherited exhaustive five-row seed, as in the prior certificate.

## Exactly two rows already pass every congruence test

For the restricted tetrahedral polynomial g(x)=36x³−x, at every modulus and for every residue there are positive x,y with g(x)+g(y) congruent to that residue. For p≥5, write c=36^−1. Equal outputs at distinct x,y force x²+xy+y²=c. This nonsingular conic has p−χ_p(−3)≤p+1 points, as follows from completing the square and the standard quadratic character sum. If n_j counts size-j fibers of g, then 2n_2+6n_3≤p+1, while n_2≤2 since a two-point fiber contains a repeated root. Hence the image has p−n_2−2n_3≥(2p−3)/3 points, more than half at p≥7; at p=5 the image is {0,±1}, also more than half. Therefore the sum of two images is all of F_p. A critical x has g(X)−g(x)=36(X−x)²(X+2x); the other preimage −2x is noncritical. Both chosen preimages can thus be nonsingular. At 2 and 3 the map is already a permutation with unit derivative. Lift by Hensel and use CRT. Conversely one term misses ±2 mod 5, so two is the smallest uniform local budget for this restricted family. The number of positive integers ≤X obtained globally with two rows is O(X^(2/3)), so the congruence certificate is compatible with density zero.

## Another five-row construction ruled out

No finite menu of fixed positive rational ratios of the two symmetric pair centers covers positive density, even with a free positive singleton. For a fixed ratio a:b with coprime positive integers a,b, write integer centers m=au,n=bu. With Θ(t)=(t³−t)/6, each pair contributes 2Θ(m)+m x² or 2Θ(n)+n y². So the offsets contribute u(ax²+by²), where the offsets have size O(u) by positivity. If p∤2ab and (−ab|p)=−1, a positive represented value of ax²+by² cannot have v_p=1 (vanishing mod p forces p to divide both coordinates). Any finite set of these primes bounds its upper density by ∏(1−1/p+1/p²), by CRT; the sum of reciprocal primes in these nonempty fixed residue classes diverges. Thus there are o(u²) offset values up to O(u²). Summing over u=O(X^(1/3)) and a singleton index O(X^(1/3)) gives o(X). Half-integer centers are covered by doubling all centers and offsets; the same binary-form counting argument applies over the resulting integral sublattice. This restriction does not preclude bounded additive shifts, whose ratios vary with u.

The [five-row phase result](../pollock_five_dyadic_power_saving_20261205/README.md) adapts the existing 5/6+ε exceptional exponent to any fixed compatible dyadic phases while keeping the summands positive and distinct. It still leaves possible isolated exceptions at arbitrarily large heights.
