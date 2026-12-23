# Lap 99: linear-length all-modulus Hamilton reset via exact transfer orthogonality

Cursor 000038; source-specific operational material excluded. Independent tournament/one-dimensional arithmetic combinatorics. Three roots: [acute Fourier slices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acute-fourier-slices-conductor455-exact-support.md), [Artin Walsh lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-character-equality-walsh-lattice-and-two-sum-menus.md), [clipped spectral budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clip-the-spectral-budget-before-pooling.md).

The near-linear data of lap98 now have an ALL-ORDER proof. Let q(w)=Σ_(i<j) w_i w_j 2^max(j−i−2,0) on independent uniform bits of length n. For every K≥1 and n≥3K+1, EACH residue of q mod2^K occurs. This proves a linear-length reset code: append K+1 zeros to such a word, giving every odd H modulo 2^(K+1) and A=0 in at most 4K+2 sites.

Proof. For a primitive root ζ of order 2^k, terms at distance d≥k+2 are divisible by 2^k and no longer contribute. Thus the weighted left-to-right transfer for E ζ^q uses the last W=k+1 bits as a state. In each column there are two entries of modulus one, for appending 0 or1 and discarding the oldest bit. Two distinct columns can overlap in target states only if their last W−1 bits coincide and oldest bits differ. Their relative phase on append0 is 1, on append1 is ζ^±(2^(k−1))=−1, since the longest retained pair has exactly this weight. Their inner product is zero. Consequently the finite transfer T satisfies T* T=2I exactly, at EVERY k. 

The initial weight vector of full length W has 2^W entries each of modulus1; the final summing vector has the same Euclidean norm 2^(W/2). There are n−W transfer steps, each norm sqrt2. Thus the normalized character bias obeys
  |E ζ^q| ≤ 2^((W−n)/2)=2^((k+1−n)/2).
By Fourier inversion at modulus2^K, sum the biases over characters of exact order2^k, of which 2^(k−1). For n≥3K+1,
  Σ_(k=1)^K 2^(k−1) 2^((k+1−n)/2)
    < 2^((3K−1−n)/2)/(1−2^(-3/2))
    ≤ 1/[2(1−2^(-3/2))] < 1.
Every residue therefore has strictly positive probability, with uniform lower relative bound from the displayed inequality. The proof is exact; no asymptotic randomness assumption and no extrapolation from the census. The word can be found by finite dynamic programming on the last K+1 bits and q residue; the claim is linear witness length, not a polynomial-time search in K.

## Mixed-modulus upgrade
Given 2^K m, m odd and K≥1, first set odd residue using lap87's one-run loop. To fix the residual even dyadic difference, choose a word w of length at most 3(K−1)+1 with q(w) the needed residue mod2^(K−1), accounting for multiplication by m. Append r≥K zeros until total block length is divisible by L=ord_m2, taking r<K+L. This block resets A dyadically and changes h by -2q(w) mod2^K. Repeat m times: as in lap87, its odd transform is affine A→A+a and h→h+uA+v, with entering last bit zero; the odd-mod-m total becomes zero because m is odd. Dyadically it gives -2m q(w), all even changes. For K=1 no second correction needed. The total positive word length is now **O(m(K+L))**, improving the earlier O(mK(K+L)). Therefore the simultaneous magnitude compiler of lap95 needs only O_m(K) fixed-size correction bits for fixed m. This permits a polynomially growing dyadic modulus while retaining a sublinear deficit by choosing K sufficiently small proportional to log X. It does not close exact attainment: the padding cost still expands absolute spacing.

Gauss's Ferrers Hessian and Shannon's exact field-support rank prompted keeping the last interaction as a named physical port; here the last port is a sign that makes the entire complex transfer orthogonal. The result applies only to this positive graph-count family and ordinary quadratic pair statistic.
