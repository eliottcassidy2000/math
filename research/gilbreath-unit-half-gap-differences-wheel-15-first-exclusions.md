# Gilbreath's exact height-one branch: the first wheel-15 exclusions

This strengthens only the **|difference of consecutive half-gaps| = 1** branch of the [mod-3 shared-residue filter](https://github.com/eliottcassidy2000/math/blob/88bbd44816142783dec84ee5ac8497b85e9a77bf/research/witt-filtered-rails-and-gilbreath-shared-residue-guards.md). The branch matters because it is a sufficient lift of every nonmonochromatic-triple residue word in the weaker wheel. It is not the whole branch whose difference is merely a fixed nonzero residue, and the result does not settle the prime-wall conjecture.

Let x_i be increasing odd integers, all coprime to 15 (for example a band of actual consecutive primes above 5), with |x_{i+2}−2x_{i+1}+x_i|=2 throughout. A proposed residue word w_i∈{1,2} mod 3 has no monochromatic triple, and then specifies a unique signed second difference δ_i=±2: choose the sign for which δ_i≡w_{i+2}+w_{i+1}+w_i mod 3. Let c_0=c_1=0 and c_{i+2}=2c_{i+1}−c_i+δ_i. All possible lifts have shape x_i=x_0+2i g_0+c_i. At 5, **one common starting gap and one common starting point** must avoid divisibility in all columns:

    w lifts iff for some g mod 5,
      {2i g+c_i mod 5 : all i in the word} is not all F_5.

Necessity is immediate. Conversely choose x_0 mod 5 missing the negatives of the displayed set, choose g_0≡g mod 5, prescribe their mod-3 residues from the first two letters, and take the positive CRT representatives arbitrarily large, with x_0 odd. This produces a strictly increasing odd integer tape, coprime to 15, with the exact signed differences; no primality claim is used.

The first exclusions have exactly **12 letters**. They are the orbit of **121212122112** under reversal and swapping 1 and 2. The c_i mod 5 for this representative are 003311441022; each of the five possible g fills all five residues. At every shorter length every mod-3 word with no monochromatic triple lifts. At length 12 there are 466 words with no monochromatic triple, of which 462 lift. This checks a joint affine mark, not a separate choice of starting gap per column.

A complete finite replay (the loop never needs more than 4096 words at one length):

    from itertools import product
    for n in range(3,13):
        bad = []
        for w in product((1,2), repeat=n):
            if any(w[i]==w[i+1]==w[i+2] for i in range(n-2)): continue
            c = [0,0]
            for i in range(n-2):
                d = 2 if sum(w[i:i+3])%3==2 else -2
                c.append(2*c[-1]-c[-2]+d)
            if all(len({(2*i*g+v)%5 for i,v in enumerate(c)})==5 for g in range(5)):
                bad.append(''.join(map(str,w)))
        assert len(bad)==(4 if n==12 else 0)

There is also an exact relaxed entropy comparison. Let U={1,2,4,7,8,11,13,14} modulo 15. On its 64 ordered pairs put arcs (a,b)→(b,2b−a±2) when the result lies in U. This is exactly the lifted residue language; every walk lifts to an increasing integer tape by increasing its initial gap by a common multiple of 15. Projection to the mod-3 word has at most 16 witnesses: the first two mod-5 residues specify everything else because all signs are forced. Thus the exponential growth rate of surviving words equals the spectral radius of this adjacency matrix. Its strong components have sizes 50,4 and ten singletons. The radius is between **1.40826 and 1.40827**, down from the golden ratio on wheel 3 alone. Exact integer check: take v=A^500·1 and verify 100000(Av)_i ≤ 140827 v_i, with zero coordinates corresponding to vertices from which no long walk starts. For the lower check restrict to the 50-state component and verify 100000(Av)_i ≥ 140826 v_i with v positive. Both comparisons were replayed with integer vector arithmetic. Components outside the 50-state component cannot change the lower estimate.

On actual consecutive primes from 7 to two million the longest checked run has eight |half-gap differences| equal to 1, starting at 55793. That is only a finite benchmark. The exact result above excludes a family of possible tapes, not all sufficiently long tapes. Allowing |half-gap difference|=1 or 2 (instead of exactly 1) introduces a second signed lift per residue difference and requires a new pruning test.
