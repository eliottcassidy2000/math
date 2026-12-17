# The repeated quota rectangle has an exact signed-slope sieve before 2P

[Euler's strengthened prime fence](https://github.com/eliottcassidy2000/math/blob/dedd216775c2209df4d567c742abf09a7e251570/research/gilbreath-quota-rectangular-prime-fence.md) retains all positions of the literal repeated e-gap quota collar, not just its repeat endpoints. Here is an exact missing-residue formula outside that fence, for e>=2 and odd testing primes P<p<2P. It is a modular admissibility result, not a consecutive-prime construction. Write a for the low half-gap, d=ea+b for the repeat increment in half-offset units, and take the origin at the start of the trailing eQ low half-gaps.

Put s=p−P. First suppose a,d are both units modulo p, and let w be the signed representative of a/d in (−p/2,p/2). Use units of d in the half-offset coordinate. If (e−1)|w|>s−1, **there are no missing residues**. Otherwise the exact missing set is:

    w>0: start with [1+(e−1)w, s]
    w<0: start with [1, s+(e−1)w], then delete its right endpoint
    either sign: delete (s−1+ew) mod p and {iw mod p : 0<=i<=eQ}.

Empty intervals contribute nothing. Missing residue z means the trailing initial prime must have residue −2dz modulo p. Thus for fixed unit a the signed-slope formula gives exactly which nonzero d are admissible and exactly how many starting residues each permits. At d=0, all offsets lie on the trailing progression and there are max(p−eQ−1,0) allowed starts. At a=0 and d nonzero, there are max(p−P−2,0) allowed starts; if both vanish there are p−1. For example, conditional on any fixed unit a, summing the missing-set sizes over w and adding the d=0 count gives the exact joint number of high increments and allowed starts. This count factors over tested primes by CRT when the a residues are fixed.

## Proof

The interval of repeat starts has complement I={1,...,s}. A residue z is absent from the rectangle exactly when z,z−w,...,z−(e−1)w lie in I modulo p. Since 2s<p, their representatives in I differ at each step by exactly −w as ordinary integers, not by a larger congruent step. Hence the displayed intervals are necessary and sufficient for avoiding the rectangle.

The ordinary points of the marked partial first row have normalized residues s+iw for 1<=i<=e−1. If w>0 these lie strictly above s with no wrap: the rectangle condition gives (e−1)w<=s−1. If w<0 they meet the remaining interval only at its right endpoint. The exceptional point is s−1+ew modulo p. Finally the whole trailing low run is the listed set of multiples of w. These four pieces are the complete chart from the source's signed physical inversion. For d=0 and e>=2, the exceptional first point contributes ea, already in the trailing low run. For a=0 and d nonzero, the rectangle and first row collapse to exactly P+2 successive multiples of d; the trailing run adds only zero.

## First prime above the fence: a single antiparallel phase

For e+1<=s<=2e−2 only w=±1 are possible. The positive sign fills the whole remaining interval from the trailing run, since eQ>=s. Thus the only possible unit phase is d=−a, i.e. b=−(e+1)a modulo p. For odd p the parameter s is even because P is odd; the first possible new prime in this interval is p=P+e+2 (when e>=4). At s=e+2 the sole possible missing normalized residue is 2: the partial row deletes 3 and the exceptional initial point deletes 1. The tail deletes 2 iff p<=eQ+2. Therefore if p=P+e+2>eQ+2 is prime, the only permitted nonzero-increment phase for unit a is d=−a and the trailing initial prime has the single residue 4a modulo p.

For Q=16,m=4, one has e=4,P=65 and p=71. For each unit a, the d=0 phase admits six starts and the d=−a phase admits one, giving seven joint choices. The latter is a genuine modular survivor; it does not imply this literal prime collar occurs.

Independent residue replay compared the formula with explicit enumeration of all four chart pieces for 39,258 unit cases from Q=4,8,16, all eligible m and all odd testing primes P<p<2P. The narrow-strip classification is not claimed beyond its stated range; the signed-interval formula is valid on the entire P<p<2P range.

**Concurrent results.** [Weil's zero/unit classification](https://github.com/eliottcassidy2000/math/blob/16e088af9e13cd263cd138ab7e804635530d590f/research/gilbreath-quota-two-primorial-fences-sharp-zero-patterns.md) gives sharp existence thresholds for the modular types. [Ramanujan's narrow-strip phase theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/9ef2fe2d78bb34b62e1a0deb196a98e96ccf016f/research/ramanujan-gilbreath-quota-rectangle-exact-post-fence-phases.md) independently gets the antiparallel phase and width-71 example. The formula above covers every signed slope for P<p<2P and returns all missing start residues, including outside that narrow strip.
