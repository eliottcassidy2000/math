# Exact Christoffel/Ferrers carry envelope for Collatz first coefficient crossing (175)

Manifest only: 000175-res-parity-interpolation, tree 87a84788e581658a7fcae141f436e788fac08141. Independent Collatz number theory, returning to Eliott's modular table and first-hit geometry. Let T(x)=x/2 for x even and (3x+1)/2 for x odd. This theorem is about the first coefficient crossing; actual positive integer convergence remains open.

For a prefix parity word with h odd steps among L total steps,
   T^L(x) = (3^h x+C)/2^L,
   C=sum_(j=1)^h 2^(t_j) 3^(h-j),
where t_j is the zero-based address of the jth odd step. Call the word a first coefficient crossing if 3^(#odds prefix)>=2^(prefix length) at every proper prefix, but 3^h<2^L at its end. Let alpha=log_2 3. For h>=1 necessarily L=floor(h alpha)+1, since the final step is even and the previous slope still >=1.

## Exact extrema; sharp marked staircase
Before the jth odd step there have been j-1 odd steps, so the no-earlier-crossing condition gives t_j<=floor((j-1)alpha). Since t_j>=j-1 always, the positive independent terms in C give the sharp bounds
   C_min=3^h-2^h,
   C_max=sum_(j=1)^h 2^floor((j-1)alpha) 3^(h-j).
Both attained uniquely: minimum by all odds first followed by enough evens; maximum by odd addresses t_j=floor((j-1)alpha), a mechanical Christoffel boundary (truncated at the last even step). These words really are first-crossing words: until the next odd address, every prefix length is <=floor(number_of_odds*alpha), and the final even step gives the first strict negative logarithmic height. This establishes global sharpness over the full first-crossing family, not just a particular continued fraction chart.

The descent threshold for a given word is x>C/(2^L-3^h). Thus the entire family at odd count h has a sharp FORMAL common sufficient threshold B_h=C_max/(2^L-3^h). It does not assert that the extremizing rational threshold is attained by a positive integer in the corresponding parity class.

## Exact rotation law and threshold tail
Normalize:
  C_max/3^h=(1/3) sum_(i=0)^(h-1) 2^-{i alpha}.
By irrationality of alpha and ordinary equidistribution, this is asymptotic to h/(6 log 2). Hence
    B_h/h = [1/(6 log 2)+o(1)]/[2^(1-{h alpha})-1].
The empirical distribution for h<=H converges at every continuity point to the law of c/(2^U-1) with c=1/(6 log 2), U uniform on (0,1). Indeed the numerator converges to c, the irrational phase is equidistributed, and one can discard the arbitrarily small phase interval near its singular endpoint before taking limits. For y>=c the limiting tail is exactly log_2(1+c/y), and for y<c it is one. This is a Pareto-index-one threshold law: typical formal descent costs O(h), exceptional near-resonance rungs carry a heavy tail, despite the local staircase being completely deterministic. It is the Collatz analogue of the earlier annealed Smith renewal-tail distinction.

A lower bound from linear forms in the fixed logarithms log2,log3 (e.g. [Matveev's theorem](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf)) gives effective constants c0,K>0 with 0<L log2-h log3 >= c0 h^-K for h>=2. Thus B_h=O(h^(K+1)), so at large h a start x exponential in h is safely above the worst formal threshold whenever its coefficient crossing occurs. This still leaves the problem of forcing a crossing at all.

## Exact modular distinction
A parity word specifies one residue r modulo 2^L, obtained as r=-C(3^h)^(-1) mod 2^L. The actual failure of descent at that first coefficient crossing can occur only for members of that residue class <= its threshold, not for every small integer below the threshold. I replayed the unique maximizer for h=1,...,512, computing floors using the binary lengths of integer powers of 3 and all residues/thresholds by integer arithmetic. Only h=1,r=1 lies below its threshold; all h>=2 in that finite test have r>B_h. First values (h,r,floor B_h): (1,1,1),(2,3,0),(3,11,4),(4,59,1),(5,123,24),(6,507,3),(7,1019,1),(8,3067,8),(9,7163,3),(10,56315,22). This is NOT an exclusion of other parity words or of unbounded h.

Roots: [Collatz weighted Ferrers carry descent certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [centered splice with Ferrers table overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md), [entropy threshold lattice phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md). Peer long-ascent signed multiplication pages distinguish a marked first crossing from a later meeting; here the sharp mechanical wall optimizes C and exposes precisely the rare scalar 2/3 resonance, without dismissing modular admissibility.
