# Truth-table rigidity and an exact Collatz coding obstruction

Source: [TT_RIGIDITY.md](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md), especially the mask and translated-list sections. This note uses the interpretation of its finite oracle reads, not its rigidity theorem as a Collatz hypothesis.

Let T be the shortcut Collatz map on Z_2: T(x)=x/2 on even x and (3x+1)/2 on odd x. Write Q(x)_j=T^j(x) mod 2. Q is a truth-table equivalence of binary sequences, not just a homeomorphism. The first n parity bits are determined by x mod 2^n. Conversely a parity word of length n determines that residue uniquely: its cylinder has one residue r mod 2^n, on which T^n(r+2^n t)=T^n(r)+3^k t for k odd steps, so either next parity digit selects exactly one of two refinements. Both prefix conversions are finite oracle algorithms total on every oracle.

## A mask that keeps the degree and changes the drift

For every truth-table degree a, every finite parity prefix w and every *computable* density rho in [0,1], there exists a seed x of degree a with that prefix and with limiting odd frequency rho. Given a real A of degree a, start the parity tape with w; after w put A(i) on computable square-numbered sites and fill the remaining sites from a fixed computable tape of density rho. The density is unchanged by overwriting O(sqrt n) positions, while both projection to the marked sites and the encoding are truth-table reductions. Apply Q inverse. For rational rho, a filler is given by floor((j+1)rho)-floor(j rho); for arbitrary computable rho one can use rational approximations within 1/j to form a sequence of bounded rounding errors, or concatenate increasingly long blocks with balanced rational approximants. Already rho=0 and rho=1 give opposite signs for the exponential rate of the slope 3^(odd count)/2^n. Using alternating dominant all-zero and all-one blocks, with the same marked sites, gives liminf 0 and limsup 1 in the *same* degree and prefix. These are 2-adic seeds, not claimed positive integral counterexamples.

Thus even perfectly rigid degree information cannot select the contracting side of a Collatz parity cylinder: all degrees occur on both sides. In particular every 2-adic orbit step preserves its truth-table degree (one deleted digit can be restored as a finite constant). No ordered orbit or scale information can be read from that degree alone.

## Replace a generic winner by an exact positive-integer descent certificate

A positive integer seed is exactly a parity tape whose canonical residue representatives r_n in [0,2^n) stabilize to a positive value. This is the extra marked register missing from the degree. For a prefix w of length n, let k be its number of ones and compute B_w by (P,B)=(1,0), updating at bit e in position i by (P,B)→(3^eP,3^eB+e·2^i). Then T^n(x)=(3^k x+B_w)/2^n. The exact first-drop test is

    (2^n−3^k) x > B_w,

provided it failed on all earlier prefixes. On the positive integers in the cylinder this is either empty (nonpositive coefficient) or a strict terminal interval with explicitly computed smallest eligible lift. For a stabilized register, the same x is used in every test, so a successful later read does not erase where the first hit occurred.

Every finite cylinder contains arbitrarily large positive integer seeds. But the stabilized addresses are countable, hence meager in the binary tape topology. A generic-list or Baire-measurable selector alone does not certify them; it would require another argument coupling the marked stabilized residue to the prefix inequality. This explains what the truth-table mask can preserve and what has to be added for the Collatz proof. It neither relates the existence of automorphism-tower loops to Collatz nor assumes such an equivalence.
