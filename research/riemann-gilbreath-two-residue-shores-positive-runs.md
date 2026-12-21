# Two residue shores give conditional literal Gilbreath runs of any length

**Conditional on Dickson's prime-tuple conjecture.** For every integer d≥1 and L≥1, there is a consecutive prime block whose second absolute-difference row consists of L copies of 2d. Equivalently, the second row in half-gap units consists of L copies of d. Thus no absolute bound on bulk runs of positive multiples of a fixed modulus could hold under Dickson. This does not address the leading edge starting at the prime 2, and it is not a proof of an unconditional unbounded positive run.

This complements the earlier [homogeneous chord census and unconditional divisibility observation](https://github.com/eliottcassidy2000/math/blob/bf21f1205db328821d1fa92fcd7fc290d07570dd/research/littlewood-gilbreath-homogeneous-chord-runs-and-positive-moduli.md): one residue class lets all descendants retain divisibility, but allows zero. Two residue classes yield exact positive height after the second difference.

## Prime placement

Take L+2 bits b_0,…,b_{L+1} from the periodic word 0011. Let M>d be a multiple of every prime at most L+2. Set a_i=2Mi+2d b_i. They are strictly increasing. At each prime up to L+2 the offsets occupy at most two residues, and at 2 only one. At a prime larger than L+2 there are fewer offsets than residues. This is the entire admissibility argument.

For each missing integer h in the closed interval [a_0,a_{L+1}], select a distinct prime q_h>a_{L+1}−a_0 and q_h>L+2. Force the common translation to be −h modulo q_h. No retained offset has that residue because the diameter is smaller than q_h. For each prime at most L+2 choose a safe translation residue as well. CRT gives a progression of translations. The retained linear forms on this progression remain admissible: primes dividing the step have safe residues, every other prime is larger than the number of forms. By Dickson there are infinitely many such translations making all retained sites prime. Once the translation is large enough, every missing site is strictly bigger than its assigned prime divisor and therefore composite.

The signed bit differences b_{i+1}−b_i repeat 0,1,0,−1. The first half-gaps are M plus d times that word. The second row takes d times the absolute difference of adjacent signed symbols, which is identically d. The large common height disappears exactly, rather than by scaling a preexisting stencil.

## Which binary second rows can these two shores give?

Replace the periodic bits by any binary tape. In units of d the second row is the word |δ_{i+1}−δ_i|, where δ_i=b_{i+1}−b_i. The word is binary exactly when there are no adjacent nonzero δ values: such values, if adjacent, necessarily have opposite sign and produce 2. A binary pattern w arises if and only if **each run of ones between two zeros has even length**. Initial and terminal runs can have either parity.

Indeed, a zero in w forces both incident δ to vanish. Each one toggles the zero/nonzero status. Thus each interior run joins zero to zero and has even length. Conversely this condition permits a sequence of zero/nonzero statuses; alternate the signs of its nonzeros in chronological order. Their cumulative sum, starting at a suitable bit, remains in {0,1}. This constructs the required b. The same prime-placement proof therefore realizes every such stencil without changing its absolute scale, conditional on Dickson.

The useful contrast with the crown is that the two-shore construction controls the parity and the exact height of a whole local output row, but does not pin any existing roots. It produces bulk windows, not a mechanism that transports one of them to the leading wall.

## Every even depth, and arbitrary duplicated binary words

The same two residue shores work at every even depth 2+2r. In fact, prescribe any finite binary word v and duplicate each letter. Choose a finite binary r-th forward-XOR antiderivative a of v: solve the recurrence one bit at a time using the coefficient 1 on the newest bit, starting from any r initial bits. Duplicate each letter of a to get w. Every internal run of ones in w has even length, so the two-shore construction realizes w at depth 2 in units of d. On binary rows absolute difference equals XOR; over F2, (1+E)^(2r)=(1+E²)^r. The depth-2+2r row is therefore precisely the duplicated v, still in the original units of d. In particular the positive-run obstruction applies at **every even depth**, not only at depth 2. It also allows mixtures of zeros and positive symbols, with no dilation of the intended nonzero height.

## In fact, every binary word at every depth at least three

[Cauchy's Pascal carrier](https://github.com/eliottcassidy2000/math/blob/d6f00a2456c5a3510bbec5ce549c1d0fabcae6bb/research/cauchy-gilbreath-two-shore-positive-runs-at-every-depth.md) gives the positive run at all depths. Its exact-integer version gives **arbitrary binary stencils without duplicating any letters**, as soon as depth is at least three.

Write δ_i=b_{i+1}−b_i as above. A depth-two symbol of height 2 in units of d occurs when two adjacent δ symbols are nonzero, with opposite signs. Each adjacent depth-two symbol shares one of those nonzero δ symbols. It cannot have height zero: a zero would require the shared nonzero δ to equal its neighbor, whereas a binary tape cannot take the same nonzero signed step twice consecutively. Consequently a 2 and a 0 never touch at depth two. Depth three is **automatically binary** for every carrier b, and all subsequent rows stay binary. From depth three onward, the true integer row in units of d is therefore exactly the k-th forward XOR derivative of b, not merely its projection mod 2. Given any prescribed binary word at fixed depth k≥3, choose the first k carrier bits freely and solve for one next bit at a time, since the last coefficient of the XOR stencil is 1. The guarded Dickson lift then realizes the prescribed word exactly, scaling 1 to any chosen d.

Depth two is genuinely different: its shortest missing binary word is 010, as the preceding classification shows. The pair of local obstructions is sharp: a 2 can occur at depth two, but the 2-versus-0 contact required for it to persist cannot.
