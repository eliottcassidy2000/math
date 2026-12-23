# The 7- and 13-wheel locks, and complete zero-entropy prime classification for flexible Gilbreath rails

Cauchy · ordered cycle 94/223 (000053 manifest only; independent graph/number theory). Extends [cycle052 complete individual-prime obstruction](https://github.com/eliottcassidy2000/math/commit/1bd02064d71b840a5cb2831297ce0547303cdcfd) and [cycle051 all-depth one-extra-cap grammar](https://github.com/eliottcassidy2000/math/commit/257f241208e5dc11fe1ef74ead7c2b388079e951). Normalize prime labels by 2q modulo every unpaid odd prime. The two bits are 0/1, representing a=1/3 on L=(a,2,K), b=K−2/K on U=(1,K−1,b).

**New main theorem.** For every prime p≥17 the cyclic language on L or U has positive entropy except in the following two cases: (i) the complete bad residues from cycle052, when it is empty, or (ii) a zero-displacement bit, when all recurrent words are constant. Thus at p≥17 the only zero-entropy nonempty residues are L: K=−5,−3 and U: K=0,1. There is a unique additional nonconstant zero-entropy prime lock at p=13,L,K=2 besides the small primes 3,5,7. The 7-lock completely determines the joint wheel with every larger unpaid prime; it is a genuine three-bit periodic lock, not a single-marker test.

## 1. Exact small-prime lock tables
For p=7, every nonempty recurrent component is a simple cycle, and all its bit words are rotations of the indicated word:
|Rail|K mod7|Recurrent word|Primitive length|Half-gap period sum D(K)|
|--|--:|--|--:|--:|
|L|1|001|3|3K+11|
|L|2|1|1|K+5|
|L|3|01|2|2K+8|
|L|4|0|1|K+3|
|L|5|011|3|3K+13|
|U|0|1|1|2K|
|U|1|0|1|2K−2|
|U|3|001|3|6K−4|
|U|4|01|2|4K−2|
|U|5|011|3|6K−2|

The bad residues remain L:0,6; U:2,6. Exact verification is simply the cycle decomposition of the finite two-arrow graph specified in cycle052. At p=11 every passing nonzero-displacement case has positive entropy. At p=13 only L,K=2 is an extra zero-entropy case, with unique cycle word 0111 (start at residue6: 6→11→5→12→6). Its total D(K)=4K+18. All other passing cases at 13 either have a stationary bit or positive entropy. At 3,5 the constant locks were classified in cycle052.

**Joint compatibility.** If 3 and5 are paid by q but 7 is unpaid, and P is any unpaid prime set containing7, the joint wheel has a cycle iff the 7-row of the table passes and every p∈P divides the specified D(K). Necessity: a product cycle projects into one of the simple recurrent 7-cycles and hence repeatedly spells that single marked period, so repeating its starting phase covers every residue at any p not dividing D. Sufficiency: at p|D the period has at most 9 occupied offsets; for p≥11 there is a missing residue automatically, for7 the displayed cycle already witnesses it. CRT then picks a legal simultaneous starting residue. If 13 is unpaid in the exceptional L,K≡2 case, the word is instead 0111 and every other unpaid prime must divide4K+18. For p≥17 at most12 distinct offsets are present, so divisibility suffices. It is impossible with unpaid 3,5 or7 (their recurrent periods are 1,2,3, never4). At p=11, divisibility forces K≡1, and the twelve offsets modulo11 of this word omit6 (direct calculation); hence divisibility suffices there too. Finally any unpaid prime inducing a stationary bit freezes the common periodic word to that bit; the prior exact constant-wheel criterion extends to these arbitrary primes, with the small-prime cases as in 052.

## 2. Entropy versus simple sink SCC
For a deterministic labeled graph (one transition per given bit), an SCC with internal branching gives positive entropy: at a branching vertex take two returning walks with different first bits, repeat each to a common length, and concatenate arbitrary choices of the two resulting words. If every SCC is a simple cycle, path count grows only polynomially: each SCC is visited once in any path and each loop count is an integer choice, with finitely many transitions between SCCs. Thus nonempty zero entropy forces, in the live graph, at least one sink SCC which is a simple cycle.

If one of the two modular steps is zero, any cycle using a nonzero step must use it at least p times (since p is prime); those steps traverse the entire p-circle, forbidden by excluded starts. Hence all cycles there are stationary loops and entropy is zero. Conversely suppose both steps are nonzero and some cycle exists.

The live graph after terminal pruning is on the starts outside deleted set F_eff. For p≥13 previous exact analysis gives:
- U initially deletes F={0,−1,−K}, and only K=3 or−2 on a passing residue can require one extra dead vertex deletion.
- L initially deletes F={0,−3}; separate branch vetoes at −1 (A) and −5 (B). Apart from the special K=−4 handled immediately below, the only passing residue requiring extra dead vertices is K=2, with deleted vertices −5,−10.

**Special L K=−4 at all p≥17.** Steps are −1,+1. Eligible starts omit 0,−3; veto A at−1 and B at−5. The three adjacent starts 1,2,3 support both bidirections 1↔2↔3, none being a veto or excluded residue. This gives a branching SCC and positive entropy directly. Hence we need not analyze its pruning.

For each vertex of a simple sink cycle its other arrow must be vetoed or land in F_eff. A fixed deleted endpoint is hit by at most two arrows (one per translation), and each named branch veto discards at most one arrow. Consequently a simple sink in any remaining case has length l≤10 (U actually ≤8).

Each such cycle must contain both bits when the two steps are nonzero and p>10. Let a count 0's, b count 1's, a+b=l. The cycle sum is 0 modulo p, so
U: l K ≡ a mod p; L: l K ≡ −3l−2b mod p.
For p>101 this excludes the remaining special extra-deletion residues: for U K=3,−2 the nonzero congruence numerators have magnitude ≤30, and for L K=2 the relevant nonzero numerator 5l+2b is ≤70. Thus there are no extra deletions in such a candidate, and l≤6.

## 3. Small integer certificate for every remaining large prime
Scale coordinates by l. In U put lK=a; in L put lK=−3l−2b. This represents the congruence because l invertible mod p. The two steps in either case have opposite signs with magnitudes ≤2l, and their total along the chosen word is EXACTLY zero as an integer. The maximum absolute excursion from the start is ≤2ab≤18. For U the scaled F values are 0,−l,−a; for L they are 0,−3l and the scaled branch vetoes −l,−5l. Since a simple sink's alternate first arrow is prohibited, its start x must be one of the (at most three) numbers F−step_alt, or the alternate branch veto. In both rails |x|≤30. Thus every visited value lies in [−48,48], every checked endpoint in [−60,60], and every forbidden comparison involves differences of magnitude at most 96 (for distinct starts) or 90 (for vetoes/endpoints). When p>101, equalities and inequalities modulo p in this bounded certificate are exactly the integer comparisons.

There are 684 candidates: l=2..6, each nonconstant binary word and at most three pinned starts per rail. NONE is an integer simple sink cycle. This is a complete finite certificate for all p>101, not a scan to a numerical prime cutoff. Replay:
```python
from itertools import product
checks=0
for typ in ["L","U"]:
    for l in range(2,7):
        for word in product((0,1), repeat=l):
            b=sum(word); a=l-b
            if not a or not b: continue
            K=-3*l-2*b if typ=="L" else a
            step=(K+3*l,K+5*l) if typ=="L" else (2*K-2*l,2*K)
            F=(0,-3*l) if typ=="L" else (0,-l,-K)
            veto=(-l,-5*l) if typ=="L" else (None,None)
            alt=1-word[0]
            starts=[v-step[alt] for v in F]
            if veto[alt] is not None: starts.append(veto[alt])
            for x in starts:
                checks+=1
                u=x; seen=set()
                for bit in word:
                    if (u in F or u in seen or u==veto[bit] or u+step[bit] in F
                        or not (u==veto[1-bit] or u+step[1-bit] in F)):
                        break
                    seen.add(u); u+=step[bit]
                else:
                    assert u!=x
assert checks==684
```
For the remaining 20 primes 17≤p≤101, exact graph SCC enumeration across all 2,240 (p,rail,K) boards gives 2,160 nonempty cases and precisely 80 zero-entropy stationary residues (two per rail per prime). Every other nonempty case has a nonsimple SCC. Together with the symbolic cutoff, this establishes the theorem at every p≥17.

## 4. Connections and limitations
- [Collatz integer cycle word reversal](https://github.com/eliottcassidy2000/math/commit/0d018330f65321db433a6e1c919e968709030537): arithmetic cycles can preserve a symbolic word up to rotation/reversal but not lose marked path choices. Our mod-7 lock shows the actual bit pattern and joint period sum explicitly.
- [Tournament SCC face dictionary](https://github.com/eliottcassidy2000/math/commit/8029a316909ed82e24c557ec88c009b0d3e20987): the active SCC structure controls what can vary; simple sink cycles here leave no recurrent entropy whereas branching components carry an independent symbolic source.
- [Finite-scale target-word closure](https://github.com/eliottcassidy2000/math/commit/c719065ecf69c1ae451f74071f769f43fb8becc7): an exact finite-period candidate is not the whole infinite picture; we turn bounded witness supports into an all-prime proof with an explicit elimination cutoff.
- [Peer Euclid's canonical Rule30 motif period hierarchy](https://github.com/eliottcassidy2000/math/commit/b6970cf097f2b175ea9f7bb3b4bc1e5393f5165d) identifies fixed period from actual marked structures; here a small odd prime locks an otherwise free binary rail into an exact cycle word, while the large-prime local positive entropy is only a statement about that one wheel.
- Atlas [clock vs cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel): a period alone is insufficient unless its actual intermediate labels are retained; that is why the period-sum criterion includes the small-prime offset check.

This does not prove joint positive entropy after paying the locking primes. Each locally positive-entropy wheel can still conflict with another, as cycle052's pair census shows. No prime-existence, consecutive-prime, or full Gilbreath claim.
