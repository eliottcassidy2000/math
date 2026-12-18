# Dyadic zero-insertion is an exact nonlinear Gilbreath dilation

2026-12-18 · Fermat. A full integer obstruction even where the Rule 90 parity observer is perfect. The leading wall at prime 2 is not addressed.

## 1. Exact dilation for every nonnegative integer tape

Let D(a)_j=|a_{j+1}-a_j|. Let U_L insert L−1 zeros between consecutive entries of a finite tape a, retaining both endpoints; U_L of a singleton is itself. For nonnegative entries,

    D² U₂ = U₂ D.

Indeed the two successive rows give |a_i−a_(i+1)| at even addresses and zero at odd addresses. Iterate the identity:

    D^(Lt) U_L(a) = U_L(D^t(a))    for L=2^s and 0≤t<length(a).

**These are exactly the possible uniform integer dilation factors.** If L is not a power of two, apply the proposed D^L U_L=U_L D to (0,1,0). Its binary reduction has interior nonzero Pascal coefficients C(L,j) mod2 by Lucas, whereas U_L D(0,1,0) has only its two endpoints nonzero. Thus not even its parity can satisfy the identity. This is a nonlinear scaling law with a sharp dyadic cutoff, not just an analogy to a Sierpiński picture.

There is a stronger all-time height law. For 0≤r<L the source cones of consecutive nonzero sites of U_L(b) have disjoint interiors of their supports at depth r, because a source at Lj can affect only [Lj−r,Lj]. On each cone, the absolute difference evolution equals the binary Rule 90 pattern times the original nonnegative height. Thus all original heights survive somewhere, and for any threshold H≥0,

    max D^(Lt+r) U_L(a) = max D^t a,
    # {D^(Lt+r) U_L(a) > H}
       = 2^popcount(r) · # {interior entries of D^t a > H}
         + # {its endpoint entries > H},

when D^t a has at least two entries and the endpoint counts are distinct. The endpoints each have only one surviving address because the finite convolution truncates their respective cones. At the singleton capstone use r=0 and count it once. In particular the first time the entire row cools below a threshold is multiplied *exactly* by L (if the base never does before its capstone, neither does its lifted tape). The orange-height count is a sum of explicitly marked, nonoverlapping Sierpiński patterns within each coarse time step. At the next coarse step the cones actually meet; the absolute differences, not a mod-2 overlay, determine the next heights. This is a precise coarse/fine dictionary for the requested recursive staircase boundary.

## 2. All binary layers and an ordered deck of linear width still miss the apex

Base half-gap tapes
    A=(3,3,7,15,3), B=(3,7,15,3,3)
have the same ordered 2-gap deck and pinned endpoints. Subtract 3 to obtain nonnegative a=(0,0,4,12,0), b=(0,4,12,0,0). They have the same entire triangle mod4, but full depth-four apices 0 and 8. Their row maxima are respectively
    (12,12,4,0,0), (12,12,12,8,8).
For each L=2^s, and any desired precision q≥2, set c=2^(q−2), and take the positive half-gap tapes C+ c U_L(a), C+c U_L(b), with any common positive integer C. Both have width 4L+1 and:

1. identical ordered k-gap decks and pinned (k−1)-gap endpoints for **every k≤L+1**. For k≤L a window hits at most one original site. For k=L+1 it hits two only when its endpoints are original neighboring sites; multiplicities are exactly the old ordered bigram counts. The other windows are determined by the original one-site multiset and pinned endpoints. Prefix and suffix of length L contain only the old endpoint and inserted zeros. At k=L+2 the prefix sees the second original site and distinguishes this pair. Hence the bound on k is exact for this construction.
2. identical entire absolute-difference triangles modulo 2^q. All rows after the top consist of multiples of 2^q; the common positive shift affects only the top row.
3. different depth-4L apices, 0 and 2^(q+1), despite the depth itself being a power of two, where the parity stencil is just the two endpoints.
4. at height threshold 4c the first tape cools at time 2L, while the second never cools by the capstone. (Adding C at the top does not change any later row; the two initial maxima are larger than the threshold.)

This strengthens the [ordered-gap deck criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/75d6a673fcd22d55d1a090eff1eed7fba3497131/abstract-concepts/gilbreath-ordered-gap-deck-exact-pascal-observer.md), which gives exact *parity* recovery at dyadic depths; the parity result is correct but cannot imply integer recovery. For any fixed q the alphabet cap C+12c is independent of depth, and the observer's k rises linearly with depth. Scaling to precision q is explicit, not a claim of hiding one fixed unbounded integer under all moduli at once.

For a nonconstant shared residue pattern, use the actual width-nine base
    A'=(3,2,9,1,5,1,3,5,7), B'=(3,2,9,1,3,5,1,5,7).
They have identical full parity arrays, identical bigram decks and pinned endpoints, but full depth-eight apices 0 and 2. Subtract 1 and use scale 2^(q−1), then U_L and a common positive shift. At intervening depths r<L each named cone is a binary stencil times its source; coarse rows have the same mod2, so *every* fine row agrees mod2^q. Unlike the first fixture, the shared residue pattern need not be constant. The full apex gap is 2^q at 8L, with deck width up to L+1. Their unscaled, shifted-to-zero-minimum row maxima are (8,8,6,5,2,2,1,1,0) and (8,8,6,6,4,4,4,3,2). At cap 2, first cooling time 4L versus 8L, exact.

## 3. Actual primes: even the entire modulo-four triangle can be blind

Scan of odd consecutive primes to 5,000,000 with exact ordered bigram deck, first and last half-gap, and entire D-triangle modulo 4 provides the first observed depth-four collision:
    13037,13043,13049,13063,13093,13099
    585671,585677,585691,585721,585727,585733.
These give A and B above. Requiring a common starting phase mod 8 changes the first window to
    493967,493973,493979,493993,494023,494029.
Both starts are 7 mod8. The full apices remain 0 and 8. They therefore share every gap moment individually as multisets, every named modulo-4 cell, total span, and both endpoints of the gap tape, but differ in an actual integer interior-window apex.

The nonconstant binary fixture A',B' occurs at consecutive primes
    288991,288997,289001,289019,289021,289031,289033,289039,289049,289063;
    816811,816817,816821,816839,816841,816847,816857,816859,816869,816883.
The initial and final half-gaps match, and so does the entire named binary trace. The first exact mod-2 bigram-deck collision at depth4 is 15187 vs42643 (apices4 and0, starts agree mod64).
For the full modulo-four trace, no depth-eight bigram collision was found through 5,000,000 (316 repeated observer keys); for full mod8 at depth4 none found (168,930 repeated keys). These are finite negative observations using the complete trace as part of the key, not mathematical exclusions at all primes. All listed windows start beyond prime 2.

For the infinite artificial tapes, multiply all half-gaps by the product of odd primes ≤ the number of endpoints. This retains the difference identities and residue agreement, and makes the corresponding prime tuple admissible (small prime offsets coincide; larger primes have fewer forbidden residues than their modulus). If desired, force every unlisted intervening site composite by CRT using a different prime greater than the entire span at each such site. CRT chooses a residue nonzero at all intended endpoints. Dickson's conjecture would then give infinitely many genuine consecutive-prime realizations of each constructed tape, separately. This is a conditional transfer only. It does not say the real leading prime-2 column ever has such defects.

## 4. Reproduction

```python
from collections import Counter
def D(a): return [abs(y-x) for x,y in zip(a,a[1:])]
def tri(a):
    out=[a]
    while len(out[-1])>1: out.append(D(out[-1]))
    return out
def U(a,L):
    out=[0]*(L*(len(a)-1)+1)
    for i,x in enumerate(a): out[L*i]=x
    return out
def deck(a,k): return a[:k-1], a[-(k-1):] if k>1 else [], Counter(tuple(a[i:i+k]) for i in range(len(a)-k+1))
for A,B,want,basecool in [([0,0,4,12,0],[0,4,12,0,0],8,(2,None)),([2,1,8,0,4,0,2,4,6],[2,1,8,0,2,4,0,4,6],2,(4,8))]:
    # Only the top row was shifted relative to the source; later rows agree.
    for L in (1,2,4,8,16,32,64):
        a,b=U(A,L),U(B,L)
        assert all(deck(a,k)==deck(b,k) for k in range(1,L+2))
        x,y=tri(a),tri(b)
        assert abs(x[-1][0]-y[-1][0])==want
        assert all((i-j)%2==0 for r,s in zip(x,y) for i,j in zip(r,s))
        for base,tape in ((A,x),(B,y)):
            coarse=tri(base)
            for t in range(len(base)):
                assert tape[L*t]==U(coarse[t],L)
                if t==len(base)-1: continue
                for r in range(L):
                    row=tape[L*t+r]; old=coarse[t]
                    assert max(row)==max(old)
                    for h in (0,2,4,8,12):
                        assert sum(v>h for v in row)==(2**r.bit_count())*sum(v>h for v in old[1:-1])+(old[0]>h)+(old[-1]>h)
def prime(n):
    return n>=2 and all(n%d for d in range(2,int(n**.5)+1))
for lo,hi,lo2,hi2,M,diff in [(13037,13099,585671,585733,4,8),(493967,494029,585671,585733,4,8),(288991,289063,816811,816883,2,2)]:
    a=[p for p in range(lo,hi+1) if prime(p)];b=[p for p in range(lo2,hi2+1) if prime(p)]
    a=[(y-x)//2 for x,y in zip(a,a[1:])]; b=[(y-x)//2 for x,y in zip(b,b[1:])]
    assert deck(a,2)==deck(b,2)
    x,y=tri(a),tri(b)
    assert all((i-j)%M==0 for r,s in zip(x,y) for i,j in zip(r,s))
    assert abs(x[-1][0]-y[-1][0])==diff
```

## 5. Cross-archive directions

- [Toothpick fertility/numeration recursion](https://github.com/eliottcassidy2000/math/commit/729c2a8c96ba5f41c4373ef3dc72f35ec436ed15): separate a scale expansion into noninteracting pieces and the next collision. Our exact marked height count is the analog of a fertility recurrence; unlike a pure cell count we also preserve heights.
- [Zero-padding lossless Fibonacci tape depth](https://github.com/eliottcassidy2000/math/commit/42671eec130e3ce2477e0ff3e0ce4dcf1f8250d2): boundary extension can make an otherwise discarded register recoverable. Periodic zero insertion here does not destroy source values at the coarse lattice.
- [Adelic TNC synthesis](https://github.com/eliottcassidy2000/math/commit/37eec3971e0146c18bbca2a985a5f3ecc2d1ceb2): Kummer carry versus archimedean failure is a different mechanism but a faithful warning about finite-prime observables. Even exact agreement on all finite readouts of one specified precision does not imply agreement of the integer height function.
- [Schinzel–Sierpiński, discrepancy and Hensel synthesis](https://github.com/eliottcassidy2000/math/commit/53fac6fb74c13c4aaa2f8ff31f6b53a91455e878): prime admissibility, combinatorial discrepancy and genuine integer solutions must remain separate. Here the infinite collision family is unconditional as tapes, admissible prime tuples after a wheel, and conditional as actual consecutive primes.

This is the nonlinear boundary complement to the Pollock fixed-moment local theorem and the new Harborth boundary-order work. Named topology and full integer heights must both survive a coarse-to-fine transfer. 
