# Universal sparse wheel repair at rate 3/17

[The four-gap construction](https://github.com/eliottcassidy2000/math/blob/4705bc47b4b98f428cff0f3b64aa6ebf5c7ad8ad/research/gilbreath-wheel-universal-sparse-defect-repair.md) makes each seam independent. [The 21-gap certificate](https://github.com/eliottcassidy2000/math/blob/04227e841b0fc0919ec8662c0f4c7ba1c9a0bcc6/research/gilbreath-universal-repair-one-fifth-block-bound.md) lets prime 5 choose shared seams. Applying the same exact construction to a compressed selector proves a better universal upper bound: **every eligible 119-gap chunk admits at most 21 runs of length at most six, from every nonzero entering residue mod 5**.

Therefore an eligible n-letter word, with either common absolute-difference residue 1 or 2, has an all-prime-wheel integer lift with at most (3/17)(n−1)+O(1) larger differences. This is a constructive upper bound on the worst case, not its exact asymptotic value. In the same model [a separate word gives a lower bound 1/9](https://github.com/eliottcassidy2000/math/blob/a3f517979e8b8cf884c4a7b1a0b62a2f5f4c9e81/research/gilbreath-first-two-defect-words-and-one-ninth-lower-bound.md).

## Finite state certificate

For a fixed nonzero entering value mod 5 and a fixed word, let v_i(x) count the fewest blocks reaching the i-th vertex with value x in F₅*. Inside a block, the first gap increment is free mod 5, and the subsequent increments change by δ=±2 forced by the ternary word. To update, try the last 1…6 gaps. The transition on four possible entering and leaving residues is precomputed from its at most five internal signs. The only history needed is the last two ternary letters, last five signs, and last six distance rows. Subtract the minimum of the newest row from every finite distance in the state. Histories with the same normalized state have exactly the same possible future increments, so keep *the larger* absolute minimum when merging them: the aim is the worst-case word, after minimizing seams for each fixed word. Infinite distances are never shifted. This is a compression identity, not a heuristic beam. Starting residues 3,4 follow from 2,1 by simultaneous negation of the whole mod-3 word and the mod-5 path. Switching magnitude from 1 to exactly 2 inside blocks just scales this local path by −2.

Here is a complete replay using only integer arithmetic. It gives worst block counts 4,5,8,13,16,21 at lengths 21,27,44,73,90,119 respectively, with 6961 normalized states at length 119.

    INF = None
    table = {}
    for m in range(6):
        for mask in range(1 << m):
            signs = tuple(2 if mask>>j&1 else -2 for j in range(m))
            rows = []
            for x in range(1,5):
                good = set()
                for g in range(5):
                    y, v = x, g
                    for delta in signs + (0,):
                        y = (y+v)%5
                        if not y: break
                        v += delta
                    else: good.add(y-1)
                rows.append(tuple(good))
            table[signs] = tuple(rows)

    S = {}
    for a in (1,2):
        for b in (1,2):
            for x in (0,1):
                row = tuple(0 if j==x else INF for j in range(4))
                S[(a,b,(),(row,(1,1,1,1)))] = 0
    for N in range(1,120):
        if N in (21,27,44,73,90,119):
            assert max(S.values()) == {21:4,27:5,44:8,73:13,90:16,119:21}[N]
        if N==119:
            assert len(S)==6961
            break
        T = {}
        for (a,b,signs,rows), old_min in S.items():
            for delta in (-2,2):
                c = (2*b-a+delta)%3
                if not c: continue
                ds = (signs+(delta,))[-5:]
                new = [INF]*4
                for L in range(1,min(6,N+1)+1):
                    tr = table[ds[-(L-1):] if L>1 else ()]
                    for x,h in enumerate(rows[-L]):
                        if h is INF: continue
                        for y in tr[x]:
                            if new[y] is INF or h+1<new[y]: new[y]=h+1
                u = min(v for v in new if v is not INF)
                all_rows = (rows+(tuple(new),))[-6:]
                normalized = tuple(tuple(v-u if v is not INF else INF
                                         for v in row) for row in all_rows)
                s = (b,c,ds,normalized)
                T[s] = max(T.get(s,-10**9),old_min+u)
        S=T

## Lift the common cuts

Partition into 119-gap chunks and a tail. Once 5 selects the cuts, each larger prime can use the same cuts: from a nonzero entering value, at most six candidate vertices each forbid one first-gap value, since their slopes 1,…,6 are units. Thus at every p≥7 at least one choice remains. At every seam, prescribe the new first gap as an actual jump with the ternary-required sign and common magnitude residue, via CRT. The increment parameter only needs to be positive and can be chosen in a finite residue class; the first gap can then be made large enough that every actual gap stays positive. Primes larger than the whole word length need no constraints. At 3 the chosen signs and residue enforce the given ternary word. This produces integer tapes admissible at all primes, with at most one defect per internal seam. It does not prove occurrence among consecutive primes.
