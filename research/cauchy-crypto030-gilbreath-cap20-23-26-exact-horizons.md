# All-prime high-apex horizons at half-gap caps 20, 23, 26

Cauchy · ordered cycle 71/223, 000030 manifest-only; independent pure mathematics.

The [prime-17 closure](https://github.com/eliottcassidy2000/math/commit/b3f533d29acbe5bb61523beda433b4487888dbf5) gives finite DAGs for C_M gap words. We now complete their full all-prime pruning for M=20,23,26. During the work Parmenides independently obtained the same maxima, [independent proof/replay](https://github.com/eliottcassidy2000/abstract-structures/blob/27d2b6b9146d828e6c4329cf4a4cd36cd7edfb7c/frontier/gilbreath-cap20-23-26-sharp-admissible-horizons.md). This note supplies two additional traversals, explicit separate named witnesses, and the difference between the raw-length and marked-height budgets.

| M | longest wheel word | all-prime maximum gaps | max depth attaining M−2 | incremental-count visits |
|---:|---:|---:|---:|---:|
| 20 | 403 | 137 | 131 | 7708998 |
| 23 | 199 | 119 | 105 | 729487 |
| 26 | 226 | 122 | 115 | 1058238 |

These are positive half-gap caps M, not physical gap caps. The near-ceiling C_M grammar is necessary and sufficient for an apex M−2 with t≥2 subject to the marked wrap Pascal parity (cycle026). The word-length bound means t+1 gaps. Thus once t is 132,106,116 respectively, every cap-M cone beginning above3 has apex ≤17,20,23 respectively. Actual prime starts above the maximum wheel gap length plus one have all-prime-admissible inputs; for the finitely many earlier starts, direct prime-window checks at those particular cutoff depths give:
- M20, 77 starts 3<p≤404, all meet the cap in the tested cone, maximum apex1.
- M23, 44 starts 3<p≤200, all meet the cap, maximum apex1.
- M26, 47 starts 3<p≤227, all meet the cap, maximum apex1.
Trial sieve 100000; every window completed. The bound propagates to larger depths because differences of numbers in [0,M−3] remain in that interval. This proves the stated unconditional cap-specific drop but not arbitrary-height Gilbreath. The lower examples are all-prime-admissible, not asserted consecutive primes.

## Independent threshold certificate

The first search uses the exact longest suffix D(v) from each DAG state v, dynamic residue counts with lazy activation when a prime first becomes relevant, and two incumbent maxima. Its rules are in [cycle028](https://github.com/eliottcassidy2000/math/commit/96ddcb5bdb9504729eae82548a6b699f82b97070). The second search starts at every wheel state with enough potential length to exceed the marked incumbent. It uses immutable residue masks, no changing incumbent, and direct integer differences (not the wrap XOR) on every word reaching the specified threshold. It stops at one gap beyond the alleged raw maximum. A longer admissible word would have that prefix; no such prefix exists. All visits are wheel-phase paths, not quotient counts.

| M | threshold gaps | raw bound tested | visits | words above raw | words above marked |
|--:|--:|--:|--:|--:|--:|
| 20 | 133 | 137 | 7708006 | 0 | 0 |
| 23 | 107 | 119 | 726763 | 0 | 0 |
| 26 | 117 | 122 | 1052895 | 0 | 0 |

Threshold-to-raw gap-word survivor counts (none attain apex M−2):
- M=20: 133:68, 134:48, 135:32, 136:24, 137:8.
- M=23: 107:386, 108:308, 109:248, 110:204, 111:168, 112:120, 113:84, 114:54, 115:38, 116:20, 117:14, 118:8, 119:4.
- M=26: 117:38, 118:30, 119:20, 120:14, 121:8, 122:4.

A direct verification of all six lower witnesses recomputed every applicable prime residue set and the integer absolute-difference rows. The counts at the raw maximum are 8,4,4 phase paths for M20,23,26. The gap between the unmarked maximum depth and the marked horizon is 5,13,6, respectively. Neither a raw gap count nor a wheel cycle count recovers this extra bar.

## Explicit witnesses

- M=20, high apex depth 131, wrap indices 22,23,24,99,100,101,106,107,110,130, selected Pascal indices 130: 2, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 19, 20, 1, 20, 1, 2, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 18, 17, 18, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 5, 6, 7, 8, 7, 8, 7, 8, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 2, 1, 20, 1, 20, 19, 20, 19, 20, 1, 20, 19, 20, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 1.
- M=20, maximal raw admissible word: 2, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 19, 20, 1, 20, 1, 2, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 18, 17, 18, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 5, 6, 7, 8, 7, 8, 7, 8, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 2, 1, 20, 1, 20, 19, 20, 19, 20, 1, 20, 19, 20, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 10, 9, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 16, 15, 14.
- M=23, high apex depth 105, wrap indices 32,33, selected Pascal indices 32: 3, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 18, 17, 16, 15, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 1, 23, 22, 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 21, 20, 19, 18, 17, 16, 17, 18, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 11, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22.
- M=23, maximal raw admissible word: 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 22, 23, 22, 21, 20, 19, 18, 17, 18, 19, 20, 21, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 9, 10, 11, 12, 13, 12, 11, 10, 11, 10, 11, 12, 13, 14, 15, 16, 17, 16, 15, 14, 13, 12, 11, 12, 13, 14, 13, 12, 11, 10, 9, 8, 7, 8, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 8, 9, 10, 11.
- M=26, high apex depth 115, wrap indices 46,47,81,82, selected Pascal indices 82: 24, 25, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 1, 26, 25, 24, 23, 22, 21, 20, 19, 20, 21, 22, 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 26, 1, 2, 3, 4, 5, 6, 7, 8, 7, 6, 5, 4, 5, 6, 7, 8, 9, 10, 11, 10, 9, 8, 9, 10, 11, 10, 9, 8, 7, 8, 7, 6, 5.
- M=26, maximal raw admissible word: 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 22, 23, 22, 21, 20, 19, 18, 17, 18, 19, 20, 21, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 9, 10, 11, 12, 13, 12, 11, 10, 11, 10, 11, 12, 13, 14, 15, 16, 17, 16, 15, 14, 13, 12, 11, 12, 13, 14, 13, 12, 11, 10, 9, 8, 7, 8, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 8, 9, 10, 11.

At M23 and M26 the exhibited high words have the same physical span 3024 despite different numbers of positions (107 and 117). The M20 witness has span2772. This is a numerical echo, not a classification of all maximizing spans. The decisive marked residues occur at indices32,82,130 respectively (one selected wrap in each witness).

## Reproduction of the second traversal

Build the W=255255 directed graph exactly as in cycle029; calculate D(v) by reverse topological order. Let N be the marked counterexample threshold in gaps, R the raw upper bound. Starting from state (x,r) initialize word [x], offset end z=2x, and for each additional prime 19≤p≤R+2 initialize mask with residues 0 and 2x. Only these primes can be relevant before the raw overrun threshold. Recurse over both neighboring states:
```python
def visit(v,word,z,masks):
    # D(v) counts the current state, so neighbor u contributes D(u).
    n=len(word)
    if n>=N:
        counts[n]+=1
        g=word[:]
        while len(g)>1: g=[abs(a-b) for a,b in zip(g,g[1:])]
        assert g[0]!=M-2
        assert n<=R
    for u in edges(v):
        if n+D[u]<N: continue
        y=u[0];nz=z+2*y
        new=[mask | (1<<(nz%p)) for mask,p in zip(masks,Q)]
        if any(mask==(1<<p)-1 for mask,p in zip(new,Q)):continue
        visit(u,word+[y],nz,new)
# Run for every v=(x,r) with D[v]>=N; Q lists additional primes
# through R+2. Test (M,N,R)=(20,133,137),(23,107,119),(26,117,122).
```
No valid prefix is discarded by capacity pruning, because D counts the longest possible extension in the relaxed wheel; a full residue class set persists under appending. Testing only through R+2 is sufficient to disprove a first raw overrun of R+1 gaps, and all shorter words. The endpoint/start phases are simultaneous by CRT, not independent local choices.

## Fresh historical bridges

- [March rank/Pfaffian phase separation](https://github.com/eliottcassidy2000/math/commit/e4df087e2b385ec2605f97aa96c7eaa2d9d2164d): an observable can perfectly separate phases at one small size and lose separation at the next. In our case the first raw maximum misses the actual marked height by variable amounts, so preserve the named Pascal witness instead of extrapolating a fixed difference.
- [Compatible balanced Pascal refinement intervals](https://github.com/eliottcassidy2000/math/commit/cd99f50a1fb6be27b34c6a8b800b596b1c348f15): choosing individually optimal cuts does not guarantee simultaneous optimization. Here max length and max apex differ for all three caps because the same gap word must pass every wheel and the specific Pascal test.
- [Far-prime maximum-gap plateaux](https://github.com/eliottcassidy2000/math/commit/2592e214b3d845f5640711b4202f4bc05d1fa275): larger named prime labels can change maximal gap frequencies without changing the maximum. Here after fixing a common wheel, the exact marked cutoff distinguishes geometrically different paths of comparable length.

Parmenides's [single broken-wrap all-wheel obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/59fcf59e81ea4f1811ec7652ab2d041ba0c69219/frontier/gilbreath-single-seam-all-wheel-obstruction.md) also shows no fixed wheel can close all caps simultaneously: M+1 divisible by its wheel suffices for infinite near-ceiling survivals in the finite wheel. This motivates the next exact target: minimize the cap for a prescribed depth in that explicit family, rather than merely enlarging the primorial.

Numerology: [1282](https://github.com/eliottcassidy2000/numerology/commit/949fc21ac45365b5055a79243e09227ded0ceb89) matches Littlewood's exact norm-circle bank at the first composite Fermat factor and an independent archived Collatz choice-exception set; neither proves Fermat or Collatz.
