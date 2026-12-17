# Shortest parity resets can require quadratically many marks

The [prime-wheel reset proof](https://github.com/eliottcassidy2000/math/blob/540b824f76fd313cf12a3cb968ec576563327db6/research/gilbreath-every-periodic-parity-tape-has-a-wheel-reset.md) gives a general reset of length m(m−1) for a primitive binary tape of period m. This is the right order in the worst case even if one may use arbitrary input words. For odd m=2k+1 take w=(01)^k0, the alternating circular tape with one doubled 0 seam. Its shortest reset length is exactly
```
R = m(k-1)+2 = (m²-3m+4)/2.
```
Thus R/m² tends to 1/2 in this family. Exact interval search also confirms the formula through period 17.

## Exact interval search

Each symbol's forward lift is f_b(i)=i+[w_i=b], a nondecreasing map of degree one on the phase circle. The first index with f_b(i)>=j is B_b(j)=j−[w_(j−1)=b]. Hence the full preimage of the circular interval [a,a+l) is [B_b(a),B_b(a+l)). Start a multi-source shortest-path search at the m singleton intervals, adding inverse images under both symbols, until the full circle is reached. The recorded input read backwards synchronizes the tape. All preimages are intervals, so no subset outside the search is needed and time and space are O(m²). The interval property is standard for orientable automata; see [Volkov, Synchronization of finite automata](https://www.mathnet.ru/eng/rm10005). The formula here is specific to the advance-or-stay parity matcher.

Pseudocode (a cyclic interval is represented by its left endpoint and length):
```
Q = [(a,1) for a in range(m)]
dist[a,1] = 0
while Q:
    a,l = pop_first(Q)
    for b in (0,1):
        i = int(w[(a-1)%m] == b)
        j = int(w[(a+l-1)%m] == b)
        c,s = (a-i)%m, l+i-j
        if s == m: return dist[a,l]+1
        if s > 0 and (c,s) unseen: insert(c,s, dist[a,l]+1)
```

## Odd tape lower bound via seam crossings

Trace the two inverse interval endpoints as integer lifts, each moving left by at most one per symbol. Call a step a growth when the interval length increases. From a singleton to full length m there must be at least m−1 growths, regardless of shrinks.

Just before a growth the two inspected letters (at the predecessors of the endpoints) differ. Only the left endpoint moves. If that move does not traverse the unique seam between the equal zeros, the inspected left letter flips, so the two inspected letters then agree. While they agree both endpoints move together or neither moves. Agreement cannot break until at least one inspected position traverses the seam. Therefore between each growth's starting step and the next growth's starting step, with the former included and the latter excluded, at least one seam crossing occurs. There are at least m−2 seam crossings; if the initial singleton straddles the seam, there must also be one before the first growth, because its inspected letters initially agree.

For the exact bound distinguish the two endpoint counters. Let i,j=i+1 be the starting inspected positions, with 0<=i<m. At the stopping time write i',j'=i'+m for their integer lifts. A leftward step crosses the seam exactly when moving from 0 mod m to m−1 mod m. Thus the difference of the two crossing counts is
```
C_left − C_right = floor(i/m) − floor(j/m) + 1.
```
If the singleton does not straddle the seam, this is one, and the at least m−2=2k−1 total crossings force C_left>=k. If it straddles the seam, the difference is zero and the at least m−1=2k total crossings again force C_left>=k. The kth left crossing takes at least i+1+(k−1)m left moves. The final growth cannot be a left seam crossing: just before that growth the inspected positions differ by m−1, so if the left one is 0 mod m then the right one is m−1 mod m and both read zero. Therefore at least one further left move is needed, giving T>=m(k−1)+2 as claimed.

## Upper bound and exact finite census

The word 0 w^(k−1) 0 resets. After the first 0 the phases are {0,1,3,…,m−2}. Reading w fixes 0, sends 1 to 0, and moves each odd j>=3 to j−2. In detail, starting at an odd phase misses the initial 0, then matches up to the doubled zero; if any input remains after that seam it misses one more bit and matches the rest. Each copy of w removes the highest remaining odd phase. The final 0 merges {0,1}.

The table gives the **maximum of the shortest** reset lengths over all primitive binary tapes of the given period. We tested one of each complementary pair; conjugating both input and tape by complement preserves reset length. Rotation duplicates were left in the census.

| Period | Complement representatives | Maximum shortest reset | Example maximizer |
|---:|---:|---:|:---|
| 2 | 1 | 1 | 10 |
| 3 | 3 | 2 | 010 |
| 4 | 6 | 4 | 0110 |
| 5 | 15 | 7 | 01010 |
| 6 | 27 | 9 | 001010 |
| 7 | 63 | 16 | 0101010 |
| 8 | 120 | 15 | 01001010 |
| 9 | 252 | 29 | 010101010 |
| 10 | 495 | 29 | 0100101010 |
| 11 | 1023 | 46 | 01010101010 |
| 12 | 2010 | 35 | 010010101010 |
| 13 | 4095 | 67 | 0101010101010 |
| 14 | 8127 | 55 | 01001010101010 |
| 15 | 16365 | 92 | 010101010101010 |
| 16 | 32640 | 73 | 0100100100101010 |

This quantifies how much information a near-alternating phase pattern can retain. It does not bound how often the synchronizing word occurs among prime residues, replace the CRT guard argument, or control the integer Gilbreath apex.
