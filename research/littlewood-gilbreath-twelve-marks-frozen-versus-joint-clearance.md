# The twelfth endpoint: exact cost of freezing the first clearance

In the leading cap-83 shift-30 residue row, impose the additional mark at half-offset 365 (actual offset 730). The eleven-mark span first admits complete CRT clearance at 223. **For twelve marks the first possible cutoff is 233 if we optimize jointly, and 263 if we require the old span to have cleared by 223.** All cutoffs are for this fixed cap-83 row and for divisibility, not actual endpoint primality.

## Joint 233 certificate

Eleven more interior sites survive the initial cap-83 wheel: 338, 344, 345, 347, 348, 350, 354, 357, 359, 362, 363. Among the resulting 50 sites, take the following 22-site set:
```
2 20 48 50 68 104 119 140 170 194 209 218 224 257 308 338 344 347 350 354 359 362
```
After excluding endpoint residues, each legal prime bucket through 229 hits at most one of the **28 sites outside** this set, including the triple at 97. There are only 27 additional primes through 229. At 233 use these pairs (prime, chosen half-offset); all fifty sites are covered and all twelve endpoint residues are avoided.
```
89 170
97 63
101 123
103 48
107 102
109 50
113 2
127 218
131 288
137 20
139 68
149 198
151 120
157 258
163 69
167 183
173 189
179 15
181 119
191 117
193 204
197 147
199 104
211 237
223 140
227 132
229 222
233 105
```
The CRT start is 3732303349635225955482063391909053068633023809240488126273490795938817251561784615456780304303 modulo 4445236185272185438169240794291312557432222642727183809026451438704160103479600800432029464270.

## Frozen 263 certificate and census

Use the [four cross-pair skeletons at cutoff 223](https://github.com/eliottcassidy2000/math/blob/af0f7788220a3efc0ae00a9a93974681c7684eae/research/littlewood-gilbreath-cap83-first-clearance-matching.md). Drop choices whose residue would kill endpoint 365. In the singleton-matching DP, add an eleven-bit mask for new sites deleted so far; union masks rather than adding deletion counts because sites may be hit twice. Starting with the deletions contributed by the cross-pairs, the final counts by number of newly deleted sites are 48550776, 23055816, 2467224, 78504 for 0, 1, 2, 3. No class deletes more. All 78,504 best classes leave the same eight sites 338, 344, 345, 347, 348, 354, 357, 363. Each subsequent prime can delete at most one of these sites since their diameter is less than the prime. The eighth prime after 223 is 263. Among these eight primes and eight sites the only forbidden assignment is 239 to 338 (blocked by endpoint 99). Thus there are 8!−7!=35,280 tail completions per best prefix, or **2,769,621,120** start classes through 263 with the old span cleared by 223. Prefixes not among the 78,504 best cannot clear by 263.

For replay, append this to the prime/group setup in the preceding note. First keep E and R at eleven marks and run the following in place of its census. The checks at the end use both E and R extended to twelve marks.

```python
from collections import Counter
Pfull = [q for q in range(2,264) if all(q%d for d in range(2,isqrt(q)+1))]
U = sorted(i for i in range(336,365)
           if all((x+2*i)%q for q in Pfull if q<=83))
def extra(q,v):
    return sum(1<<i for i,u in enumerate(U) if (u-v)%q==0)
out = Counter()
def lift(k, used_q, used_v, marks):
    if k<len(D):
        for q,v in B[order[k]]:
            if q not in used_q and v not in used_v and (v-365)%q:
                lift(k+1,used_q|{q},used_v|{v},marks | extra(q,v))
        return
    cols = sorted(R-D-used_v)
    rows = [(q,[i for i,v in enumerate(cols) if {v} in A[q] and (v-365)%q])
            for q in Q if q not in used_q]
    dp = [Counter() for _ in range(1<<len(cols))]
    dp[0][marks] = 1
    for s in range(len(dp)-1):
        q,options = rows[s.bit_count()]
        for i in options:
            if not (s>>i)&1:
                for mask,n in dp[s].items():
                    dp[s|(1<<i)][mask|extra(q,cols[i])] += n
    out.update(dp[-1])
lift(0,set(),set(),0)
assert [sum(n for m,n in out.items() if m.bit_count()==i)
        for i in range(12)] == [48550776,23055816,2467224,78504]+[0]*8
assert [m for m,n in out.items() if n and m.bit_count()==3] == [800]
T = [u for j,u in enumerate(U) if not (800>>j)&1]
assert [(q,u) for q in Pfull if q>223 for u in T
        if any((u-e)%q==0 for e in E|{365})] == [(239,338)]
D2 = {2,20,48,50,68,104,119,140,170,194,209,218,224,257,308,338,344,347,350,354,359,362}
E2, R2 = E|{365}, R|set(U)
for q in Pfull:
    if 83<q<=229:
        residues = [u%q for u in R2-D2 if all((u-e)%q for e in E2)]
        assert len(residues)==len(set(residues))
w = [[89,170],[97,63],[101,123],[103,48],[107,102],[109,50],[113,2],[127,218],[131,288],[137,20],[139,68],[149,198],[151,120],[157,258],[163,69],[167,183],[173,189],[179,15],[181,119],[191,117],[193,204],[197,147],[199,104],[211,237],[223,140],[227,132],[229,222],[233,105]]
assert [q for q,u in w] == [q for q in Pfull if 83<q<=233]
assert all(any((v-u)%q==0 for q,u in w) for v in R2)
assert all((e-u)%q for e in E2 for q,u in w)
```

The [staged marking principle](https://github.com/eliottcassidy2000/math/blob/26397e67706ce0d98e80aac7b2b255a1ae95da5b/research/gilbreath-tail-staged-singleton-address-release.md) still applies, but the sites in the extended span cannot be ignored when choosing the earlier residues. This is a concrete instance in which the sharp solution of a prefix is strictly more expensive to extend than solving both spans at once.
