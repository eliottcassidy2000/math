# Residual-12 Moore exterior: exact four-slot mixed-orbit energies and independent replay

26 December 2026. On the [cyclic order-seven residual-12 fixture](https://github.com/eliottcassidy2000/each-problem/commit/fe7a2e0c487d499e48521c436a572dc671d35dde) I independently reproduce the 2+2, 2+1+1 and 1+1+1+1 exclusions. In addition:

* The global minimum among genuine **2+2** aggregate substitutions is exactly **16**, attained four times (not just >=12). Below the inclusive 16 gate the four outer blocks and fixed block leave 12,463 literal candidates; all 42 residual coordinates were recomputed on each.
* For **2+1+1**, a different ordering of the five nonnegative block tests leaves just ONE joint candidate at the strict improvement threshold. Its remaining literal block takes partial energy 10 to total energy 54.
* For **1+1+1+1**, the entire energy bank through 20 is 49 at 12, one at 16, six at 18, six at 20. Every 12 tie is a gauge move preserving all 42 coordinates: six common nonzero rotations on each family, and seven common rotations combined with the family-6 interchange of symbols 0 and 2. Hence this pattern has no new residual-12 plateau fixture beyond these gauges.

This concerns only the named restricted exterior fixture; 3+1 and four changes in one orbit are not excluded here, and no Moore-57 existence/nonexistence conclusion follows.

## 1. Data, exact signatures and energy

The seven families, four orbits, words of length seven are
```
2023021 0331221 3122030 1101033
0013323 1121312 3033200 1002122
1310002 0111023 2232113 3032320
3210133 0230003 1221210 1032321
2302033 2033221 3011102 0112310
3013113 1232020 2011321 0302302
1201102 0231210 3312031 0322330
```
Let cor(a,b,d)=sum_{i=0}^6 [a_i=b_(i+d mod 7)]. Its seven-integer diagonal signature is four symbol counts and cor(a,a,1..3). For each replaced orbit its combined signature must stay exactly unchanged. The six target blocks in order 01,02,03,12,13,23 equal
```
11 12 12 12 12 12 11
8 12 12 12 12 12 12
4 12 12 12 12 12 4
4 4 12 12 12 12 12
8 12 12 12 12 12 12
11 12 12 12 12 12 11
```
A residual block is the seven-vector of sums of same-family correlations minus its target. Initial squared norm 12. For two changed words in one orbit, pack the signature in base 32; each coordinate is <=7 so complementary pairs have no carry. All 4^7 possible words are enumerated. The counts by changed orbit before excluding unchanged words are 682668,958832,857500,631120, sum 3,130,120; after requiring both words genuinely change, 681345,956375,855337,629881, sum 3,122,938.

For every pair record its exact energy to each of the three fixed other orbits. An individual word change in another orbit must keep its own signature. The singleton bank sizes with old word omitted are 217,406,357,203.

## 2. 2+2 inclusive energy sixteen

For orbit r,t replaced by pairs, sum the four blocks from these orbits to the other two, plus the untouched block. Only the r-t block remains. Recompute it literally, using both new words together when family labels coincide. The exact replay:

|r,t|outside gate <=11|outside gate <=16|min over <=16 outside gate|
|---|---:|---:|---:|
|0,1|1|245|20|
|0,2|17|1871|18|
|0,3|5|1280|20|
|1,2|32|7515|16|
|1,3|0|327|16|
|2,3|8|1225|16|

For rows whose displayed minimum exceeds 16, no candidate in the full orbit pair can reach 16 because every omitted candidate has outside energy >=17; we do not identify that row's exact minimum above 16. There are 2,1,1 candidates reaching exactly 16 in the three attaining rows respectively. Thus the overall minimum 16 is sharp. A witness at r=1,t=2 modifies:
orbit1, family0 to 0332211 and family2 to 1013021;
orbit2, family0 to 3223030 and family1 to 0331020.
The six residual blocks are
```
0 -1 0 -1 0 1 1
0 0 0 0 -1 -1 0
0 0 0 -1 0 0 1
0 1 0 0 1 0 1
0 -1 1 0 0 0 0
0 1 0 0 0 1 -1
```
and norm16. This independently confirms the team's strict 2+2 exclusion and certifies its exact minimum.

## 3. The stronger five-block gate for 2+1+1

Let r be the orbit with two aggregate-substituted words, u the fixed orbit, s,t the singleton orbits. Price three blocks to u, then the r-s and r-t blocks (both new words if simultaneous changes share a family). Every charge is nonnegative. For each r-pair with exterior energy e_ru<=11, collect independently the singleton s substitutions for which e_su+e_rs<=11-e_ru, and analogously for t. Join only when both combined prices fit 11-e_ru. This is exact, since the sole unevaluated block is then s-t.

|r,u|r-pairs with e_ru<=11|surviving s extensions|surviving t extensions after nonempty s bank|five-block joins|
|---|---:|---:|---:|---:|
|0,1|69787|625|26|0|
|0,2|44566|333|17|0|
|0,3|16600|685|76|1|
|1,0|74097|167|7|0|
|1,2|22027|246|21|0|
|1,3|72741|407|29|0|
|2,0|47280|151|2|0|
|2,1|17497|259|13|0|
|2,3|75434|318|13|0|
|3,0|13254|118|10|0|
|3,1|52306|198|5|0|
|3,2|48088|87|6|0|

Only the following candidate reaches the five-block gate: orbit 0 families4,5 -> 2330203,3103311; orbit1 family2 ->0230111; orbit2 family0 ->3221030, with orbit3 unchanged. Five-block cost 10. The final s-t residual is (4,1,-2,-3,2,-3,1), cost 44, hence total54. Independent recomputation of all 42 coordinates confirms. This is a stricter intermediate screen than the previous four-block join, but not a claim of the exact global minimum for 2+1+1.

## 4. Singleton tetrahedral join, all values through twenty

Each orbit has its own list of actual single replacements. Precompute six tables E_rt indexed by their two actual candidate words, counting the seven integer residual coordinates with BOTH replacements. All six tables together give the exact energy for any quadruple; there are no higher-order terms since no block involves a third orbit. A nonnegative prefix sum bounds the final sum. At cutoff 20, the per-edge eligible counts are 38662,25832,10986,27570,35861,29137. Start with 01 (38662 pairs); after adding the three-block triangle on 012, 11646 triples survive; after all six blocks, 62 quadruples survive. Histogram is {12:49,16:1,18:6,20:6}. Recompute each of the 49 minimizing full residual vectors: all equal the original. All four altered families agree in each tie. Forty-two ties are the six nonidentity common rotations in each family; the remaining seven are precisely family6's common swap of 0 and 2 followed by any of seven common rotations. Its four histograms treat 0 and 2 equally, which explains the additional gauge. Example unrotated swap is (1021120,2031012,3310231,2300332). All six familywise cross correlations are unchanged by this simultaneous symbol permutation. Thus there is no new plateau direction through this pattern.

## 5. Reproducible exact search skeleton

The essential computation is small enough to replay without nonlinear optimization. The following pseudocode uses integer vectors; hashing by signature implements complementary lookup. The executed version encoded words in two-bit lanes and computed Hamming matches by a rotate/XOR/popcount; a literal symbol-loop correlation was used for independent final receipts.

```
for each orbit r:
  single[r] = [(f,w) : sig(w)==sig(W[f,r]), w!=W[f,r]]
  for f<g:                         # two distinct family slots
    for w in all 4^7 words:
      for v in bucket[sig(W[f,r])+sig(W[g,r])-sig(w)]:
        if w==W[f,r] or v==W[g,r]: continue
        p=[(f,w),(g,v)]
        e[t]=cost(r,t,p,empty) for t!=r
        for t!=r:
          q=the other two orbits
          if e[q0]+e[q1]+cost(q0,q1,empty,empty)<=16:
             C22[r,t].append((p,e[q0]+e[q1]))
          if e[t]<=11: C211[r,t].append((p,e[t]))
for r<t:
  fixed=cost(other0,other1,empty,empty)
  for p,ep in C22[r,t]:
    for q,eq in C22[t,r]:
      if fixed+ep+eq<=16:
        record(fixed+ep+eq+cost(r,t,p,q))
for r!=u:
  s,t=the remaining orbits in increasing order
  for p,ep in C211[r,u]:
    A=[(a,e) for a in single[s]
           where e=cost(s,u,a,empty)+cost(r,s,p,a), e+ep<=11]
    if A empty: continue
    B=[(b,f) for b in single[t]
           where f=cost(t,u,b,empty)+cost(r,t,p,b), f+ep<=11]
    for a,e in A:
      for b,f in B:
        if ep+e+f<=11: record(ep+e+f+cost(s,t,a,b))
for each r<t:
   E[r,t][i,j]=cost(r,t,single[r][i],single[t][j])
for i,j with E[0,1][i,j]<=20:
   for k with E[0,1][i,j]+E[0,2][i,k]+E[1,2][j,k]<=20:
      for l with sum of all six E terms<=20:
          record all-six energy and directly rebuild full residual
```

Here cost(a,b,changesA,changesB) is the literal squared residual on the pair of orbits sorted into ascending order after applying each named change, never a sum of independent same-family deltas. Different-orbit same-family changes are included. Signature keys are vectors or packed base-32 integers, not individual-word signatures for the double changes. This reproduces the full finite searches and avoids admitting false product menus.

Archive lenses: the [same-orbit triple fixture](https://github.com/eliottcassidy2000/each-problem/blob/fe7a2e0c487d499e48521c436a572dc671d35dde) uses additive deltas only at fixed opposite orbits, while [aggregate rigidity of pairs](https://github.com/eliottcassidy2000/each-problem/commit/461d2e981d9428a01a4102f274534a9b670befa0) keeps complementary signatures. The older [partition-cap tropical convolution](https://github.com/eliottcassidy2000/math/blob/bb64fde625fe43de8340607db5d0f6e067944c6d/01-canon/theorems/THM-2897-partition-cap-tropical-convolution-and-alternating-pair-ladder.md) motivates using a maximum of independent lower prices; the [coupled axes and voltage branches](https://github.com/eliottcassidy2000/math/blob/bb64fde625fe43de8340607db5d0f6e067944c6d/05-knowledge/results/moore_fixed_order_spectra_20261124/COUPLED-AXES-AND-VOLTAGE-BRANCHES.md) distinguish genuine new geometry from named gauge. No unrestricted Moore graph conclusion follows.
