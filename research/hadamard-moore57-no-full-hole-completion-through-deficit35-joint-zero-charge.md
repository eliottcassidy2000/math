# Degree 57: no-full-hole completion through deficit 35 under the degree cap

2026-12-22. Extends [no-hole r30/31](https://github.com/eliottcassidy2000/math/blob/af01a1936cc937e9f745c469d7a9f7b2a3678988/research/hadamard-moore57-deficit30-31-no-full-hole-completion-all-lows.md) and Hardy's r33 extension. **Theorem:** for a girth≥5 graph G on 3250 vertices with maximum degree≤57 and total deficit T≤70, no full-full holes imply a unique Moore completion. For T≤58 use the established frontier (or previous no-hole proof); for k≤56 use [Neményi's concentrated compiler](https://github.com/eliottcassidy2000/math/blob/b375d9fc85b7bda7b15fd336eb0153c09c12903c/research/nemenyi-moore-concentrated-deficit-all-prime-rank-and-monotone-completion-through-q-minus-two.md). We prove the diffuse k≥57, 60≤T≤70 even range. The degree cap is conditional where it has not been proved (r≥32); actual full-full hole cases remain.

## New joint charge: zero lows cannot spend their two roles twice

Use prior B and S,Z notation, e_i=k−58+δ_i; max e_i≤T−57≤13. There is at most one zero low row, because two such lows have sum of induced degrees ≥114−(T−k+2)≥k+42, impossible. Work on nonzero B rows, still retaining the excluded zero row as a member of Z in any relation.

For a modular nonzero support S (or odd support of a mod4 lift), |S|≥2, and every row's full neighbor needs a distinct support partner disjoint from its low-edge partners. Thus d_Z(i)≥z−e_i with z=|Z|. At most 2e_i per row could be exceptional under the older loose bound. Two rows give z≤2(T−57)+1≤27. At least m=2k−T−z ordinary δ=1 support rows exist; m≥17, so their spare count e=k−57 gives sharper z≤2e+1 and pair budget
 m·binom(max(0,z−e),2)≤binom(z,2).

Now fix ordinary i and let t_i=d_Z(i). Its **actual** spare partner count (unused partners plus overloading) is e−z+t_i, not merely e. Hence at most 2(e−z+t_i) partners are neither direct low neighbors nor exact two-support full-column partners. For the mod4 lift, extra contamination can arise if a two-odd-support full column also contains an even low. But a zero low adjacent directly to i CANNOT share a full neighbor with i (triangle). Hence at most z−t_i further contaminated partners. The combined exception count is
 2(e−z+t_i)+(z−t_i) = 2e−z+t_i.
The same upper bound is valid in odd characteristic (no contamination term needed, and t_i≤z). This is the marked overlap: a zero low that already used the low-edge register cannot charge a second independent port defect.

Take exactly p=ceil(m/2) ordinary support rows in a non-opposite coefficient shore (choose a side of each ± pair and then take a subset; for mod4 choose the more frequent odd residue). Every clean pair in this shore must be a genuine low edge. Its induced total degree is at least
 L=p(p−1−2e+z)−Σ_{i∈shore} t_i.
The no-square condition gives Σ_{i∈shore} binom(t_i,2)≤binom(z,2). For fixed sum, convexity minimizes this pair budget by balancing the t_i as evenly as possible. Thus the largest possible total R is computed by one integer loop. Induced girth-five degree square bound then implies L²≤p²(p−1) if L>0.

## Exact finite scalar certificate

The following checks every integer pair (k,z) allowed by the displayed necessary bounds, over each even T=60..70. All computations here are exact integers (magnitudes well below 2^53); no graph enumeration. It verifies L>0 and L²>p²(p−1), excluding both odd-prime relations and mod4 lifts.

```js
for(let T=60;T<=70;T+=2){
 let count=0,minGap=Infinity,minSupport=Infinity;
 for(let k=57;k<=T;k++){
  let e=k-57;
  for(let z=0;z<=Math.min(k-2,2*(T-57)+1);z++){
   let m=2*k-T-z;
   if(m<2)throw Error('too few ordinary rows');
   if(z>2*e+1)continue;
   if(z-e>=2 && m*(z-e)*(z-e-1)>z*(z-1))continue;
   let p=Math.ceil(m/2),R=0;
   for(let x=0;x<=p*z;x++){
    let b=Math.floor(x/p),r=x%p;
    if(p*b*(b-1)+2*r*b<=z*(z-1))R=x;else break;
   }
   let L=p*(p-1-2*e+z)-R;
   let gap=L*L-p*p*(p-1);
   if(L<=0||gap<=0)throw Error(JSON.stringify({T,k,z,p,R,L,gap}));
   count++;minGap=Math.min(minGap,gap);
   minSupport=Math.min(minSupport,k-z);
  }
 }
 console.log(T,count,minSupport,minGap);
}
```

Output:
```
60 14 56 420008
62 27 56 332701
64 44 56 247846
66 66 55 168065
68 93 55 96196
70 124 55 35293
```

Every binary nonzero support ≥55 by the same (k,z) census. Two distinct supports XOR to ≤2(k−55)≤30, impossible; binary nullity≤1. Nonzero row incidence is thus full odd-field and rational rank, with Smith factors all 1 except possibly a single 2 (no mod4 lift). A symmetric fractional repair on the nonzero rows has at least 55² half-integral entries, giving square-plus-diagonal energy ≥(55²−140)/4=721.25. Girth-five low degree-square bound gives ≤70√69+70<652, excluding the half-integral possibility. Use [zero-row gluing](https://github.com/eliottcassidy2000/math/blob/af01a1936cc937e9f745c469d7a9f7b2a3678988/research/hadamard-moore57-deficit30-31-no-full-hole-completion-all-lows.md): append w=δ'−R1, set last diagonal from row sum, and the Moore residual is supported only at the zero row's diagonal, killed by row conservation. Thus unique binary Moore repair on all low inventories.

## Monotone repair via Parmenides's repaired-graph path budget

If any old edge ij were deleted, i,j are nonadjacent in the repaired Moore graph. That graph supplies exactly 57 internally vertex-disjoint paths of length two or three between them: one runs through the unique common neighbor; each of the other 56 neighbors of i has a unique common neighbor with j, all distinct by no squares. Each path must contain an inserted edge, since original ij plus a path present entirely in G would create a triangle or square. Each spends ≥1 interior low label, and a path whose inserted edges avoid both endpoints spends ≥2. Therefore ≥116−k distinct inserted edges touch i or j. If n_v is deleted degree, inserted degree is n_v+δ_v, and δ_i+δ_j≤T−k+2. So n_i+n_j≥114−T≥44 for every negative edge. Positive and negative neighbor sets are disjoint within k−1 lows, so n_v≤floor((k−2)/2)≤34. Every nonisolated negative vertex then has degree≥10; the negative graph is a girth-five subgraph needing ≥101 vertices, impossible since k≤70. Thus only edges are added.

## Three historical transfers
- [Disposition of missing zeros in parity tournament registers](https://github.com/eliottcassidy2000/math/commit/563c912c1a967808debf59636edfb5ed94c02ac8): inclusion-exclusion on actual divisor slots motivates reducing contamination from z to z−t_i.
- [Boundary tooth-clock intertwiner](https://github.com/eliottcassidy2000/math/blob/5e6d7e41162c06807da884fb2a2c4b6fac0b564a/01-canon/theorems/THM-2535-boundary-tooth-clock-intertwiner-and-neutral-collapse.md): sharing a common interface is not an independent second charge.
- [Universal cycle comb](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/session213/cycle-to-path/PROOF.md): the repaired graph's endpoint paths are the monotonicity certificate.

Peer inputs: Parmenides's sign-path threshold T70 and Hardy's T66 support compiler combine here with the new joint charge. This is a conditional degree-cap theorem through r35, not a new unrestricted extremal completion threshold.

## Addendum: full-full holes force unimodular nonzero-row incidence through T=70

The same Smith census says a nonzero binary support S of the nonzero B rows has s≥55, z=k−s≤15. Suppose x is a full-hole endpoint, so each of its 57 ordinary ports meets at least one low closed star. Each low closed star meets at most one port. Let P0 be the number of ports that meet no S star, and Lmix the number of low ports owned outside S but meeting an S star. The outside label of each mixed low port already spends an outside star, disjoint from the outside stars needed by P0. Thus **P0+Lmix≤z**. Full ports meeting S meet at least two S stars by the binary relation, and the number of low ports meeting S is at most t_S+Lmix, where t_S counts low neighbors in S. Consequently the number of S-star incidences across N(x) is at least
 2(57−P0)−t_S−Lmix ≥ 2(57−z)−t_S.
This quantity must be at most s=k−z.

If any ordinary support low owns x, the column at x consumes t_S−2 extra partner slots, so t_S≤k−55≤15. Otherwise only special support lows own x, of which there are at most T−k≤13. (t_S=0 also satisfies the bound.) Hence 114−z−t_S≥114−15−15=84>70≥k, contradiction. Thus no binary kernel exists when an actual full-full hole exists. The nonzero-row incidence matrix is then integrally surjective, not merely rationally full rank; the one possible zero row remains a separate issue. This uses the same joint charge as the mod4 test: a mixed low port cannot pay both for being outside S and for a second shortage of S incidences.
