# Spend a cheaper suffix to improve the tensor repair gain to 223/729

2026-12-12. The [four-state endpoint page ledger](https://github.com/eliottcassidy2000/math/commit/bee581af0f1cab24f40ddee0ce2005ee918754e8) rules out a larger **fixed repeated** gate on [Hadamard's 240-edge Brouwer–Haemers seed](https://github.com/eliottcassidy2000/math/commit/051daba6864bb5d34f9b474e3ae475ec27699f24). Different factors can do better. Use that seed first, then the older uniform 180-edge seed in every remaining factor. The exact gain at d factors is
```
8/27 + (7/729)(1−5^(-(d−1))),
```
so the limit is **223/729, about 30.590%**, larger than 80/263. The page cap is still six (or 6r after independent r-fold blowup). This is a construction for the explicit host family, not a statement about Erdős #600 extremizers.

## Replace the suffix by two integers

For a fixed suffix product, let M be the maximum additional page count starting with only one of the two directed template endpoints live. The left and right maxima are equal by reversal. Let T be the corresponding maximum when both endpoints are live. For a candidate prefix quiet mask Q and its encoded b_L,b_R gates, an oriented old edge e can spend
```
a_L(e)+b_L(e) M  on the left alone,
a_R(e)+b_R(e) M  on the right alone,
a_L(e)+a_R(e)+ [0 if neither passes; M if one passes; T if both pass]
                  when both are initially live.
```
These are exact maxima by the factorwise independence of the old-edge choices, not just a sufficient bound. To maximize |Q| under specified resulting (M',T') budgets, examine each old triangle separately. Its three old edges determine all its constraints and only its own three gate bits occur, because old triangles are edge-disjoint. Enumerate the eight masks, exclude nonquiet marked edges, and keep a largest valid mask in that triangle. Summing sizes gives the global maximum |Q|. No search over whole-host masks is needed.

## Concrete improved schedule

Take the [uniform 180 seed and its 162 clean edges](https://github.com/eliottcassidy2000/math/commit/0bda3da403cdf51f1e21fa6a6aceadfa1e0c7f31). Its maximum one-endpoint charge is exactly 3 and its maximum total charge is 5. These remain exactly (3,5) under repeated clean gating, which stops at the first dirty axis for both endpoints. Its gain in d−1 factors is (5/18)(1−5^(-(d−1))).

Feed (M,T)=(3,5) into the first 240 seed. The maximal quiet mask from the local rule has 28 edges: the 21 clean edges and seven further quiet contacts. One exact mask, with edge ij encoded as 81i+j for i<j, is
```
83,331,88,85,740,1069,826,823,1478,1807,1564,1561,
2216,2545,2302,2299,3040,4021,3778,3775,4430,4759,4516,4513,
5254,6235,5992,5989
```
The allowable total charge is still 5. The gain is 240/810 plus 28/810 times the suffix gain, giving the formula. Since 80/263 was optimal for repeating the **same** saturated seed with a fixed mask, it matters that the cheaper suffix now carries a lower one-endpoint budget.

## Exact optimality within the three published seeds and quiet-prefix framework

Use the uniform 180 seed, the [232 seed](https://github.com/eliottcassidy2000/math/commit/5ddaad85cad4065fea831af93435903087cb49e6), and the 240 seed. All have maximum total charge 5. For a nonempty suffix T=5 since every first factor has such an old edge and the suffix cannot subtract pages. The possible upper-bound states for M are 3,4,5. The table shows the largest mask size for each suffix M and desired root M', always with T'=5. An impossible row entry is shown as a dash.
```
prefix seed   suffix M       M'=3  M'=4  M'=5
    180           3           162   162   162
    180           4             0   162   162
    180           5             0     0   162
    232           3             -     -    39
    232           4             -     -    35
    232           5             -     -    33
    240           3             -     -    28
    240           4             -     -    25
    240           5             -     -    21
```

Let U_d be the best gain with M<=3 (also with M<=4), and F_d the best with M<=5. The table gives U_d = (5/18)(1−5^(−d)). For F_d, a 232 prefix is inferior to a 240 prefix with the same suffix budget: their numerators differ by at least 8−12 times the suffix gain, positive for the stated value (or its inductive bound). An 180 prefix with M'=5 loses to 240 whenever the suffix gain is <=60/141, also true inductively. The best 240 options are therefore
```
F_d = 240/810 + max(28 U_(d−1), 21 F_(d−1))/810.
```
At depth one F_1=(4/3)U_1. If F_(d−1)<=(4/3)U_(d−1), the cheaper suffix wins; the resulting F_d is again <=(4/3)U_d because its multiplier of U_(d−1) is 28/810 rather than 216/810. This proves the exact formula for all d in this restricted bank. New seeds and masks not restricted to this framework are not covered.

## Short replay of the local mask table

For each seed use the vertex convention and its published blue edge list; the 180 uniform seed consists of equal residues mod 9 crossing the mask-15 cut of their nine tails. Let G,J be Boolean adjacency arrays and use the old triangle list. For each seed compute a(u,v)=sum_x J(u,x)G(v,x) for old edges. At an old triangle, the following is the complete table generator:
```js
function maxMask(vertices,a,M,T,Mprime,Tprime){
 let best=-1;
 for(let mask=0;mask<8;mask++){
   let count=0,ok=true;
   for(let i=0;i<3;i++){
     const u=vertices[(i+1)%3], v=vertices[(i+2)%3];
     const own=(mask>>i)&1;
     const L=(mask>>((i+2)%3))&1, R=(mask>>((i+1)%3))&1;
     const x=a[u][v], y=a[v][u];
     if(own && x+y)ok=false;
     if(x+M*L>Mprime || y+M*R>Mprime)ok=false;
     if(x+y+(L+R===2?T:L+R===1?M:0)>Tprime)ok=false;
     count+=own;
   }
   if(ok)best=Math.max(best,count);
 }
 return best;
}
```
Sum over the 270 old triangles, rejecting a state if any maximum is -1. The replay gives the displayed integer table. The distinction is between a four-state endpoint *page* ledger and the two-number *suffix* interface used for optimization; choosing an arbitrary local mask without these two bounds need not preserve the cap.


## Addendum: optimal even allowing nonquiet masks after the switch

[Hadamard's two-live versus one-live description](https://github.com/eliottcassidy2000/math/blob/ee203e51d5f0145f5de6d1a6368120585ed0ba5f/05-knowledge/results/hadamard_erdos600_arbitrary_axis_masks_same_seed_clean_gate_optimal_20261212.md) extends the comparison to arbitrary old-edge masks, **still within the same three insertion seeds**. Before the first mask that selects at most one edge in every old triangle, both prospective new triangle legs can pass the earlier masks simultaneously. Hence a nonterminal mask at this stage must be quiet: a nonquiet contact can be charged by a local insertion, and at the following axis a different triangle leg can be made new. Both need to pass at all earlier axes, which is possible by reachability. The mixed triangle would add a page to a new edge already saturated at six. Any zero mask terminates all later insertions and can be handled by truncation.

After a mask with at most one gate edge per old triangle, two later new legs can never pass that axis at once, so two-new collisions are impossible. Earlier–later collisions remain forbidden by the quiet masks before and at the switch. Now only a **single** live endpoint budget is relevant. Its maximum gate can use nonquiet edges. For a potential gate uv in old triangle uvw, the only local tests in this one-live mode are
```
a(u,w)+M <= Mprime,      a(v,w)+M <= Mprime,
```
along with the base maximum endpoint charge <=Mprime. These are independent edge decisions. At the switch itself select at most one quiet edge per old triangle and apply the two-live total cap to both tested adjacent edges. This yields the following counts: each triple lists suffix budgets M=3,4,5 in that order, and a dash means the prefix seed itself already violates the requested endpoint bound.
```
seed  Mprime   one-live mask sizes     first-switch mask sizes
180      3          198,  0,  0              54,  0,  0
180      4          342,198,  0              54, 54,  0
180      5          666,342,198              54, 54, 54
232    3,4                -                        -
232      5          380,219, 72              17, 13, 11
240    3,4                -                        -
240      5          374,171, 67              14, 11,  7
```
For replay, in the preceding maxMask routine restrict popcount to at most one to get the switch column; its T value is immaterial since two gates are never chosen at the switch. For the one-live column use the two endpoint inequalities just displayed on each old edge, without checking quietness.

Uniform upper bounds for the achievable suffix gains in the one-live states M=3,4,5 are 3/10, 9/25 and 1/2 respectively. Induct on remaining length using the one-live column and (j+|Q| times the suffix gain)/810. For example the M'=5 and suffix M=3 case of the 180 seed is (180+666·(3/10))/810<1/2, and the other entries have the same simple rational check. Empty suffixes have zero gain.

At a switch to a nonempty suffix, the 240 prefix can contribute naively at most one of 14·(3/10), 11·(9/25), 7·(1/2) in its gain numerator above 240. Each is less than 28·(2/9), already available from a quiet prefix and a single 180 factor. A 232 switch contributes at most max(17·(3/10),13·(9/25),11/2)<8, not enough to reach the 240 prefix alone. A 180 switch contributes at most 54/2, also not enough. Waiting before switching merely introduces earlier nonnegative multipliers and the same comparison on the remaining suffix. Therefore no switching sequence improves the optimum at any finite depth. The gain 223/729 is optimal in the full axis-mask model **for this three-seed bank**, not for endpoint-dependent schedules or new seeds.
