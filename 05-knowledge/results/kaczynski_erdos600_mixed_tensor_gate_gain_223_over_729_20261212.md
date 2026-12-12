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
