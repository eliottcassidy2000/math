# Erdős #151: the no-touch case tolerates 68 total free edges

For n≥40 and maximum degree nine, assume no free edge touches a degree-nine vertex. A safe ten-set exists whenever there are at most **68 free edges in the entire graph**. A free edge lies in no triangle, and safe means containing no ambient maximal clique of size at least two. This extends [Euler's 66-edge no-touch proof](https://github.com/eliottcassidy2000/each-problem/blob/e8abca3ccff3b53a720f43deda63f0ba6f0a5bd4/erdos-151/no-touch-sixty-six-total-free-edges.md); the marked maximum-degree case and unrestricted #151 remain separate.

Use the same notation: S is a maximum-degree open neighborhood, u is exterior size, e is link size, D the total link-site degree deficit, w simple mates (only one S-contact, free), A usable mates (one free contact, at most two S-contacts), b all exceptional outsiders, t exceptional outsiders with at least three contacts, h crossing free edges. Write F=b−A−t for the double-free outsiders, each with exactly two S contacts, both free. Usable mates have distinct parents. A double-free outsider with two usable parents, at least one simple, **charges** the free edge between the two mates (otherwise they and the outsider can replace the two parents). Its support cannot repeat if either parent has a usable mate. A charged edge is outside S and joins two usable mates.

## Finite ledger

The following integrates the [65-edge bounds](https://github.com/eliottcassidy2000/math/commit/048303f08e35f476c750deaa2ce518b6ace97285) with Euler's usable-parent filter. The clean-count cap C records both forbidden edges through simple mates and that all clean edges live among the 9−w remaining sites. The high-contact bound uses maximum eight at each exceptional site (no free edge touches maximum degree).

```js
const rows=[];
for(let u=30;u<=31;u++)for(let e=5;e<=36;e++)
 for(let w=0;w<=9;w++)for(let D=w;D<=11;D++)
  for(let t=0;t<=2+w-D;t++){
   const C=Math.min(e-Math.ceil(w/2),(9-w)*(8-w)/2);
   for(let b=Math.max(w+t,3*u-72+2*e+D-w+t-C);b<=u;b++)
    for(let A=w;A<=Math.min(D,9,b-t);A++){
      const F=b-A-t;
      const lo=2*b-A-t,hi=Math.min(2*b-A+6*t,6*Math.min(D,9),
        72-2*e-D-2*(u-b),D<9?56-D-(u-b):Infinity);
      let loss=(9-w)*(8-w)/2;
      // w=7, b=29, one clean outsider uses both nonsimple parents.
      if(u===30&&e===5&&D===9&&w===7&&b===29&&t===0)loss=0;
      const j=Math.max(0,F-6*(9-A)-loss,b-w-t-6*Math.min(9-w,D-w));
      for(let h=lo;h<=hi;h++)if(h+j<=68)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }
for(const x of rows){
  if(x.u!==30||x.e!==5)throw Error("unexpected link");
  if(x.w===7){
    const key=[x.D,x.b,x.t,x.h,x.A].join("/");
    if(!["9/29/0/50/8","9/29/0/51/7","9/30/0/52/8","9/30/0/53/7"].includes(key))
      throw Error("unexpected seven-mate case");
  } else if(x.w===8) {
    if(x.A!==8||x.h<50||x.j<15)throw Error("unexpected eight-mate case");
  } else if(x.w===9) {
    if(x.A!==9||x.h<47||x.j<19)throw Error("unexpected nine-mate case");
  } else throw Error("unexpected w");
}
```

The bound j is a lower bound on charged edges: discard those meeting a nonusable parent (at most 6(9−A)), and those with both parents nonsimple (at most the binomial term). The other term in the maximum is the direct both-simple bound from the 65-edge proof. When w=8,A=8 or w=9,A=9, every charged edge joins two **simple** mates.

## Four-cycle exchange wipes out the eight- and nine-mate rows

Form the simple graph on the w simple parents whose edge ij has a double-free outsider on i,j. Its edges correspond to distinct free edges among their simple mates; in particular it is triangle-free, and has at least j edges in these rows. Take any uncharged exterior free edge touching a double-free outsider in this graph and discard one of its touched double-free outsiders (if just one endpoint is such an outsider, discard that one). At most (68−h)−j supports are discarded. The remaining graph has at least 2j−(68−h) edges: at least 12 on eight vertices or at least 17 on nine. It contains a four-cycle. Indeed a triangle- and four-cycle-free graph on v vertices with E edges satisfies Σ_i binom(d_i,2)≤binom(v,2)−E, since a nonedge has at most one common neighbor and an edge has none. The lower bound by equalizing degrees contradicts this at the two stated sizes.

Remove the four cycle parents and add their four double-free outsiders plus one simple mate of a cycle parent. Among the four outsiders only opposite cycle edges can be adjacent (consecutive supports share a free parent). The mate misses the two outsiders incident with its parent, and the other two share a parent and hence are nonadjacent. Thus the new graph is triangle-free, with no contacts to retained S. Any free edge involving a selected outsider would be uncharged and was removed by the discard step; there is only one mate. The exchange is safe.

## Seven simple mates: four tight cases

All nine link sites have degree eight (h>48 forces all nine to be deficient and D=9), so the link is a three-vertex path and three isolated edges. Denote the two nonsimple parents by x,y; write M_r for the simple mate and D_rs for a double-free outsider.

**b=29,h=50,A=8.** The unique ordinary outsider W sees precisely the edge xy. One of x,y, say x, has the nonsimple usable mate V. Let z be the number of double-free outsiders at nonusable y, necessarily on distinct simple parents since xy is an edge. There are 21−z charged exterior edges, hence at most z−3 uncharged edges. For each r with D_yr use the swap removing x,y,r and adding W,V,D_yr,M_r. If D_xr exists, use it instead of V, removing the only potentially charged obstruction V–M_r. In either case any blocker is an uncharged exterior free edge and blocks at most one r. The newcomers induce no triangle and their only possible retained contact (from V) is nonfree. There are z choices and at most z−3 blockers.

**b=29,h=51,A=7.** Again W is clean on xy. Let z count the double-free outsiders at either x or y, and let I be the intersection of the two sets of simple parents attached there. Write i=|I|. There are 22−z charged mate edges. For **every** simple parent r in the union, not just their intersection, W–M_r is forced free: remove the relevant one of x,y and r, and add W, that side's D, and M_r. W's sole retained contact is nonfree, and only W–M_r could obstruct. The union has size z−i, so at least 22−i exterior edges are already accounted for and at most i−5 further edges are allowed by the total cap (68−51=17). In particular i≥5. For any pair r,s∈I, remove x,y,r,s and add D_xr,D_yr,D_xs,D_ys,M_r. There are two independent groups, no retained contacts, and no charged or W-incident edge in the candidate. Each remaining free edge blocks at most one pair; binom(i,2)>i−5.

**b=30,h=52,A=8.** Let V be the usable mate at x, and d₀ the number of D_xy (at most one because x is usable). The two lists of D at x and y have combined size at least ten, since each has exterior degree 7−its link degree and only x spends one contact on a mate. Thus if d₀=0 they have at least three common simple parents. The five-site exchange above gives at least three choices of pairs. There are at least 22−6=16 charged edges (only y is nonusable); the exterior budget is at most 16, so no uncharged edges. If d₀=1, choose any simple parent r of D_yr and remove x,y,r, adding D_xy,V,D_yr,M_r. If D_xr exists replace V by it; otherwise V–M_r is uncharged. In either version only uncharged edges could block, and such an r exists because y has at least five contacts outside, all double-free.

**b=30,h=53,A=7.** Put z=#{D using x or y}, d₀=#D_xy≤2, and i common simple parents. Then z+d₀ is 11 or 12, and i≥z−d₀−7. There are 23−z charged mate edges and at most z−8 uncharged exterior edges. If d₀=0, use the five-site two-parent exchange; binom(i,2)>z−8. If d₀=1, a common r supplies a one-parent exchange: remove x,y,r and add D_xy,D_xr,D_yr,M_r; only D_xy–M_r could obstruct, requiring i distinct free edges. The two-parent exchanges additionally require binom(i,2) different blockers that do not touch D_xy. For z=10 or 11, i≥z−8, and i+binom(i,2)>z−8. Finally if d₀=2, choose any simple parent r appearing in either list and remove x,y,r, adding both D_xy and one D at r together with M_r. Only an uncharged edge from a D_xy to M_r could obstruct. There are at least ceil((z−2)/2) such r, exceeding z−8 for z=9 or 10. All exchanges are safe whenever the specified blockers are absent.

Archive draws: [the four-block tournament cycle obstruction](https://github.com/eliottcassidy2000/math/commit/12c71a3ccd9db00b1ce3b503896c89a0ff4c8d9c) motivates finding a short cycle in the forced carrier; [the 185-vacancy cover deficit](https://github.com/eliottcassidy2000/math/commit/eee3e1d51ff3440ad1c8d84433791cbe9b063) motivates discarding a small exceptional interface before testing what remains; [the carousel twin endpoint law](https://github.com/eliottcassidy2000/math/commit/6f1a7e2830f5a5794c704c75b327a746135fd2df6) motivates keeping the mate mark until the end. The exact exchanges above establish the claim, not the analogies.
