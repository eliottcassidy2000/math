# Folded Pell reads with faults: feedback cannot beat 2t+s+2

2026-12-16. Two distinct clean reflections resolve a fine Pell digit, as in [the marked shifts at 225859](https://github.com/eliottcassidy2000/math/blob/5bbdeda50ceeb9bfbbaec2b36522a879b06da6c1/research/collatz-pell-225859-first-folded-relay-two-marked-reads.md). In this physical shifted-read menu it takes exactly **2t+s+2** distinct marked reads to correct t arbitrary wrong replies and s flagged erasures, even with feedback. This includes four reads for one lie and five for one lie plus one erasure. The same theorem holds for the [individually branch-blind 199/601 boards](https://github.com/eliottcassidy2000/math/blob/a0da43f3f9654f248487dd25378d7e1cf18b4080/research/collatz-pell-two-blind-raw-boards-199-601-recover-branch.md) if shifted boards are allowed and both branch and digit are requested.

## The marked menus

* At 225859, fix the branch and coarse marks as in the source. A read of the digit j identifies it with c−j. Assign distinct shifts d. Since a shift replaces c by c−2d and 37643 is odd, all 37643 reflection centers are available. Each is still folded.
* At 199 or 601, the unknown is (branch,j), j mod 25. Each board is injective inside either branch and pairs the two branches by j↔c−j, with c=3 or 15 before shifting. A common phase shift acts on both branches and subtracts twice its digit from c. The retained exponent guards are coprime to 25, so shifts realizing all 25 centers can preserve every fixed mark. There is a nontrivial pair in every fiber.

A shifted read means a separate marked evaluation under a permitted constant phase translation, not reading more p-adic digits of the unchanged seed. These are statements about wrong *answers*, not about changes to an orbit or the integer seed.

## Exact proof

For r distinct centers, two unknowns can agree in at most one coordinate: equality of two different digits in the first menu or of opposite branches in the second specifies their sum, hence at most one center. Their read strings therefore differ in at least r−1 entries. With r=2t+s+2, after discarding s erased coordinates the residual distance is at least 2t+1, so at most one unknown can be within t disagreements. This gives a nonadaptive decoder (enumerating digit candidates suffices). For these menus there are actual pairs at distance r−1: pick a nontrivial pair in any one read's fiber.

For the adaptive lower bound, answer the first query with a label whose fiber contains two distinct unknowns x,y. Keep those two hypotheses for the remainder. At each later query where their true replies agree, answer truthfully for both. At a query where they disagree, either erase it or return x's or y's correct reply. Across at most 2t+s further replies one can allocate the disagreements to at most s erasures and at most t lies for each of x and y. Because both hypotheses give exactly the same adaptive transcript, no protocol using at most 2t+s+1 reads can guarantee recovery. The same argument allows repeated reads, but does not extend to unshifted higher-precision or other read families that might offer a first query with different collision structure.

The exact cost is attained when the number of distinct centers is at least 2t+s+2. Under the no-repeat-of-effective-center rule, if that inequality fails the available menu cannot guarantee correction. In particular the 25-center branch menu corrects up to eleven lies without erasures; the odd-grid phase menu has 37,643 centers. This is a deterministic worst-case theorem, not a noise model or a descent result.

## Small replay of the distance profile

```js
for (const q of [3,5,7,25]) for(let r=1;r<=q;r++){
 const norm=x=>(x%q+q)%q;
 const label=(j,c)=>Math.min(j,norm(c-j));
 let d1=r,d2=r;
 for(let j=0;j<q;j++)for(let k=j+1;k<q;k++){
  let z=0;for(let c=0;c<r;c++)z+=+(label(j,c)!==label(k,c));
  d1=Math.min(d1,z);
 }
 for(let j=0;j<q;j++)for(let k=0;k<q;k++){
  let z=0;for(let c=0;c<r;c++)z+=+(j!==norm(c-k));
  d2=Math.min(d2,z);
 }
 if(d1!==r-1||d2!==r-1)throw Error("distance");
}
```
