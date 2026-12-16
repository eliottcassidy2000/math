# The prescribed octic parity repair can reduce total toggles

On the [published (32,192) frozen board](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md), use the [optimal sixteen-flip odd stencil](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) at **center 106841 and scale 221**, just before the fourth-grade repair. The contribution is +221^4=2,385,443,281. This changes the odd residual to the even value −36,552,636,977,612,022. The original balanced-digit completion now needs **1,458 total repair toggles**, including the sixteen new ones, versus **1,570** without the insertion and **1,736** for the [earlier scale-97 insertion](https://github.com/eliottcassidy2000/math/blob/0f38ca1050756dbc56bee2994bdb0710055dbaa9/research/gilbreath-octic-actual-unreserved-odd-quartic-repair.md). The final selection still has 40,926 reversals. The exact direct polynomial verification remains unchanged; no minimality claim is made.

To find the placement, intersect shifted packed masks for each of the sixteen signed offsets, excluding all reserved sites. In the range of odd scales greater than 129 through the geometric maximum, only scale 221 has a match on this pre-fourth-grade state, with two positive translates. The insertion below uses the smaller center. The gain is from the subsequent digit costs, not closeness to the desired signed residual: the positive insertion actually increases its magnitude.

In the original proof's close function, at the top of the loop over k, before reading q:
```js
if(k===4&&which===1){
 const t=106841,d=221;
 const E=[36,54,72,76].flatMap(v=>[t-v*d,t+v*d]);
 const O=[35,59,65,79].flatMap(v=>[t-v*d,t+v*d]);
 if(E.concat(O).some(j=>reserved.has(j)))throw Error('not free');
 const old=rem.slice();
 for(const j of E)put(j,1);
 for(const j of O)put(j,-1);
 if(rem.slice(0,4).some((v,j)=>v!==old[j])||old[4]-rem[4]!==221n**4n)
  throw Error('wrong jet');
 repairs+=16;
}
```
Change only the final expected count for result[1].repairs to 1458. The other board is unaffected.
