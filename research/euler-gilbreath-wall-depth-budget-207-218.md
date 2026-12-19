# Pricing the depths inside the sharp 27-site Gilbreath menu

The [27 indispensable coordinates](https://github.com/eliottcassidy2000/math/blob/01e5ad19870c3b539127656de18e8a9a15394b16/research/gilbreath-wall-only-27-exceptions-sharp.md) fix the minimum number of upgraded sites for the wall through row 81, but not their individual depths. Allow any depth from the default 2 up to its prescribed value at each of the 53 menu sites; charge d−2 at depth d. The published 27-site schedule costs 220. Two of its depths can be lowered by one: (row 22, column 6) from 9 to 8 and (row 24, column 4) from 11 to 10. This costs **218**, still certifies the wall through 81, and is coordinatewise minimal: lowering any one of its nondefault depths by one makes it fail. It triggers 137 nonsingleton cone calls rather than the original 127, so depth charge and runtime proxy are not monotone together.

For a lower bound, relax each indispensable site's depth separately with all 52 other menu sites at full strength. By pointwise monotonicity these separate thresholds are necessary for every passing schedule. They equal the original prescribed depths except (21,7): 3 instead of 8; (22,6): 6 instead of 9; (24,4): 6 instead of 11. Their costs sum to 207. But the vector of these minimum separate depths, with every other site at default, fails at row 29 with a supported 8. Since every other upgrade has strictly positive cost, 207 is impossible: the minimum total charge is **between 208 and 218**. These statements concern the wall through 81; the lighter schedule is not claimed to give the complete panel certificate.

Replay: insert after `const check=prepare(15)` in the [27-site program](https://github.com/eliottcassidy2000/math/blob/2e8287aba969ee5c23f11236cc4e2f68f1358af6/04-computation/gilbreath-wall-only-27-cone-replay.js):
~~~js
const charge=A=>A.reduce((s,x)=>s+x[2]-2,0);
const trim=keep.map(([t,i,d])=>[t,i,d-Number(t===22&&i===6||t===24&&i===4)]);
if(charge(keep)!==220||charge(trim)!==218||check(trim).trials!==137)throw Error("upper");
for(let i=0;i<trim.length;i++){
 let A=trim.map(x=>x.slice());A[i][2]--;
 if(check(A).t===81)throw Error("not locally minimal");
}
const separate=[];
for(const [t,i,d] of keep){
 let k=d-1;
 for(;k>=2;k--){
  const A=menu.map(x=>x[0]===t&&x[1]===i?[t,i,k]:x);
  if(check(A).t!==81)break;
 }
 separate.push([t,i,k+1]);
}
const lower=check(separate);
if(charge(separate)!==207||lower.fail!==29||lower.v!==8)throw Error("lower");
~~~
This is a finite budget comparison with supplied colors, not a bound for the infinite conjecture.