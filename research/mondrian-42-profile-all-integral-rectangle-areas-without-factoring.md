# All integer rectangular areas of the published 42-piece Mondrian profile

The [two-terminal divisor law](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md) gives the smallest perfect rectangle of the published marked profile. It also leads to an exact **entire area spectrum** for this profile: all multiples of 860606208000 are possible **except the first and the third**. For every admissible multiplier M, construct a perfect rectangle by leaving the primitive width 381150 unchanged and multiplying the primitive height 2257920 by M. This works with binary M and no factoring.

## Endpoint test for any supplied prototype

Let (a_i,b_i) be the integer dimensions in the primitive width/height grid, with distinct oriented widths, common tile area T=a_i b_i, and total primitive area A_0=kT. The primitive grid itself need not be noncongruent after forgetting orientation. At prescribed area A=A_0 M the integral ports are stretches (M/d,d), d a divisor of M. By the swapped-side criterion, a collision occurs iff
    d²/M ∈ R,     R := { a_i a_j/T : i<j }.
Define R_+=R∩Z_(>0) and R_-={m∈Z_(>0):1/m∈R}. The height-only stretch (d=M) fails iff M∈R_+; the width-only stretch (d=1) fails iff M∈R_-. A search for a *nontrivial* divisor can be necessary only in the explicitly computable finite set R_+∩R_-. In particular, for a single fixed prototype an arbitrary large area multiplier cannot encode a hard divisor search via these endpoint failures. This is consistent with the [abstract blocked-divisor decision/search split](https://github.com/eliottcassidy2000/math/blob/dc7b246fc0545859cdcbd732e3d9478af9da1a5c/research/heraclitus_mondrian_divisor_ports_decision_without_factorization.md); arbitrary abstract lists need not be collision lists from one prototype.

For the 42-piece profile, T=20490624000. Exact pair enumeration gives R_+={1,3}, and both reciprocals 1 and 1/3 occur. For M=1 and M=3 there are no intermediate divisors, so every port fails. The three collisions at M=1 were already known. At M=3 the height-only stretch collides on pairs (28,42),(29,39),(31,34); width-only collides on (5,29),(8,28), using the published rectangle order. For all other M, d=M is a certificate. This is a statement about rectangular aspect at fixed total area, not a new square tiling or P=NP.

```javascript
const w=[17325,33075,34650,35840,36750,38500,39424,40425,42000,42240,42350,44000,46200,46464,48400,50400,52800,55440,56320,58080,61952,67200,73920,76800,84480,98560,108416,168960,185856,201600,221760,252000,264000,277200,290400,294000,308000,323400,330750,338800,346500,363825].map(BigInt);
const T=381150n*2257920n/42n,RP=new Set(),RM=new Set(),P3=[],M3=[];
for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++){
 const a=w[i]*w[j];
 if(a%T===0n)RP.add(a/T);
 if(T%a===0n)RM.add(T/a);
 if(a===3n*T)P3.push([i+1,j+1]);
 if(3n*a===T)M3.push([i+1,j+1]);
}
if([...RP].join()!=="1,3"||!RM.has(1n)||!RM.has(3n))throw Error("endpoint spectrum");
if(JSON.stringify(P3)!=="[[28,42],[29,39],[31,34]]"||
   JSON.stringify(M3)!=="[[5,29],[8,28]]")throw Error("collision list");
```

The [planar-flow atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/planar-flow-replaces-second-mondrian-seam-register.md) supplies the separation between finding a prototype and extracting its marked dimensions. [Named seam color fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/critical-color-polytope-versus-named-seam.md) motivate distinguishing the two endpoints, and [common crown budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) suggest intersecting reciprocal tests on this same prototype rather than combining collisions from independently chosen profiles.
