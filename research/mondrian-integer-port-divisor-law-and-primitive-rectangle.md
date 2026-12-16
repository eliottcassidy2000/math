# A complete integer port law for two-terminal Mondrian modules

[The two-terminal compilation](https://github.com/eliottcassidy2000/math/blob/7a21104a54ef853ed4909b9de4b5ea2ade8ec353/research/mondrian-two-terminal-area-compilation-and-rational-lifts.md) keeps the area of an inserted module in the exterior graph and keeps its normalized shape for expansion. The exact remaining integer test is a **marked divisor split**, not another geometric search.

Fix a unit-square rational prototype with \(k>1\) equal-area pairwise noncongruent tiles. Let \(D_h,D_w\) be the lcms of its normalized vertical and horizontal coordinate denominators. Prescribe total physical module area \(A\in\mathbb Z_{>0}\), with the two axes labelled, integer boundary coordinates, and free positive port height \(H\) and width \(W\). Then the possible **integer** expansions before the noncongruence recheck are exactly
\[
 H=D_h d,\qquad W=D_w M/d,\qquad
 M=A/(D_hD_w),\qquad d\mid M.
\]
If \(M\) is not a positive integer there is no expansion. Indeed the integer boundary fixes the origin shift and the integer condition for every level is precisely \(D_h\mid H,D_w\mid W\). Also \(HW=A\). Equivalently the extra prime valuation \(v_p(M)\) is split arbitrarily between the two named axes, with no cancellation of the mandatory factors. The lcm of widths' denominators equals the lcm of the corresponding level denominators: to any marked side, choose a generic strip crossing that side and sum the widths from the boundary to it. The reverse direction is by taking differences. Heights have the same property on the other axis.

After expansion, no two heights coincide since the prototype has equal areas and pairwise different dimensions. A new pair can therefore become congruent only by swapping its sides. If the two prototype heights are \(r_i,r_j\), this happens exactly at
\[
             H^2r_i r_j=A/k .
\]
This follows because the common physical tile area is \(A/k\); a swapped pair has product of heights equal to that area. Each pair rules out at most one positive \(H\). Hence the exact count of perfect expansions at fixed area is \(\tau(M)\) minus the number of **distinct** ruled-out divisors \(d\). In particular \(\tau(M)>\binom{k}{2}\) guarantees some admissible aspect when the ports are free. If the outer solve has already pinned \(H\), there is just the one candidate divisor; this local result does not give an adjustable scale inside a prescribed outer layout. For interactions with other modules, the same marked dimensions still have to be compared across modules.

## The 42-piece prototype

The [axis gcd computation](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md) gives \(D_w=381150,D_h=2257920\), by reducing the coordinates of the [pinned Lean table](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean) independently by 3584 and 605. At \(M=1\), the primitive integer rectangle has three congruent tile pairs. For \(M=2\), doubling width leaves one collision but doubling height leaves none. Thus the smallest-area noncongruent **rectangle with this same marked prototype** has width **381150**, height **4515840**, area **1721212416000**, and tile area **40981248000**. This is not a record claim across different prototypes, and does not shrink the published square: changing the aspect ratio is essential.

~~~js
const w=381150,h=2257920;
const C=[[17325,1182720],[33075,619520],[34650,591360],[35840,571725],[36750,557568],[38500,532224],[39424,519750],[40425,506880],[42000,487872],[42240,485100],[42350,483840],[44000,465696],[46200,443520],[46464,441000],[48400,423360],[50400,406560],[52800,388080],[55440,369600],[56320,363825],[58080,352800],[61952,330750],[67200,304920],[73920,277200],[76800,266805],[84480,242550],[98560,207900],[108416,189000],[168960,121275],[185856,110250],[201600,101640],[221760,92400],[252000,81312],[264000,77616],[277200,73920],[290400,70560],[294000,69696],[308000,66528],[323400,63360],[330750,61952],[338800,60480],[346500,59136],[363825,56320]];
function collisions(u,v){
 const M=new Map();
 C.forEach(([a,b],i)=>{const key=[u*a,v*b].sort((x,y)=>x-y).join();
   if(!M.has(key))M.set(key,[]); M.get(key).push(i+1);});
 return [...M.values()].filter(L=>L.length>1);
}
if(JSON.stringify(collisions(1,1))!=='[[19,42],[21,39],[23,34]]' ||
   JSON.stringify(collisions(2,1))!=='[[13,31]]' || collisions(1,2).length ||
   2*w*h!==1721212416000 || 2*w*h/42!==40981248000)
  throw Error('port profile certificate');
~~~
