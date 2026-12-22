# Erdős #151: uniform private-hub extension, alternating path certificates and exact movable-edge budget

2026-12-22. This addresses uniform private-hub reinsertion in the isolated high-triangle collar. It is independent of the unresolved full degree-nine proof and applies to any four-port rooted link with <=4 nonport sites, cap four. The counts below refer to local frozen signs, not global legal recolorings.

## An exact path criterion
Let P be the four named independent ports of a deleted vertex after its high-neighbor root has also been deleted. Let T be its other exterior neighbors. Freeze edges in the reduced link; seek an extension assigning a common bit s to every P-spoke. For t in T set F_s={t: some adjacent port edge has frozen color s}. Such t must receive 1-s. The residual constraints in T are binary: a T-edge of color c forbids both endpoints c.

If T is bipartite, every single prescribed bit extends to a proper bipartition word, and this residual 2-CNF is satisfiable. By the unary pairwise Helly property of majority-closed relations, the uniform phase s fails iff some pair of vertices in F_s cannot both take 1-s. By the implication graph this is equivalent to an alternating odd-length path in T linking them whose first and last frozen edge color is 1-s. To see the implication test, infeasibility of two units occurs precisely when the closure of one forces the complement of the other (if their separate closures conflicted indirectly, reverse one implication chain by contraposition). An implication alternates the required bit on the next site, so its frozen edge colors alternate along its walk. A shortest implication path cannot revisit a physical site here: bipartite parity would force the same literal, giving a shorter path. Conversely such a path directly certifies the contradiction. When |T|<=4, T is triangle-free hence bipartite, and only lengths one and three can occur. This completely characterizes failure of the uniform private-hub phase by named P-T-T-P or P-T-T-T-T-P alternating chains.

If certain T edges are left freely recolorable, delete them from this test: after finding a spoke assignment, choose every free edge color opposite its equal endpoints if necessary. Thus a fixed free bank works for a frozen remainder exactly if one of the two polarities has no surviving alternating witness path. This is an exact hitting criterion with no assumptions about independent sign distributions.

## Adaptive recoloring cost: at most two, with exact equality
Only allow recolors of edges inside T, keep all P-T colors fixed. Give all T-spokes 1-s. This automatically satisfies every cross edge, and the cost to repair all same-color triangles equals the number of T edges of frozen color 1-s. Try both s. For |T|<=4, there are <=4 edges, so at most two recolors suffice.

More sharply the optimum equals two iff all these conditions hold:
- T is C4;
- the frozen T colors split 2+2;
- for each s, both endpoints of every edge of color 1-s are in F_s.
Necessity: unless first two conditions hold, one polarity has <=1 bad edge. If a bad edge at some polarity has a free endpoint outside F_s, flip that one T-spoke; it removes the bad edge and introduces no new bad edge (only one vertex receives s). This lowers that phase's cost to <=1. Sufficiency: when every bad edge is between forced sites, any solution of that uniform phase must recolor both. These arguments allow the other frozen edges to remain unchanged and cover arbitrary frozen link colors. Global legality of a recolor is a separate issue.

In the alternating C4 color pattern, all four T sites must lie in BOTH F_0,F_1. Under full link cap four, each T site already spends two degrees on its C4 and must have two P neighbors, one frozen 0 and one frozen 1. Each P has at most two T neighbors (triangle-freeness), so all four P have exactly two, necessarily an opposite pair of T. Consequently the only possible alternating-cost-two geometry is the full two-twin-pair C4 collar: exactly two P adjacent to one T shore and two adjacent to the other, every T vertex seeing one sign of each color from P. The adjacent-color 0011 pattern has the analogous two transition-site requirement and needs only six P-T incidences.

## Complete 93-type receipt
Regenerate the 75 hostile page-cap-four nine-site links from [Shannon's exact six-core atlas](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md). Root each at a degree-four site and canonicalize over permutations of its four ports and four other sites. There are 93 rooted types, 65,664 frozen signs. Allowing isolated padded sites is harmless.

- 55,328 signs have a uniform word already.
- 10,128 need exactly one adaptive T-edge recolor.
- 208 need exactly two, in only three rooted geometries; all satisfy the analytic equality test above. The three geometries, in the canonical coordinate order P=0..3,T=4..7, are:
```
P degrees      P-T edges                                   C4 colors requiring 2
2233           07 16 24 25 34 35                          adjacent: 8
2333           07 16 17 24 25 34 35                       adjacent: 24
3333           06 07 16 17 24 25 34 35                    adjacent: 144, alternating: 32
T edges in all three: 46 47 56 57
```
There were 86 originally empty four-port banks, included in the cost distribution. The exact optimum test uses both uniform phases and all 16 possible T-spoke words, requiring every P-T triangle to be safe and charging each bad T-edge once.

For a **preset T-edge bank**, selected before frozen colors are known, the minimum number of edges guaranteeing some uniform phase for every signing is: 84 rooted types need one, eight need two, ONE needs three. The third-level type is precisely the full twin-pair C4 collar above, and every three of its T edges work. Analytically any three free leave at most one frozen T edge, whose color can be chosen as the uniform port phase; then all remaining T edges can be colored uniformly. No two free suffice in the complete twin collar: give the two retained T edges opposite colors and make every T site forced in both phases by its two P edges. Either uniform phase then has an unmoveable monochromatic triangle. This is a sharp preset/adaptive distinction. It does not prove those edges are movable in a larger host.

## Replay given the atlas array H
```js
function pc(x){let n=0;while(x){x&=x-1;n++}return n}
function perms(A){if(!A.length)return [[]];return A.flatMap((x,i)=>perms(A.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
let roots=new Map;
for(let A of H)for(let u=0;u<9;u++)if(pc(A[u])===4){
 let P=[...A.keys()].filter(i=>A[u]>>i&1),T=[...A.keys()].filter(i=>i!==u&&!P.includes(i)),best=Infinity,bestE;
 for(let p of perms(P))for(let t of perms(T)){
  let V=p.concat(t),m=0,E=[];
  for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){m=m*2+(A[V[i]]>>V[j]&1);if(A[V[i]]>>V[j]&1)E.push([i,j])}
  if(m<best){best=m;bestE=E}
 }
 roots.set(best,bestE)
}
let total=0,costHist=[0,0,0],preset=[0,0,0,0],twoTypes=0;
for(let E of roots.values()){
 let bad=new Set,Tidx=E.map(([i],j)=>i>=4?j:-1).filter(j=>j>=0),two=0;
 for(let c=0;c<1<<E.length;c++){
  total++;let cost=99;
  for(let s=0;s<2;s++)for(let w=0;w<16;w++){
   let b=(s?15:0)|(w<<4),k=0,ok=true;
   for(let e=0;e<E.length;e++){let[i,j]=E[e];if((b>>i&1)===(b>>j&1)&&(b>>i&1)===(c>>e&1)){if(i<4){ok=false;break}else k++}}
   if(ok)cost=Math.min(cost,k)
  }
  if(cost>2)throw Error('cost');
  costHist[cost]++;if(cost)bad.add(c);if(cost===2)two++;
  let F=[0,0],B=[0,0],count=[0,0];
  for(let e=0;e<E.length;e++){let[i,j]=E[e],z=c>>e&1;if(i<4)F[z]|=1<<(j-4);else{B[1-z]|=(1<<(i-4))|(1<<(j-4));count[z]++}}
  let crit=count[0]===2&&count[1]===2&&!(B[0]&~F[0])&&!(B[1]&~F[1]);
  if((cost===2)!==crit)throw Error('analytic gate')
 }
 if(two)twoTypes++;
 let min=Infinity,n=Tidx.length;
 for(let S=0;S<1<<n;S++){
  let ok=true;outer:for(let c of bad){
   for(let a=S;;a=(a-1)&S){let d=c;for(let j=0;j<n;j++)if(a>>j&1)d^=1<<Tidx[j];if(!bad.has(d))continue outer;if(!a)break}
   ok=false;break
  }
  if(ok)min=Math.min(min,pc(S))
 }
 preset[min]++
}
console.log({types:roots.size,total,costHist,preset,twoTypes})
```
Results (exact): types 93, total 65664, costHist [55328,10128,208], preset [0,84,8,1], twoTypes 3. The code's bad set contains exactly the signs without a uniform phase; a reserved edge can be freely assigned either color.

## Three archival bridges
- [March Lucas symmetric/ Fibonacci intrinsic open-vs-closed path taxonomy](https://github.com/eliottcassidy2000/math/commit/8610600f10592f0f84d3375246a3f91a37cc0cd0) suggests using the actual open alternating implication path, not counting cycles.
- [March meta-OCF independence polynomial of the flip graph](https://github.com/eliottcassidy2000/math/commit/78069e5df131424dc67258885ced4192647b27cb) motivates treating available flips as a separate object from frozen states.
- [March OCF-homology four-step path count at Paley and interval 7](https://github.com/eliottcassidy2000/math/commit/953acfd18479843e7240ac60b43fca616e570440) suggests retaining path length and shared-edge support, not only cycle counts.

The theorem locates the exact three-edge fixed-bank obstruction (an actual C4 twin collar) and the at-most-two adaptive escape. It does not justify arbitrary external edge recoloring in a global minimal counterexample; that is the next physical problem.
