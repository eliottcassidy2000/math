# The two sixty-state elliptic factors are isometric, but global reversal can retain detours

**Exact finite result for the level-11 orientation board at price 1.** This combines [the pair-distance product](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md), [the signed-corner replay](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md), and [the interval detour proof](https://github.com/eliottcassidy2000/math/blob/7b539e8672e5e311c9bfa4f3479c811f7db8d51e/research/cauchy-elliptic-optimal-interval-reconfiguration.md). The sectors P and Q have identical entire pair-distance polynomials, not just identical variance. There is an isometry commuting with complementation and preserving the one-register move graph.

## The change of coordinates

On each doubling anti-cycle take the one-defect words in the order of their indices

    0,2,4,…,18,1,3,5,…,19

in the archived list (defect position first, then first sign 0 or 1). Each sequence is a 20-cycle by one-bit changes and complementation shifts the coordinate by ten. For the joint corner, call the two indices in this cyclic order u,v (mod 20). Exactly the pairs with v−u=15,16,17 mod 20 survive. This identifies their one-bit move graph with the interval graph by sending (u,v) to the interval [u,u+ell) where ell=v−u−6 is 9, 10 or 11.

However, that first graph identification does not respect complementation on the twins. The length-ten intervals are the cycle of degree-four hubs. Each edge of that hub cycle is subdivided by two distinct degree-two vertices, giving a diamond. For a length-nine vertex its diamond has index u; for a length-eleven vertex its diamond has index u+1. Swap the two twins at diamond indices 10 through 19. Now the map intertwines reversal: the corner sends each twin to the same type at its antipodal diamond, while the interval complement swaps types. This half-cycle gauge compensates exactly. Both one-bit graphs have identical exceptions to Hamming geodesicity: a vertex versus the complement of its sibling, and only those pairs, have Hamming distance 18 and path length 20. Thus the corrected graph map is also an isometry for the physical Hamming metric.

## Replay of the isometry

The following reconstructs both anti-cycles and compares all 3,600 ordered pairs; it checks the signed map directly, without assuming its metric behavior.

~~~js
const edges=[1,3].map((d,k)=>Array.from({length:20},(_,i)=>{
  const a=i%2,b=i>>1;
  return [2*((b+(k?1:4))%10)+(a+d)%2,((a+d)>>1)&1];
}));
const cycles=[], seen=new Set();
for(let i=0;i<20;i++)if(!seen.has(i)){
  let v=[],j=i;
  while(!seen.has(j)){seen.add(j);v.push(j);j=edges[0][j][0];}
  cycles.push(v);
}
const assignments=c=>c.flatMap((_,defect)=>[0,1].map(first=>{
  let word=0,x=first;
  c.forEach((i,j)=>{word|=x<<i; x^=edges[0][i][1]^(j===defect?1:0);});
  return word;
}));
const order=[...Array.from({length:10},(_,i)=>2*i),...Array.from({length:10},(_,i)=>2*i+1)];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const mod=x=>(x+40)%20;
const words=[];
for(const [i,a] of assignments(cycles[0]).entries())for(const [j,b] of assignments(cycles[1]).entries()){
  const w=a|b, u=order.indexOf(i),v=order.indexOf(j), l=mod(v-u-6);
  const ok=edges[1].reduce((t,[k,s],z)=>t+(((w>>z)^(w>>k)^s)&1),0)===2;
  if(ok!==[9,10,11].includes(l))throw Error('strip');
  if(!ok)continue;
  let start=u,len=l,y=0;
  if(l!==10 && mod(u+(l===11))>=10){start=mod(u+(l===11?1:-1));len=20-l;}
  for(let t=0;t<len;t++)y|=1<<mod(start+t);
  words.push([w,y]);
}
if(words.length!==60||new Set(words.map(row=>row[1])).size!==60)throw Error('bijection');
for(const [a,b] of words)for(const [c,d] of words){
  if(pc(a^c)!==pc(b^d))throw Error('distance');
  if(pc(a^c)===20&&pc(b^d)!==20)throw Error('reversal');
}
~~~

## The global, not independently folded, move budget

A move changes exactly one independent optimum register bit in the product model. Price it by the actual number of changed arcs in units of |H| (a mixed-sector bit costs 3). This is not a rule permitting one unweighted physical arc flip in every factor. For labeled endpoints let X be their normalized arc Hamming distance and W the board's normalized arc count. Let b_+ count exceptional interval/corner factors in that representative pair and b_− count them with the second endpoint complemented globally. Every independent free-bit factor is geodesic, so the optimal-only weighted path has cost X+6b_+ before taking simultaneous reversal, and

    min(X+6b_+, W−X+6b_−)

after it. The resulting maximal excess over folded arc distance is 0,6,12,12 for H=G,C31,C5,trivial. For G (W=77) any exceptional lift costs at least 54 in raw arc distance, so the smaller lift cannot be exceptional. At each other level use exotic pairs in all available interval/corner factors and keep all free bits unchanged; the opposite lift then costs at least W−108, well above the path through the chosen representatives (W=385 for C31 with only one factor, 2387 for C5 and 11935 for trivial). Each factor by itself loses the detour on folding, yet the product retains it precisely because only one simultaneous reversal is allowed.

These are finite orientation-board statements, unrelated to determining rational rank or to elliptic-curve cryptographic group operations.
