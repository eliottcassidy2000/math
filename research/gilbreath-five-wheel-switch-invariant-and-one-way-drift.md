# The five-wheel: equal-return switches and one-way integer drift

Let odd prime endpoints above 16H+1 have half-gaps in [1,H], with successive absolute heights alternating a,b=a+c, where a>0 and c≥H/2. The conclusions also hold for an all-wheel admissible offset word. Assume **5∤a**. Then:

- If **5∤b**, the word has length at most **(12+o(1)) log H**. This adds the previously unresolved ratios b/a≡±1 mod 5 to the [±2 proof](https://github.com/eliottcassidy2000/math/blob/5d718afd380fb5a2dfb4ac7d119f5ab6626eaf7c/research/gilbreath-high-positive-plateau-mod3-two-rails.md).
- If **5|b**, put K=floor((H−b−1+9a)/(10a)). The word has length at most **(18+o(1))(1+K) log H**. Its potentially nonperiodic part is a one-way drift, not an unconstrained back-and-forth switch. In particular if a is a fixed positive fraction of H this case is logarithmic too.

The error terms depend only on H and tend to zero; O(1) boundary pieces are charged once per segment. The class 5|a (including both dominant cap-291 height pairs) is not covered, and neither is the prime-2 wall.

## Geometry common to the three charts

Pair the gaps across the b-steps, dropping at most one gap at either end. A pair ordered by bit e has low height x and high x+b, with the lower gap first when e=0. Its three endpoint residues are P, P+2x+2be, and Q=P+4x+2b; all must be nonzero modulo 5. The new state is (1-e,x±a,Q). Normalize x,P,b by multiplying by a inverse mod 5; a transition then witnesses the **same** physical ±a as its normalized ±1. The involution (x,P,b)↦(−x,−P,−b) handles negative normalized b.

For a recurring literal period of either four or eight gaps, or an eight-gap macroperiod with invariant return advance, the advance S is even and ≤16H. Its least odd prime p not dividing S is ≤(1+o(1)) log H by the product of the preceding primes. A complete blocked occurrence cannot be saved by a prime equal to p under the assumed starting bound, since p≤S+1. In a four-gap rail the earlier half-turn relation limits the largest allowed arc of period indices to (3/4)p+O(1), giving (3+o(1)) log H gaps. In each eight-gap case below one marked pair of offsets differs by S/4, so after normalizing by S modulo p, their shorter circular separation is at least (p−1)/4. This gives at most (6+o(1)) log H gaps. Both bounds include truncating a partial period at either end.

## b/a=±1: two word choices, one rigid return

The directed modular components for b/a=1 are six two-cycles and two seven-vertex components. Call the latter the two switches. A coarse directed path can see at most one switch and at most one two-cycle before and after it. To verify this, the cycle groups and all nontrivial arrows in their condensation are below. State xyz means e=x, low residue y, endpoint z.
```
A=(043,101)          B=(044,102)          C=(041,104)
D=(022,023,024,112,113,133,134)
E=(011,012,032,033,121,122,123)
F=(004,141)          G=(001,143)          J=(002,144)
C→D,E; D→F,A; E→B,F; G→D; J→E.
```
In E, every complete return at hub 122 is one of the four-pair loops
```
122 032 121 011 [122]
122 012 123 033 [122].
```
The face-reversal involution (e,x,P)↦(1-e,−x−b,−P) interchanges the switches. In integer low heights the two loops at the hub have respective lists (z,z+a,z,z−a) and (z,z−a,z,z+a). Each returns to the **same** physical low height and advances the prime origin by S=16z+8b. The endpoint after the first pair advances by S/4 in either loop. Thus regardless of the entire history of loop choices, the set of mandatory endpoints includes two arithmetic progressions with the same stride S and a relative offset S/4. The least missing prime test sees those endpoints without seeing the switch decisions. Inside a switch only a bounded prefix and suffix can avoid the hub. The total is one eight-gap cost and up to two four-gap costs, proving 12. The ±2 case already has up to two four-gap components and one literal eight-gap component, and does not require a switch.

## b/a=0: break one seam and price every wrap

There are two closed 12-state components, exchanged by (x,P)↦(−x,−P). In the first component choose the edge 141→032 as the marked seam. Deleting it leaves a chain of **four disjoint simple cycles** (two of length two and two of length four in pairs). A potential V assigns the integer correction:
```
032:0, 124:-1, 012:-2, 101:-3, 102:-3, 041:-4,
132:-5, 024:-6, 112:-7, 001:-8, 002:-8, 141:-9.
```
For every ordinary edge, its signed ±1 equals V(next)−V(now). At the seam it equals V(next)−V(now)−10. Thus after k crossings, x_final−x_initial=a(V_final−V_initial−10k), and k≤K because the available x interval length is H−b−1 and the potential range is 9. The other sector has opposite drift, but a path cannot switch sectors. The ordinary chain's literal four-pair cycles have ordered lows (z,z+a,z,z−a) up to rotation and sign reversal; some pair with low z therefore has the invariant offset S/4. One seam-free segment visits each simple cycle at most once, and pays two cost-3 and two cost-6 bounds, for 18 total. Splitting at the marked edge gives at most 1+K segments.

## Finite graph replay and archive transfers

The state census is small enough to reproduce directly. Compute strongly connected components by mutual reachability and list all simple cycles by starting at their smallest label:
```js
const m=x=>(x%5+5)%5;
function graph(b){
 const A={};
 for(const e of [0,1])for(let x=0;x<5;x++)for(let P=1;P<5;P++){
  const ok=(e,x,P)=>P&&m(P+2*x+2*b*e)&&m(P+4*x+2*b);
  if(!ok(e,x,P))continue;
  const Q=m(P+4*x+2*b);
  A[`${e}${x}${P}`]=[m(x+1),m(x-1)].filter(y=>ok(1-e,y,Q)).map(y=>`${1-e}${y}${Q}`);
 }
 return A;
}
function closed(A){
 const reach=s=>{const V=new Set([s]);for(const t of V)for(const z of A[t])V.add(z);return V;};
 const C=[];for(const s of Object.keys(A))if(!C.some(F=>F.includes(s)))C.push([...reach(s)].filter(t=>reach(t).has(s)).sort());return C;
}
const A=graph(0),C=closed(A),V={"032":0,"124":-1,"012":-2,"101":-3,"102":-3,"041":-4,"132":-5,"024":-6,"112":-7,"001":-8,"002":-8,"141":-9};
// JavaScript object keys with leading zero are strings:
if(C.map(c=>c.length).join()!=="12,12")throw Error("sectors");
for(const s of Object.keys(V))for(const t of A[s]){
 const d=m(+t[1]-+s[1])===1?1:-1;
 if(d!==V[t]-V[s]-(s==="141"&&t==="032"?10:0))throw Error("potential");
}
const F=Object.fromEntries(Object.keys(V).map(s=>[s,A[s].filter(t=>!(s==="141"&&t==="032"))]));
if(closed(F).map(c=>c.length).sort().join()!=="2,2,4,4")throw Error("zero-drift chain");
if(closed(graph(1)).map(c=>c.length).sort().join()!=="2,2,2,2,2,2,7,7")throw Error("switches");
```
The [clock-versus-cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) suggests charging the integral return defect even when the modular period closes. [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggests retaining which physical seam carries the hidden digit; here one marked edge suffices. The [prime-ending reference flow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) suggests keeping a named recurrent endpoint and then its guaranteed quarter-turn companion. These are transfers of the method, not identifications of the underlying objects.
