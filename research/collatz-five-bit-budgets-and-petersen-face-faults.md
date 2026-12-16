# The three-to-five read transition, and what a dodecahedral lift changes

## Independent physical reads: exact two-error budget

Start with [the published one-error hidden-scale model](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md). There are G disjoint bands. The strengthened model has three A-only bits, two B-only bits, and five common locator bits per band. Exactly one band is active; each bit differs from the known background only on the indicated class(es) in its own band. Distinct bits can have the same Boolean function; no physical bit can be reread. The task is to decide A versus B, allowing two arbitrary bad reports. **The fixed budget is 5G. The adaptive budget is 5 for G=1, 8 for G=2, and 3G for G≥3.** This specifies new physical requirements, not a claim that the current Collatz aperture has them. In fact the current aperture has only three class-differing bits and cannot correct two errors.

Same-band A,B differ in exactly five bits, forcing all five per band in a fixed bank. Across two bands, A takes three deviations and B two deviations, so the same bank has cross-class minimum distance five. All-zero adaptive replies require eliminating one class across every band; that costs at least three deviations queried per band, hence 3G. The G=1 bound is five directly.

For G≥4, scan three locators in one band. Three zeros discard it and leave the original problem with G−1 bands. Otherwise finish the five locator reports: the majority tells whether that is the active band even after two errors. If active, five class bits suffice, for a total of ten. If not, the initial positive reply spent one error. Use the original one-error budget on the other G−1 bands, ignoring spare class bits and locators. The total is at most 5+2(G−1)≤3G. The G=3 base is the exact certificate below, along with G=2. The G=2 lower bound still holds when each band has arbitrarily many extra locators (a depth-seven algorithm could not use more than seven per band).

For e errors, e+1 A-only bits and e B-only bits give the exact fixed tariff (2e+1)G and all-zero lower bound (e+1)G. With 2e+1 locators the screening argument also gives adaptive (e+1)G+O_e(1): scan e+1, finish the locator bank only on a positive branch, and on a rejected band charge at least one spent error. Induct on e for these rejected branches and on G for all-zero scans, absorbing the finitely many small G into the constant. No sharp small-budget formula is claimed for e≥3.

## Shared edge faults: a different answer from the sphere and its quotient

The archive's [Berggren/Platonic/Petersen dictionary](https://github.com/eliottcassidy2000/math/blob/f4f1133ff859e5e3057b8a4169b17e9a953f49cc/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) already separates the ternary leg-swap tree, the five spherical symbols, and the two six-face atlases of Petersen. Use the atlas, not the coincidence in counts. Assign a binary label to each geometric edge and read each face's boundary parity. Flipping one edge flips exactly its two incident face checks. Thus the relative distance between lifts of face syndromes 0 and {u,v}, measured in underlying flipped edges, is exactly the distance between u and v in the dual graph: any joining path works, and every edge set with just these two odd vertices contains such a path.

* On the Petersen projective atlas the dual is K6; every two-face break is one physical edge fault from clean. One error already makes a clean/pair decision ambiguous, regardless of how many times face parities are read.
* On the dodecahedral sphere the dual is the icosahedral graph. Distances between distinct face centers are 1, 2, 3, with distance 3 precisely for antipodes. For example, around an icosahedral vertex the breadth shells are one pole, its five neighbors, the other five ring vertices, and the opposite pole. Thus the face-pair promise corrects one edge fault **exactly for antipodal pairs**, even if only the received face parities are retained: two error patterns with at most one edge each cannot differ by a chain of minimum size three, while distance one or two never does. No pair corrects two such faults. Here error correction means classifying the *underlying edge word after its corruption* using the available edge word. If only the corrupted face parity vector is retained, this does not in general preserve the edge-distance decoder. For clean versus one of several allowed pairs the minimum over their dual distances is the criterion.

So lifting the atlas supplies real spatial separation, but it does not manufacture five *independent* distinguishing read positions. The lift's two sheets and the algorithm's five-bit distance are different resources.

## Rooted Moore geometry: how many pentagons are independent?

In a diameter-two Moore graph of degree k≥2, the distance-two neighborhood of a root splits into k branches with k−1 second-layer vertices apiece. For each pair of branches the edges across those second layers are a perfect matching: a second-layer vertex has k−1 neighbors beyond its parent, cannot use its own branch or the first layer without a triangle or square, and can send at most one edge into any other branch without a square. A matching edge closes one rooted pentagon. The degree-two graph therefore has one rooted pentagon; the cubic graph has six, but they are not six independent checks. At most floor(k/2) rooted pentagons can be edge-disjoint because each consumes two root edges. Choosing disjoint branch pairs attains the bound. The smallest edge set meeting *all* rooted pentagons has k−1 edges: all but one root edge suffice; if two root edges survive, their branch pair alone supplies k−1 paths sharing no nonroot edges. In particular Petersen packs one rooted pentagon but needs two faults to hit every rooted pentagon. This is a different distinction from the fork count in the Berggren tree, and from faces of a single Petersen atlas. It applies conditionally at degree 57 and does not decide existence.

## Small exact replay for the independent-read model

```js
function budget(g,e,L=2*e+1){
 const all=(1<<(2*g))-1, cls=Array.from({length:g},(_,i)=>1<<(2*i)).reduce((a,b)=>a|b,0);
 const Q=[], N=[];
 for(let i=0;i<g;i++){const a=1<<(2*i),b=a<<1;Q.push(a,b,a|b);N.push(e+1,e,L);}
 function seek(depth){
 const memo=new Map();
 function go(ls,d,n){
   const z=ls.reduce((a,b)=>a|b,0);
   if(!(z&cls)||!(z&(all^cls)))return true;if(!d)return false;
   const key=d+":"+Array.from({length:g},(_,i)=>[...ls.map(v=>(v>>(2*i))&3),...n.slice(3*i,3*i+3)].join("")).sort().join(",");
   if(memo.has(key))return memo.get(key);
   for(let i=0;i<Q.length;i++)if(n[i] && (Q[i]&z) && ((all^Q[i])&z)){
    const other=all^Q[i];n[i]--;
    const yes=go(ls.map((v,j)=>(v&Q[i])|((ls[j-1]??0)&other)),d-1,n);
    const ok=yes&&go(ls.map((v,j)=>(v&other)|((ls[j-1]??0)&Q[i])),d-1,n);
    n[i]++;if(ok){memo.set(key,true);return true;}
   }
   memo.set(key,false);return false;
 }
 return go([all,...Array(e).fill(0)],depth,N.slice());
 }
 for(let d=Math.max((e+1)*g,2*e+1);d<=g*(2*e+1);d++) if(seek(d)) return d;
}
const ans=[1,2,3].map(g=>[g,budget(g,1),budget(g,2)]); if(JSON.stringify(ans)!=="[[1,3,5],[2,5,8],[3,6,9]]"||budget(2,2,7)!==8)throw Error("budget");console.log(ans);
```
