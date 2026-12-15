# From Petersen to Hoffman–Singleton: the exact lasting pin cost jumps from two to six

Use the [hereditary Ferrers balance criterion](https://github.com/eliottcassidy2000/math/blob/372b5e2302452fd86cab0cd68c2914bd5361da43/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md): relative sheet counts stay within one after **all** future legal pins iff the remaining guard has no induced cycle of length divisible by three. For Petersen the sharp imposed pin budget is two if moved pins are allowed. In the degree-seven diameter-two Moore graph, the sharp budget is **six**, even allowing arbitrary mixtures of moved and unchanged pins. This is a fifty-slot extension of the guard model; the actual twelve-orbit sextic construction cannot house all fifty slots.

## The analytic 6-cycle count

In any degree-d diameter-two Moore graph on n=d²+1 vertices, an oriented nonbacktracking three-edge path closes uniquely to a pentagon by the unique common neighbor of its endpoints. The path cannot repeat a vertex by girth five, and those endpoints are not adjacent (no square). Thus there are n d(d−1)²/10 pentagons.

Likewise count oriented nonbacktracking four-edge paths. The endpoints are distinct. Subtract the n d(d−1)² paths closed by one edge in a pentagon. For each remaining path attach the unique common neighbor of its endpoints. That vertex is outside the path since identifying it with an internal vertex gives a triangle or square. Every resulting hexagon is induced, again by girth five. Each is counted twelve times, so the number is
```
#C₆ = n d(d−1)²(d−2)/12 .
```
This yields 0, 10 and 5250 in the pentagon, Petersen and Hoffman–Singleton respectively. The conditional degree-57 count formula needs no claim that a degree-57 Moore graph exists.

## The exact lower bound covers all mixed pins

Use the standard [pentagon–pentagram construction](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/JACO/Volume18_1/np3862514r41w675.fulltext.pdf) with row vertices P_(a,b) and Q_(c,d) over F₅. Link within P by b↔b±1, within Q by d↔d±2, and between them by d=b+ac. Number P as 5a+b and Q as 25+5c+d.

A legal set M of moved pins is independent and deletes N[M]. An unchanged pin deletes only its own site. To disprove five pins it suffices to check each independent M with k≤5, then ask if the remaining C₆s admit a hitting set of ≤5−k vertices. That last search is small and complete: choose any surviving hexagon, and branch over its six vertices, since any hitting set must choose one. At budget one intersect all surviving masks. The exact output is
```
moved pins k             0   1     2      3      4       5
independent M tested     1  50  1050  12250  88375  414750
M permitting a repair    0   0     0      0      0       0
 with ≤5−k unchanged
```
So at least six pins are necessary. This even allows unchanged candidates anywhere outside the already excluded set, and ignores higher 3-divisible cycles for the lower bound. With two legal moved pins, the same enumeration leaves exactly **600** induced hexagons, in contrast to none after two moved pins in Petersen.

## A forest witness shows sufficiency at six

Move the independent set {0,2,5,10,15,20}. The remaining eleven sites are
```
7,8,12,13,17,18,22,23,26,28,29.
```
They form a five-armed tree of length-two arms at center 28: the internal neighbors 8,13,18,23,26 lead to 7,12,17,22,29 respectively. A forest has no induced 3-divisible cycle, so this repairs **all** future pinning, not just the hexagon test. Each move may have any fixed nonzero color; colors do not alter which sites are deleted.

## Replay

```js
const n=50,d=7,bs=Array.from({length:n},(_,i)=>1n<<BigInt(i)),A=Array(n).fill(0n);
const add=(u,v)=>{A[u]|=bs[v];A[v]|=bs[u];};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const nb=A.map(x=>bs.map((b,i)=>x&b?i:-1).filter(i=>i>=0));
if(nb.some(x=>x.length!==d))throw "degree";
const M=new Map(bs.map((b,i)=>[b,i])),C=new Set;
for(let i=0;i<n;i++)for(const j of nb[i])for(const k of nb[j])if(k!==i)
for(const a of nb[k])if(a!==j)for(const b of nb[a])if(b!==k&&b!==i&&!(A[i]&bs[b])){
const c=M.get(A[i]&A[b]);if(c===undefined||[i,j,k,a,b].includes(c))throw [i,j,k,a,b,c];C.add(bs[i]|bs[j]|bs[k]|bs[a]|bs[b]|bs[c]);}

const N=A.map((a,i)=>a|bs[i]);const cs=[...C];let outs=[];
function can(S,budget,p){
 if(!S.length)return [];
 if(budget===0)return null;
 if(budget===1){let common=S[0];for(const v of S)common&=v;return common?[M.get(common&-common)]:null;}
 let one=S[0],t=one;
 while(t){let v=t&-t;t^=v;let z=can(S.filter(x=>!(x&v)),budget-1,p|v);if(z)return [M.get(v),...z]}
 return null;
}
for(let k=0;k<=5;k++){let nsets=0,found=null;
function go(ones,mask,s,next){
 if(found)return;
 if(ones.length===k){nsets++;let z=can(s,5-k,0n);if(z)found=[ones,z];return}
 for(let j=next;j<=50-(k-ones.length)&&!found;j++)if(!(bs[j]&mask))go([...ones,j],mask|N[j],s.filter(v=>!(v&N[j])),j+1);
}
go([],0n,cs,0);const r={k,nsets,found};outs.push(r);REPORT(r);
}
const six=[0,2,5,10,15,20], blocked=six.reduce((s,i)=>s|N[i],0n);
const free=bs.map((b,i)=>blocked&b?-1:i).filter(i=>i>=0);
REPORT({cycleCount:C.size,free,edges:free.flatMap(i=>free.filter(j=>j>i&&(A[i]&bs[j])).map(j=>[i,j]))});
return outs;
```

This is an imposed-pin bound; it does not give a six-query worst-case observing unknown colors, and it is not a substitute for the [optimal adaptive Petersen observer](https://github.com/eliottcassidy2000/math/blob/5de3d5066cad6c30d8363a32945e4357494cf20e/research/petersen-ferrers-optimally-adaptive-pin-cost.md). An adversarial observation can return unchanged every time, so the unchanged-only hitting problem is needed for any such observer.

## Closed-ball hexagon count for every diameter-two Moore degree

The one-move residual count also has an exact degree-only formula, independent of any coordinate replay. Put r=d(d−1)²(d−2)/2, the number of hexagons through each vertex of a degree-d diameter-two Moore graph. For that local count, consider a 4-edge path starting at a fixed vertex; there are d(d−1)³ paths, of which d(d−1)² close with an edge (the pentagon count through that vertex). Divide the remaining count by two for the two orientations of a hexagon started at the fixed vertex.

The sum of vertex–cycle incidences over N[v] is (d+1)r. A cycle through v is counted exactly three times, so subtract 2r. A cycle not through v can meet its neighbors at most twice, and if it meets two, they must be antipodal (girth five). For each such pair x,y of neighbors there are d−1 distinct length-three paths x→y, one for each first vertex other than v, with disjoint interiors: the path is completed by the unique common neighbor of that first vertex and y. A common internal vertex would either repeat that first/last edge or give a second common neighbor of x,y. Picking two of those paths gives exactly the repeated count for cycles avoiding v. It is therefore binom(d,2)binom(d−1,2)=r/2. In total the exact number of cycles meeting the closed ball is
```
(d − 3/2) r,
```
which gives 1 surviving cycle after one moved Petersen pin and 1785 after one moved Hoffman–Singleton pin. For any hypothetical degree-57 diameter-two Moore graph, its hexagon count alone would force at least ten imposed pins to obtain hereditary balance: even allowing every pin the maximum closed-ball coverage, fewer than ceil((d²+1)/(6(d−3/2))) cannot hit all hexagons. This is a conditional constraint, not evidence for existence.
