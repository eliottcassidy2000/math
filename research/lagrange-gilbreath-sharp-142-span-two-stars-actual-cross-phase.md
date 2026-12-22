# Sharp span 142 for two internally joined reversed stars, with actual cross-component prime phase

**PROVED finite geometry and two exact consecutive-prime realizations.** The [six-vertex two-star bank](https://github.com/eliottcassidy2000/math/blob/8ceb45472e87543ac7d84df0f1c3744e7f9d7d86/research/lagrange-gilbreath-cross-component-optimal-mixed-tree-banks.md) has cross-component optimal pairs. This is a different common tree from [Hadamard's sharp span-140 mixed path](https://github.com/eliottcassidy2000/math/blob/e6b973951160742079dc06b5e77f2c51f87fa2dc/research/hadamard-gilbreath-mixed-path-140-sharp-span.md), whose first actual vertex was [found by Shannon](https://github.com/eliottcassidy2000/math/blob/c4ee5edf9cb29f992681b73c1870ab7ea40ab650/research/shannon-gilbreath-140-span-mixed-path-zero-insertion-witness.md).

## Unique minimum-span geometry in the ordered CRT class

Take the fixed anchor 0, then nine further slots, of which four are fixed multiples of 14 and five are ordered, pairwise nonoverlapping binary offset slots. Fixed slots occupy residue 0 mod 7 and five distinct residues mod 11. The remaining 6 residue vertices on each chart are identified by a bijection. The graph must be precisely two flipped 3-vertex stars joined by an unchanged center-center bridge; all 32 tapes must be admissible.

The minimum even span is **142**, with one physical template:
```
0,{12,18},28,{30,40},42,{52,58},70,{82,106},112,{118,142}.
```
The mapping from 1,2,3,4,5,6 mod7 to mod11 is (5,8,3,1,7,10). Flipped edges are 2–3,2–6,5–1,5–4; unchanged edge is 2–5. The 32 tapes have 144 allowed (tape,start phase mod77) incidences. All tapes are admissible at 2 (even offsets), 3 and 5 (exact mask propagation), 7 and 11 (trees), and at every p≥13 because there are only ten selected positions.

Completeness for every span ≤152 follows from unique CRT even representatives modulo154. Enumerate four fixed nonzero multiples of 14, reject coincident mod11 loops or already-full mod3/5, and take every 6! bijection of the remaining labels. Choose unordered centers (15 choices) and the two leaves at the first center (6 choices), so 90 signed trees. Convert the five named edges back to their two even CRT addresses; reject any address outside the bound or overlapping slot intervals. For each of 3,5 propagate all possible partial coverage masks, rejecting the moment the full mask is reachable. Search results: 2,851,200 signed chart assignments examined after loop filtering; 556 geometrically ordered, exactly one fully admissible. This proves minimality and uniqueness within the specified class, because any smaller template would have appeared in the scan.

## Two actual vertices, one genuinely cross-component

Mask 3, start **64,325,009,209**, phase 76 mod77:
```
0,18,28,40,42,52,70,82,112,118
```
The half-gap word is (9,5,6,1,5,9,6,15,3), apex 0. Its missing residues are p7=1 and q11=1, i.e. named pair (1,4), within the second flipped component.

Mask 0, start **131,138,783,821**, phase 45 mod77:
```
0,12,28,30,42,52,70,82,112,118
```
The half-gap word is (6,8,1,6,5,9,6,15,3), apex 1. Its missing residues are p7=4 and q11=10, hence named pair **(4,6)**, crossing the two flipped components. Both starts produce exactly ten consecutive primes, not ten selected primes with skipped intermediate ones. Each whole 119-position interval was independently trial-division checked. The cross-component phase is one of the actual admissible pairs; it does not prove that the entire local optimal-bank requirement is forced by prime windows.

For search, use the literal small-prime wheel through23, presieve selected offsets through1000; candidate tuples use integer modular exponentiation and the exact verification below is separate. Mask3 search found 17 designated tuples before the first zero-insertion hit, at 21,590,405 wheel candidates. Mask0 restricted to cross phases 34,41,45,52 found 16 designated tuples at 21,396,707 candidates before a zero-insertion witness. These are first hits in those searches, not absolute minima for all possible templates. A further same-phase test mask21 phase76 (apex2) through 10^12 found ten designated tuples and no zero-insertion; best start205080618511 with one intervening prime offset118. Thus the stronger same-phase integer-apex ambiguity has not been certified here.

## Full finite geometry and independent actual replay

```js
const H=152,CRT=Array.from({length:7},()=>Array(11).fill(-1));for(let x=0;x<=H;x+=2)CRT[x%7][x%11]=x;
function* comb(A,k,i=0,acc=[]){if(!k){yield acc.slice();return}for(let j=i;j<=A.length-k;j++){acc.push(A[j]);yield* comb(A,k-1,j+1,acc);acc.pop()}}
function* perm(A){if(!A.length){yield [];return}for(let i=0;i<A.length;i++)for(let p of perm(A.filter((_,j)=>i!==j)))yield[A[i],...p]}
let min=Infinity,solutions=new Map,allSol=0,test=0,goodGeom=0;
const P=[1,2,3,4,5,6],shapes=[];for(let [a,b] of comb(P,2))for(let X of comb(P.filter(x=>x!==a&&x!==b),2)){let Y=P.filter(x=>x!==a&&x!==b&&!X.includes(x));shapes.push([[a,b,0],...X.map(x=>[a,x,1]),...Y.map(x=>[b,x,1])])}
for(let F of comb(Array.from({length:10},(_,i)=>14*(i+1)).filter(x=>x<=H),4)){
 let fixed=[0,...F],q=new Set(fixed.map(x=>x%11));if(q.size!==5)continue;
 if([3,5].some(p=>new Set(fixed.map(x=>x%p)).size===p))continue;
 let Q=Array.from({length:11},(_,i)=>i).filter(x=>!q.has(x));
 for(let m0 of perm(Q)){let m=[null,...m0];for(let E of shapes){test++;
 let t=E.map(([a,b,f])=>f?[CRT[a][m[b]],CRT[b][m[a]]]:[CRT[a][m[a]],CRT[b][m[b]]]);if(t.flat().includes(-1))continue;
 let slots=fixed.map(x=>[x]).concat(t.map(x=>x.sort((a,b)=>a-b))).sort((a,b)=>a[0]-b[0]);let span=slots.at(-1).at(-1);if(slots.some((x,i)=>i&&slots[i-1].at(-1)>=x[0]))continue;goodGeom++;
 let ok=true;for(let p of [3,5]){let M=new Set([0]);for(let S of slots){let N=new Set;for(let x of M)for(let y of S)N.add(x|(1<<(y%p)));M=N;if(M.has((1<<p)-1)){ok=false;break}}if(!ok)break}
 if(!ok)continue;allSol++;if(span<min){min=span;solutions.clear()}if(span===min)solutions.set(slots.map(x=>x.join("/")).join(","),{slots,E,m});
 }}}
if(test!==2851200||goodGeom!==556||allSol!==1||min!==142||solutions.size!==1)throw Error("geometry");
const S=[...solutions.values()][0].slots;let incid=0;for(let k=0;k<32;k++){let j=0,a=S.map(s=>s.length===1?s[0]:s[k>>j++&1]);incid+=Array.from({length:77},(_,r)=>r).filter(r=>a.every(x=>(x+r)%7&&(x+r)%11)).length;}
if(incid!==144)throw Error("incidence");
let W=[[3,64325009209,76,0],[0,131138783821,45,1]],N=Math.floor(Math.sqrt(Math.max(...W.map(x=>x[1]+142))))+1,b=new Uint8Array(N+1),ps=[];
for(let p=2;p<=N;p++)if(!b[p]){ps.push(p);for(let j=p*p;j<=N;j+=p)b[j]=1}
for(let [k,n,phase,apex] of W){let j=0,a=S.map(s=>s.length===1?s[0]:s[k>>j++&1]),actual=[];
 for(let x=n;x<=n+a.at(-1);x++){let prime=true;for(let p of ps){if(p*p>x)break;if(x%p===0){prime=false;break}}if(prime)actual.push(x-n);}
 if(actual.join()!==a.join()||n%77!==phase)throw Error("prime witness");
 let g=a.slice(1).map((x,i)=>(x-a[i])/2);while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));if(g[0]!==apex)throw Error("apex");
}
```

## Three archive mechanisms

- [Five-site Fermat lifts and labelled icosahedral moves](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/five_site_fermat_lifts_20261203/GEOMETRY.md) retains the site attached to a four-arc move. Here the cross missing pair (4,6), invisible if components are quotiented without names, is realized by actual primes.
- [Complete affine spectrum of the 24-piece Mondrian rectangle](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/heraclitus_mondrian24_complete_affine_spectrum.md) converts geometric clashes to an exact finite forbidden-coordinate table. Here even CRT representatives and interval disjointness make a similarly exact layout search, with no continuous approximation.
- [Height-25 compensating flips on two marked tournament tiles](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/h25_children_f1_hecke_20261130/GEOMETRY.md) distinguishes the same local tile inventory from the effect of the joining arc. Here matching the unchanged edge between centers, rather than between leaves, changes both the sharp span and the cross-component phase structure.

The current evidence is two actual vertices, not the full 32-tape/144-incidence cube. Gilbreath leading-one and uniform prime-gap estimates are unproved.
