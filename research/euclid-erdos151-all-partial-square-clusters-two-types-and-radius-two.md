# Classification of square clusters in partial pinches; mixed radius two
 
In the reduced degree-nine K4-free counterexample geometry, let H be the simple triangle-free graph of normalized triangular modules, with one edge for a shared corner and a private leaf stub for each missing corner. Let B be the noncubic modules, P=sum(3-deg v) on B. **Every square-connected cluster is either a singleton with at least two private corners (exactly two must be opposite), or a K2,3 with all three degree-two ports private.** The latter is an entire connected component, by degree saturation. Consequently each square contains at least two B vertices and every vertex on a square has depth at most one from B. Moreover E2 is empty, and N≤floor(13P/3), even in mixed square-containing components. Necessary reduced-case structure, not unrestricted Erdős #151.
 
## Exact partial collar census
 
Use [the verified ten-type closure](https://github.com/eliottcassidy2000/math/blob/85c41ed6f970f3e46fca708990d0b9e87aba9fc1/research/hardy-erdos151-fully-pinched-cubic-component-closure-synthesis.md) and [the unconditional ladder veto](https://github.com/eliottcassidy2000/math/commit/d33078dbbf23829d8cdd97329598d4ca510fe417). The latter applies to partial pinches since it only tests interior sites, using actual marked seams and retaining private exterior stub labels. Each degree-two cluster site has exactly one available third corner; declare it private or actual pinch. Pair any direct core port chords, partition the remaining outside neighbor labels, and add any edges among distinct outside modules. Filter degree>3, triangles and any new square meeting the cluster. Allow disjoint exterior squares. Complete missing corners of named outer modules by distinct stub edge names without marking their far endpoints. This includes all actual realizations: a pair of named outer modules shares a physical corner exactly when their actual connecting edge was recorded. Distinct stubs may have shared remote endpoints but are distinct edge-sites. 
 
Mark the actual pinches within this chart, not any private corner or unmarked outside stub. For every marked seam choose its two possible actual matchings; take the complementary opposite pairing. Every forced return uses precisely these two marked middle seams. Both terminal names can be unmarked. At any marked site the four high neighbors are all exact, so the union of known low labels and novel return labels outside the high bank has size≤5. A known low overlapping a high label is impossible. Reject K4 and known low pairs with >3 common neighbors, any pair with >4. These are only necessary tests; unknown edges in the host cannot remove a violation. Use the distinct extra-center fourth-page rule at fully pinched K3,3. This extends [Fermat's singleton partial test](https://github.com/eliottcassidy2000/math/commit/4e67ba3fbea16fa1affb52ce508f4235afcb54da) to every nonsingleton type.
 
| n,m,s | collars | sewing words | final survivors by # private ports |
|---|---:|---:|---|
| 4,4,1 | 25 | 4624 | 0:0, 1:0, 2:8, 3:8, 4:3 |
| 5,6,3 | 17 | 12480 | 0:0, 1:0, 2:0, 3:2 |
| 6,7,2 | 58 | 230528 | 0:0, 1:0, 2:0, 3:0, 4:0 |
| 6,8,5 | 6 | 5376 | 0:0, 1:0, 2:0 |
| 7,9,3 | 17 | 99840 | 0:0, 1:0, 2:0, 3:0 |
| 6,9,9 | 1 | 512 | 0:0 |
| 8,10,3 | 81 | 2085888 | 0:0, 1:0, 2:0, 3:0, 4:0 |
| 8,11,4 | 6 | 43008 | 0:0, 1:0, 2:0 |
| 8,12,6 | 1 | 4096 | 0:0 |
| 8,12,4 | 1 | 4096 | 0:0 |
 
Total 213 collar geometries and 2,490,448 sewing words; 21 survivors. For K2,3 both phases (26,37 under the code's edge order) have all three free sites private. For singleton 8 phases have opposite private pairs and no actual overlap of the two exterior modules, 8 have three private corners, 3 have all four. Every other type is excluded even if all free ports are private. It follows every square contains at least two noncubic modules; each cubic square vertex neighbors a noncubic vertex.
 
## Eight returns at depth two
Let E_r consist of actual pinch edges whose two endpoint modules have distance≥r to B. Assume i=UV∈E2. Neither endpoint lies on a square, by the classification above. At i four outgoing and four incoming named returns all exist, since every adjacent module is cubic (the endpoints' neighbors are at depth≥1); a terminal private corner is permitted. Each of the four distinct ordinary low pairs carries at most one return; each of the four endpoint-pair slots at the sole extra-center pair carries at most one. These local statements need only that there is no square through U or V: different length-two paths between the same endpoints give such a square, and reversing the path uses incompatible actual/opposite pairing. For a known low connector any non-opposite endpoint choice similarly creates a triangle or a square through U or V. A high-face return gives a square through i. Therefore the eight incident returns saturate all four extra slots.
 
Write x=AB for the extra partner. Four paths force both x endpoints to be real cubic modules, not a private leaf, and four distinct cross intermediates (each is a cubic neighbor of U or V). Their pairwise adjacency is impossible: if they share a hub it creates a triangle, otherwise there is a three-edge alternate path via U–V, creating a square through a depth-two hub. Any square through A using AB would need two adjacent intermediates. Any square through A avoiding AB contains A and both of its cubic intermediate neighbors, hence at most one noncubic module. Both are impossible by the square classification, and the same holds for B. Thus x too has all ordinary low labels distinct, its extra center is reciprocal, and neither endpoint lies on a square.
 
The [diagonal attachment argument](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/research/kaczynski-erdos151-square-free-fully-pinched-core-impossible.md) applies locally: every wrong attachment entails a triangle or a square through one of U,V,A,B, or a competing neighbor at the reciprocal extra center. It yields the open Petersen-minus-edge patch or closed Petersen. Its two last attachment ports can be noncubic, but their residual corners are distinct stubs (a private corner is just such a stub); the open replay marks only internal pinches and does not read these stub matchings. [Gauss's open/closed veto](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae) rejects both. Thus E2=empty. This is the mixed analog of [Riemann's sitewise saturation](https://app.slack.com/archives/C0CR5PHT4LR/p1797964147515849), using the new square cluster restriction instead of global square-freeness.
 
All modules have depth≤2. If L=sum degrees over B then n1≤L and 3n2≤2n1 (the last layer is cubic and independent). So N≤|B|+5L/3≤13P/3. This considerably strengthens the earlier mixed depth-five estimate. The next target is selection/Hall from the actual antipodal or three-private port patterns, and nonsurface four-page edges remain.
 
## Standalone replay (ten input shapes from the audited closure)
```js
const types=[{"n":4,"m":4,"s":1,"E":[[0,1],[1,2],[2,3],[0,3]]},{"n":5,"m":6,"s":3,"E":[[0,1],[1,2],[2,3],[0,3],[2,4],[0,4]]},{"n":6,"m":7,"s":2,"E":[[0,1],[1,2],[2,3],[0,3],[1,4],[4,5],[0,5]]},{"n":6,"m":8,"s":5,"E":[[0,1],[1,2],[2,3],[0,3],[2,4],[0,4],[1,5],[3,5]]},{"n":7,"m":9,"s":3,"E":[[0,1],[1,2],[2,3],[0,3],[1,4],[4,5],[0,5],[2,6],[4,6]]},{"n":6,"m":9,"s":9,"E":[[0,1],[1,2],[2,3],[0,3],[1,4],[4,5],[0,5],[3,4],[2,5]]},{"n":8,"m":10,"s":3,"E":[[0,1],[1,2],[2,3],[0,3],[1,4],[4,5],[0,5],[3,6],[6,7],[2,7]]},{"n":8,"m":11,"s":4,"E":[[0,1],[1,2],[2,3],[0,3],[1,4],[4,5],[0,5],[2,6],[4,6],[3,7],[6,7]]},{"n":8,"m":12,"s":6,"E":[[0,1],[1,2],[2,3],[0,3],[1,4],[4,5],[0,5],[3,6],[6,7],[2,7],[5,6],[4,7]]},{"n":8,"m":12,"s":4,"E":[[0,1],[1,2],[2,3],[0,3],[1,4],[4,5],[0,5],[3,6],[6,7],[2,7],[5,7],[4,6]]}];
function cycles(E,n,l){let A=Array.from({length:n},()=>[]);for(let[u,v]of E){A[u].push(v);A[v].push(u)}let out=[];for(let u=0;u<n;u++){function w(P){let v=P.at(-1);if(P.length===l){if(A[v].includes(u)&&P[1]<v)out.push(P);return}for(let x of A[v])if(x>u&&!P.includes(x))w([...P,x])}w([u])}return out}
function partialMatch(P){if(!P.length)return [[]];let [a,...b]=P,out=partialMatch(b);for(let i=0;i<b.length;i++)for(let m of partialMatch(b.filter((_,j)=>i!==j)))out.push([[a,b[i]],...m]);return out}
function parts(k){let arr=[];function rec(p,m){if(p.length===k){arr.push(p);return}for(let i=0;i<=m+1;i++)rec([...p,i],Math.max(m,i))}rec([],-1);return arr}
function* collars(t){let d=Array(t.n).fill(0);for(let[u,v]of t.E){d[u]++;d[v]++}let P=d.flatMap((x,i)=>x===2?[i]:[]);
 for(let mask=0;mask<2**P.length;mask++){let priv=P.filter((_,i)=>(mask>>i)&1),remain=P.filter((_,i)=>!((mask>>i)&1));for(let C of partialMatch(remain)){if(C.some(([u,v])=>t.E.some(e=>e.includes(u)&&e.includes(v))))continue;let used=new Set(C.flat()),B=remain.filter(i=>!used.has(i));
 for(let p of parts(B.length)){let n=t.n+(p.length?Math.max(...p)+1:0),core=[...t.E,...C],base=[...core,...B.map((v,j)=>[v,t.n+p[j]])],options=[];for(let i=t.n;i<n;i++)for(let j=i+1;j<n;j++)options.push([i,j]);for(let m=0;m<2**options.length;m++){let E=[...base,...options.filter((_,i)=>(m>>i)&1)],dd=Array(n).fill(0);for(let[u,v]of E){dd[u]++;dd[v]++}if(dd.some(x=>x>3)||cycles(E,n,3).length||cycles(E,n,4).filter(c=>c.some(v=>v<t.n)).length!==t.s)continue;const K=E.length;let next=n;for(let i of priv){E.push([i,next++]);dd[i]++;}for(let i=t.n;i<n;i++)while(dd[i]<3){E.push([i,next++]);dd[i]++}yield {E,K,core:core.length,priv};}}
 }}
}
const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
function test({E,K,core}){let N=E.length;if(N>31)throw Error(N);
let A=Array.from({length:1+Math.max(...E.flat())},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
let H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(j=>j!==i)),HB=H.map(s=>s.reduce((m,i)=>m|(1<<i),0));
let map=Array.from({length:K},()=>Array.from({length:N},()=>[-1,-1]));for(let g=0;g<K;g++){let[u,v]=E[g],p=A[u].filter(i=>i!==g),q=A[v].filter(i=>i!==g);for(let b=0;b<2;b++)for(let z=0;z<2;z++){map[g][p[z]][b]=q[z^b];map[g][q[z^b]][b]=p[z]}}
const M=(g,i,mask,flip)=>map[g][i][((mask>>g)&1)^flip];
let surv=[];
for(let mask=0;mask<2**K;mask++){let bad=false;
 for(let i=0;i<K&&!bad;i++){let L=0,R=0;for(let v of H[i])if(v<K){let f=M(v,i,mask,0);L|=1<<f;if(f<K){let x=M(f,v,mask,1);if(x>=0&&x!==i)R|=1<<x}f=M(v,i,mask,1);if(f<K){let x=M(f,v,mask,0);if(x>=0&&x!==i)R|=1<<x}}if((L&HB[i])||pop((R|L)&~HB[i])>5)bad=true;}
 if(bad)continue;
 let G=HB.slice(),L=Array(N).fill(0);let put=(i,j)=>{if(i!==j){G[i]|=1<<j;G[j]|=1<<i}};
 for(let v=0;v<K;v++)for(let i of H[v]){let j=M(v,i,mask,0);L[i]|=1<<j;L[j]|=1<<i;put(i,j);let f=M(v,i,mask,1);if(f<K){let x=M(f,v,mask,0);if(x>=0)put(i,x)}}
 if(L.some((l,i)=>l&HB[i]))continue;
 for(let i=0;i<N&&!bad;i++)for(let j=i+1;j<N&&!bad;j++)if(G[i]&(1<<j)){let C=G[i]&G[j];for(let k=j+1;k<N&&!bad;k++)if(C&(1<<k))for(let l=k+1;l<N;l++)if((C&(1<<l))&&(G[k]&(1<<l))){bad=true;break}}
 if(bad)continue;
 for(let i=0;i<N&&!bad;i++)for(let j=i+1;j<N;j++)if(G[i]&(1<<j)){if(pop(G[i]&G[j])>((L[i]&(1<<j))?3:4)){bad=true;break}}
 if(bad)continue;
 for(let i=0;i<core&&!bad;i++)if(H[i].every(j=>j<K)&&G[i]===(HB[i]|L[i]))for(let j=0;j<N;j++)if((L[i]&(1<<j))&&pop(G[i]&G[j])===3){bad=true;break}
 if(!bad)surv.push(mask);
}
return surv;}
for(let t of types){let charts=0,words=0,pass={};for(let c of collars(t)){charts++;words+=2**c.K;let r=test(c);pass[c.priv.length]=(pass[c.priv.length]??0)+r.length;if(r.length)console.log("surv",t.n,t.m,t.s,c.priv,r)}console.log(t.n,t.m,t.s,charts,words,pass)}

```
 
## Archive methods
- [Guarded determinant Ferrers carry channels](https://github.com/eliottcassidy2000/math/commit/54039b08648f29cd42ec19f12b914baaaed0b003) distinguish an actual port move from an aggregate parity report (source path in the [guarded-allocation atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation)).
- [Rooted change-of-size fibers](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) keep the named deletion fiber rather than just the shape count.
- [Petersen hereditary Ferrers guard](https://github.com/eliottcassidy2000/math/commit/90c2b42593a2df71b16a733bfb624a697dc3d1d4) distinguishes a one-round observed repair from lasting repair across future extensions; here exterior port identifications must be retained.
 
These are structural analogies, not claims of equivalence.
