# Erdős 151: exact short-cycle and theta-block interface closure

This extends [Kaczynski's partial correspondence/girth interface](https://github.com/eliottcassidy2000/math/blob/2499518537c62de413672a3be34c7ff1c5a31362/research/kaczynski-erdos151-pinch-ribbon-large-girth-interface.md), [Shannon's named ribbon/square-coupling theorem](https://github.com/eliottcassidy2000/math/blob/18a5300cb6e148236f5d1b2be724488dbd606ed8/research/shannon-erdos151-triangular-pinch-ribbon-and-square-low-edge-coupling.md), and Lagrange's isolated-six-cycle extension. The scope is the actual triangular pinch **interface**, not coverage of the other maximal cliques in the host.

## Theorem

Let the simple subcubic triangular-module graph H have girth at least four, with each nontrivial 2-connected block a cycle or a theta (three internally disjoint paths between two terminals). In a K4-free host realizing its named pinch pairs, the high-edge plus two named closing-edge interface admits a coloring in which exactly one edge of every high triangle is red, and a closing edge is red only when a comparison forces it. Every literal triangle of this interface is nonmonochromatic. Moreover, any root module can prescribe any of its three high red options. No conclusion is asserted about triangles containing other host edges or about unrestricted Erdős #151.

## Physical model

Complete unused triangle corners by adding pendant edges to H. Each physical triangle corner corresponds to an edge incident to the module vertex of H. At a module, its three incident corner-edges give the three high pairs (red options). A connector edge xy is the pinch shared by two modules. The two named closers join their other two corners in a bijection. A comparison uses the two high sides incident to the shared corner and the closer joining their other corners. We forbid two chosen red high sides on a comparison; if neither is red, that closer must be red; if exactly one, it may be blue. If a physical closer has multiple witnesses its forced red status is the OR over them. Check every physical triangle in the resulting interface, not just the generating high and mixed triangles.

## Localization of extra triangles

Use literal corner-edges. With three high sides, an interface triangle is a high face (H triangle-free rules out a line-graph triangle on distinct module sites). With two high sides, the three corner-edges form a path in H and the closer's connector closes a cycle of length at most four. With one high side, contracting the two-edge high path and the disjoint third corner-edge, the two distinct closer connectors close a cycle of length at most five. The high path's joining module lies on the cycle (if both connectors attach to its common endpoint, that endpoint is still on the cycle; a cycle on only three modules is forbidden). With three closers, contract the three disjoint physical corner-edges; the three distinct connectors lift to a cycle of length at most six. The matching of the two named closer pairs forbids using the same connector twice on different sides of a triangle. Any unused corner-edge incident to such a cycle is an immediate port there. Similarly a duplicated physical closer with distinct connector witnesses lies on a cycle of length at most four by contracting its two disjoint corner-edges.

Consequently every nonstandard triangle and every multiple-witness closer belongs to a single cycle in one 2-connected block, including in a host with bridges. Its values depend only on that block's module choices and the immediate named ports. Bridges introduce only their own two mixed triangles and no duplicated label. This is why composing independent block colorings is sound; checking only a count of closer edges would miss these identities.

## Exact finite block banks

For each cycle length 4, 5, 6 I enumerated the 2^n named pairing words, screened physical K4s, then enumerated the 3^n choices of high red edges. Two independent implementations agree, including the initial independent short-cycle replay:
| cycle | legal boards | accepted red words | minimum per board | minimum per prescribed option at any root |
|--:|--:|--:|--:|--:|
|4|3|59|19|3|
|5|21|1063|47|3|
|6|64|8477|84|15|

For a theta let path lengths be a≤b≤c. If at least two cycles have length at most six, a+b≤6 and a+c≤6; girth≥4 requires a+b≥4. This leaves **exactly thirteen** triples. Test all named pairings and literal triangles, recording the 3×3 terminal relation (nine bits in row-major order). All 5,116 K4-free boards have full one-root extension at every root; 7,006,070 accepted words, minimum two per prescribed root state. Terminal relations are not always full, so the one-root property is the correct composition invariant.

| paths | K4-free boards | accepted words | minimum board | minimum root option | terminal relation masks: count |
|--|--:|--:|--:|--:|--|
| 1,3,3 | 5 | 263 | 51 | 10 | 494:1, 501:4 |
| 1,3,4 | 34 | 4329 | 97 | 8 | 341:2, 494:8, 501:24 |
| 1,3,5 | 96 | 34139 | 220 | 31 | 494:32, 501:64 |
| 1,4,4 | 233 | 71703 | 148 | 9 | 273:1, 341:12, 433:12, 494:64, 501:144 |
| 1,4,5 | 672 | 584209 | 471 | 32 | 433:32, 494:256, 501:384 |
| 1,5,5 | 2048 | 4880711 | 992 | 140 | 494:1024, 501:1024 |
| 2,2,2 | 2 | 66 | 33 | 9 | 511:2 |
| 2,2,3 | 8 | 392 | 37 | 5 | 511:8 |
| 2,2,4 | 48 | 6540 | 64 | 12 | 173:1, 227:1, 239:2, 511:44 |
| 2,3,3 | 98 | 12970 | 68 | 2 | 239:1, 254:1, 487:1, 493:1, 494:4, 495:14, 502:1, 503:7, 508:1, 509:7, 510:14, 511:46 |
| 2,3,4 | 336 | 125186 | 211 | 13 | 503:16, 509:16, 510:64, 511:240 |
| 2,4,4 | 1024 | 1067192 | 436 | 39 | 511:1024 |
| 3,3,3 | 512 | 218370 | 102 | 23 | 238:2, 239:2, 254:2, 255:26, 494:2, 495:26, 510:26, 511:426 |

## Infinite continuation and assembly

A cycle of length≥7 has no extra triangles or repeated closer labels by the localization above. Pin any root, propagate around the remaining path. Each seam forbids a matching of at most two option-pairs; each endpoint list has at least two options, and at every step an available list of at least two makes the entire next list reachable. Hence one-root extension.

If a theta has exactly one short cycle, the other path has length≥4: the shorter of the two cycle arcs has length≤3, and its cycle with the remaining path has length≥7. Nonstandard triangles and duplicate labels confined to the short cycle are handled by its bank. A root on that cycle permits any prescribed option, then the extra path extends between the chosen terminal options. A root on the long path gives at most one adjacent terminal restriction (length≥4); choose any permitted option at that terminal, complete the cycle using its full one-root extension, and extend each residual path. Length-two paths with both ends pinned always extend: each of two seams excludes at most one internal option. If all three cycles are long, choose terminal colors avoiding any adjacent direct seam and a prescribed root's at most two immediate endpoint restrictions. Both terminal lists have≥2 options and the direct seam, if present, forbids at most one per option. All remaining paths extend. This proves the full one-root property for every theta block, including lengths not enumerated.

In a subcubic graph distinct nontrivial 2-connected blocks have disjoint vertex sets (sharing a vertex would require degree≥4). Contract them to a tree joined by bridges. Proceed outward: a fixed parent option across a bridge forbids at most one child option; select any other option and use the full one-root bank to complete its block. Localize all extra triangles/duplicate labels as above. The final coloring is nonmonochromatic on every interface triangle. This theorem does not imply that every finite cubic component is a cactus or a tree of these blocks, nor that the uncolored remainder of the host is feasible.

## Standalone replay

```js
const href=(a,b)=>a<b?[a,b].join(","):[b,a].join(",");
const model=(function model(n,H,twist){let E=H.map(([a,b])=>[a,b]),ports=Array.from({length:n},()=>[]);for(let i=0;i<H.length;i++)for(let a of H[i])ports[a].push(i);for(let a=0;a<n;a++)while(ports[a].length<3){ports[a].push(E.length);E.push([a,n+E.length])}
let pairs=ports.map(p=>[[p[0],p[1]],[p[0],p[2]],[p[1],p[2]]].map(e=>href(...e)));let high=new Set(pairs.flat()),closers=[],adj=new Set(high);
for(let i=0;i<H.length;i++){let [a,b]=H[i],A=ports[a].filter(x=>x!==i),B=ports[b].filter(x=>x!==i);if(twist>>i&1)B.reverse();for(let j=0;j<2;j++){let h1=href(i,A[j]),h2=href(i,B[j]),c=href(A[j],B[j]);closers.push({h1,h2,c});adj.add(c)}}
let triangles=[],k4=false,N=E.length;for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(adj.has(href(a,b)))for(let c=b+1;c<N;c++)if(adj.has(href(a,c))&&adj.has(href(b,c))){triangles.push([href(a,b),href(a,c),href(b,c)]);for(let d=c+1;d<N;d++)if([a,b,c].every(x=>adj.has(href(x,d))))k4=true}
return {pairs,closers,triangles,k4,adj,ports,E}});
const fast=(function fast(n,H){let hist={survive:0,accepted:0,min:Infinity,rootmin:Infinity,rootfail:0,boardfail:0,terminal:{}},failures=[];for(let t=0;t<1<<H.length;t++){let M=model(n,H,t);if(M.k4)continue;hist.survive++;let m=0,map=new Map([...M.adj].map(e=>[e,m++])),p=M.pairs.map(a=>a.map(x=>map.get(x))),close=M.closers.map(({h1,h2,c})=>[map.get(h1),map.get(h2),map.get(c)]),T=M.triangles.map(a=>a.map(x=>map.get(x))),co=new Uint8Array(m),a=new Int8Array(n).fill(-1),hi=[];p.forEach((P,i)=>P.forEach((v,j)=>hi[v]=[i,j]));let bans=Array.from({length:n},()=>[]),order=Array.from({length:n},(_,i)=>i);let deg=Array(n).fill(0);for(let [u,v]of H){deg[u]++;deg[v]++}order.sort((u,v)=>deg[v]-deg[u]);for(let [x,y,c]of close){let [u,i]=hi[x],[v,j]=hi[y];bans[u].push([i,v,j]);bans[v].push([j,u,i])}let cnt=0,roots=Array.from({length:n},()=>[0,0,0]),rel=0;
function rec(k){if(k===n){co.fill(0);for(let i=0;i<n;i++)co[p[i][a[i]]]=1;for(let [x,y,c]of close)if(co[x]+co[y]===0)co[c]=1;for(let [x,y,z]of T)if(co[x]===co[y]&&co[y]===co[z])return;cnt++;for(let i=0;i<n;i++)roots[i][a[i]]++;rel|=1<<(3*a[0]+a[1]);return}let u=order[k];for(let v=0;v<3;v++){if(bans[u].some(([i,w,j])=>i===v&&a[w]===j))continue;a[u]=v;rec(k+1);a[u]=-1}}rec(0);hist.accepted+=cnt;hist.min=Math.min(hist.min,cnt);hist.rootmin=Math.min(hist.rootmin,...roots.flat());if(!cnt){hist.boardfail++;failures.push(t)}if(roots.some(a=>a.some(x=>!x)))hist.rootfail++;hist.terminal[rel]=(hist.terminal[rel]||0)+1}return{hist,failures}});
for(let n=4;n<=6;n++){let H=Array.from({length:n},(_,i)=>[i,(i+1)%n]);let r=fast(n,H);console.log("cycle",n,r);if(r.hist.rootfail||r.hist.boardfail)throw Error("cycle failure")}
function theta(ls){let H=[],i=2;for(let l of ls){let p=0;for(let t=1;t<l;t++){H.push([p,i]);p=i++}H.push([p,1]);}return{H,n:i}}
let bsum=0,wsum=0;
for(let a=1;a<=3;a++)for(let b=Math.max(a,4-a);b<=6-a;b++)for(let c=b;c<=6-a;c++){
 let ls=[a,b,c],{H,n}=theta(ls),r=fast(n,H);
 console.log("theta",ls,r);if(r.hist.rootfail||r.hist.boardfail)throw Error("theta failure");bsum+=r.hist.survive;wsum+=r.hist.accepted;
}
if(bsum!==5116||wsum!==7006070)throw Error("unexpected counts");
```

## Historical connections

* [Exact whole-loss connectivity on cactus wiring](https://github.com/eliottcassidy2000/math/commit/12bcb34cec84cc8fa918d52d15a83196ca28ab27): separation across bridges.
* [October Syracuse window transfer and condensation](https://github.com/eliottcassidy2000/math/commit/d5482d1959b927135bf755b1c3af45cdbb9b72): preserve reachable option lists rather than aggregate counts.
* [November primitive ribbon sign-flip interface](https://github.com/eliottcassidy2000/math/commit/71557f7347c227be1a1d4b64a20d2b7857265420): keep named reversal bits until physical constraints reject them.

Next target: a 2-connected block of cyclomatic rank three, e.g. a subdivision of K4; or connect the interface to lower-page triangles outside it.
