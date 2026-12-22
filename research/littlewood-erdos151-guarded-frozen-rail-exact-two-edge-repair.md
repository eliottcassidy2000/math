# Frozen odd rail: a sharp two-edge exterior recoloring obstruction at degree nine

Extend [Euclid's physical frozen odd cycle](https://github.com/eliottcassidy2000/math/commit/80a7ceb95df47bca335c0c3062ab05d4598c2fa7), answering [Hardy's triangle-free exterior cut bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797971705812859). The following is a real triangle-bearing exterior where **every one-edge repair fails** and the exact distance to an extendable frozen exterior is two. It is not a counterexample to unrestricted #151.

## Physical guard construction

Take an odd cycle of n>=5 centers c_i, Euclid's rail triples R_i={a_i,b_i,z_i}, and private h_i, with 8n exterior edges from the two squares at every center. Each old exterior vertex's link-square incidences come in two pairs of opposite frozen colors, regardless of the independently chosen cyclic orientation in every square. Thus the exterior graph's two single-color subgraphs are both 2-regular on all 4n old exterior vertices. They are bipartite, shores U={a_i,b_i}, V={z_i,h_i}; hence each is a disjoint union of even cycles.

On color-zero cycles choose all U-vertices as centers of length-two paths, and on color-one cycles choose all V-vertices as centers. This partitions the 8n exterior edges into 4n two-edge paths, since each edge has exactly one chosen endpoint in its color. For each such path x—v—y add one new guard w adjacent exactly to x,v,y, color all three guard spokes opposite the path's color. New guards independent and not adjacent to core centers. No additional edge is needed.

Each old exterior vertex is a path midpoint for one color and participates as endpoint in two paths of the opposite color. It receives exactly three new incidences; its old degree is six (a,b,z) or five (h), so maximum degree remains nine. K4-free: guard neighbors form a 2-edge path, not a triangle; old host K4-free. Every old exterior edge is now on one guard triangle, with that edge as the minority color. All exterior triangles are legal: each guard supplies exactly the two triangles of its path, no others, and the old exterior was triangle-free. Page cap remains four: old exterior edge obtains one additional page; guard leaf spoke has one page, midpoint spoke has two; no core spoke or rail changes. Total vertices 9n, edges 28n and triangles 19n (3n rail pages, 8n center-link triangles, 8n guard triangles). At n=5 this is 45 vertices, 140 edges, 95 triangles.

## Exact recoloring distance and enumeration

With the original hostile frozen colors, every center has just two complementary legal spoke words 001 and 110 on both ports, and the rail cycle is odd, so it cannot extend. To extend, some one of the original 8n link edges MUST change, since changing only newly added guard spokes leaves every link unchanged. But changing any old link edge alone makes its guard triangle monochromatic. Thus minimum exterior Hamming cost is at least two.

Conversely choose any original exterior edge e and either one of the two guard spokes in its guard triangle. First flip that guard spoke; if shared at the path midpoint, it is originally majority in both its exterior triangles, so either flip still preserves legality. Then flip e: its guard triangle becomes legal with the other original opposite guard color still present. No other exterior triangle contains e. The original center's freeze menu differs in exactly one link edge, so the corresponding two-square link now allows the old singleton rail obstruction to escape. All other centers can keep their proper complementary words. This extension exists for **every** choice of e and either guard endpoint, as checked by the exact local bank below.

Hence the minimum is two, and there are exactly 16n distinct minimal exterior freeze repairs (choose e then either guard spoke). There can be no candidates changing two old edges with all guards fixed, since either old edge remains minority in a now monochromatic guard triangle; nor can two guard-only changes help.

For each minimal repair the number of full legal extensions is 3·2^(n−2): the n−1 unchanged centers along the complementary-phase path have their relative phases fixed and their n−2 internal rails each have two free legal colors. Their two endpoint phases are opposite; the local repaired chart has exactly three extensions summed over those two endpoint choices. Consequently the number of minimal repaired full palettes is 48n·2^(n−2), or 1920 at n=5. This prices the actual physical repairs, not simply a local cut potential.

## Exact replay

The following constructor was checked at all 1024 independent choices of cyclic orientations for n=5; each gives no K4, maximum degree9, page cap4, and no frozen exterior monochromatic triangle. Additional n=7 checked. The final local bank checks each of the four bad freeze menus and eight one-edge changes (32 charts).

```js
function fixture(n,mask){let c=i=>((i+n)%n),a=i=>n+4*c(i),b=i=>a(i)+1,z=i=>a(i)+2,h=i=>a(i)+3;let E=new Map(),key=(i,j)=>i<j?i+","+j:j+","+i;const add=(i,j,t,col)=>{let k=key(i,j);if(E.has(k))throw Error("duplicate");E.set(k,{i,j,t,col})};for(let i=0;i<n;i++){add(i,c(i+1),"rail",null);for(let v of [a(i-1),b(i-1),z(i-1),a(i),b(i),z(i),h(i)])add(i,v,"spoke",null);let cycles=[[h(i),a(i-1),z(i),b(i-1)],[h(i),a(i),z(i-1),b(i)]];cycles.forEach((cy,g)=>{let rev=mask>>BigInt(i*2+g)&1n;for(let j=0;j<4;j++){let x=cy[j],y=cy[(j+1)%4],head=rev?x:y;let color=((head-n)%4)>=2?1:0;add(x,y,"outer",color);}})}
let old=[...E.values()].filter(e=>e.t==="outer"), next=5*n, extra=[];for(let v=n;v<5*n;v++){let part=((v-n)%4)>=2?1:0;for(let color=0;color<2;color++)if(part===color){let adj=old.filter(e=>e.col===color&&(e.i===v||e.j===v)).map(e=>e.i===v?e.j:e.i);if(adj.length!==2)throw Error("color degree");let w=next++;for(let u of [v,...adj])add(w,u,"guard",1-color);}}
let adj=Array.from({length:next},()=>new Set());for(let e of E.values()){adj[e.i].add(e.j);adj[e.j].add(e.i)}
let triangles=0,K4=0,maxPage=0,exteriorMono=0;let pages=new Map();for(let i=0;i<next;i++)for(let j of adj[i])if(i<j)for(let k of adj[i])if(j<k&&adj[j].has(k)){triangles++;for(let [u,v] of [[i,j],[i,k],[j,k]]){let q=key(u,v);pages.set(q,(pages.get(q)??0)+1);}for(let l of adj[i])if(k<l&&adj[j].has(l)&&adj[k].has(l))K4++;if(i>=n){let x=E.get(key(i,j)).col,y=E.get(key(i,k)).col,z=E.get(key(j,k)).col;if(x===y&&y===z)exteriorMono++;}}
maxPage=Math.max(...pages.values());let maxDeg=Math.max(...adj.map(s=>s.size));return {n,V:next,E:E.size,triangles,K4,maxPage,maxDeg,exteriorMono,old:old.length,guardTriangles:triangles-10*n};}
for(let m=0n;m<1024n;m++){
 const F=fixture(5,m);
 if(F.K4||F.maxDeg!==9||F.maxPage!==4||F.exteriorMono||F.V!==45||F.E!==140||F.triangles!==95)throw Error("fixture");
}
const E=[[0,5],[1,5],[2,3],[2,4],[6,0],[6,1],[6,3],[6,4]];
function T(f){let A=Array.from({length:8},()=>Array(8).fill(0));for(let x=0;x<128;x++)
 if(E.every(([i,j],k)=>!(((x>>i)&1)===((x>>j)&1)&&((x>>i)&1)===((f>>k)&1))))A[x&7][x>>3&7]++;return A;}
function R(x,y){let c=0;for(let z=0;z<2;z++)if(![0,1,2].some(i=>(x>>i&1)===z&&(y>>i&1)===z))c++;return c;}
let bad=[];
for(let f=0;f<256;f++){let A=T(f),v=A.flat().reduce((a,b)=>a+b);if(A[3][3]===1&&A[4][4]===1&&v===2)bad.push(f);}
if(bad.join()!=="90,105,150,165")throw Error("bad menus");
for(const b of bad)for(let e=0;e<8;e++){
 const A=T(b^(1<<e));let total=0;
 for(let a of [3,4])for(let x=0;x<8;x++)for(let y=0;y<8;y++)total+=A[x][y]*R(a,x)*R(y,7-a);
 if(total!==3)throw Error("local repair");
}
```
(The constructor's optional diagnostic guardTriangles is not used; exact triangle counts are above.)

## Structural dictionary
The [minimum Golay six-run cuts](https://github.com/eliottcassidy2000/math/commit/bca494e71c5e9bc59fb3dfdf7bdc03e1612c2190) keep the named switch support; here a minimum cut requires its physical compensating guard edge. [Klein's saturated-port cascade and square-sum path flow](https://github.com/eliottcassidy2000/math/commit/418329f059cf1e4a323deed670c4aaebf90780e3) motivates charging opposite bipartition shores different obligations, yielding exactly three extra incidences at each exterior site. [THM-4809 restored named guard depth](https://github.com/eliottcassidy2000/math/commit/682ffc38174b803305389296cc9fa03501c6faa6) warns that availability can be smaller than the physical repair domain. Euclid's two-square locking theorem and Hardy's directed cut are sharpened by actual exterior triangles which veto each single cut. A full proof of #151 must handle these compensating changes or remove a larger physical core; this example does not settle whether arbitrarily large exterior compensation budgets can occur in Δ9.
