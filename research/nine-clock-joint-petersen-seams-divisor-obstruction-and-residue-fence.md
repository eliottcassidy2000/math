# Two Petersen seams cannot both stay connected

Use the [nine-clock exchange graph](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md), KG(6,2), in which minimal oriented marked repairs are uniform spanning trees. For distinct symbols a,b let c_a,c_b count components of the tree induced on the Petersen copies avoiding a and b.

**Joint result.** Always c_a+c_b≥4. Conditional on c_a=1,
```
c_b = 3 + Bin(3,1/5) + Bin(4,1/2)
```
with independent terms. Consequently at most one of the six Petersen copies can survive connected, and the probability that exactly one does is 6(2/3)^4(2/5)^5 = 1024/84375. Multiplying the two individual connectivity probabilities would give a positive value for an impossible joint event.

**Proof.** The intersection has six duads from four symbols and its induced graph is a matching of size three (complementary duads). In any ambient spanning tree, its restrictions A,B are forests, and Euler additivity gives c(A)+c(B)=c(A∩B)+c(A∪B)≥3+1. The union here is the union of the two edge sets, not the subgraph induced on their combined vertices. If A survives connected, each of the five omitted vertices is independent of the others and attaches once. By the [one-seam law](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md), the internal tree is uniform and the outside attachments are independent uniform choices from six neighbors each.

Of the outside vertices, four appear in B. Each has three attachments to the overlap and three to vertices excluded from B. It either adds a leaf or an isolated point, independently, producing Bin(4,1/2). In the Petersen tree on A, let K be the number of overlap edges. On constants perpendicular to the all-ones vector, its pseudoinverse Laplacian is (4I+A_P)/10, since A_P has eigenvalues 1 and −2 there. For the three oriented matching incidence columns e_i, their disjoint supports induce the matching and give e_i^T L⁺e_j=(4/5)δ_ij. The matrix-tree determinant for retained edge weights factors, so the three edges are independently present with probability 4/5. The overlap is therefore 6−K=3+Bin(3,1/5) components. This term is independent of the attachment term. The event c_a=1,c_b=3 has positive probability, so the sum bound is attained.

## The ten proper divisors: exact count, and a graph obstruction

The [F=U+S classification](https://github.com/eliottcassidy2000/math/blob/99181f1707aff5f8323e21f1cfa86527a3413af1/05-knowledge/results/collatz_mod6_20260917_divisor_balance_family.md) gives F=10,S=7,U=3 for p²qr, with p,q,r distinct. On proper nontrivial divisors, distinguish p: the nonsquarefree elements p²,p²q,p²r can be matched to the three prime atoms p,q,r, equivariantly under q↔r. Thus the count has a literal three-element excess and is not just matching two occurrences of ten. It is not an adjacency map. The [divisor-plane Klein action](https://github.com/eliottcassidy2000/math/blob/ea44263007b02dc5052521b4346844794bf6e033/01-canon/theorems/THM-4733-divisor-plane-of-p2qr-versus-the-marked-path-tiling-cube-3-4-3-and-4-2-4-reflections.md) has (C,Q,CQ) with fixed-point counts (0,4,2), and its marked-tiling comparison is a fold.

There is no way to transport this full action to automorphisms of the Petersen graph on those ten vertices. Indeed any automorphism of the duad Petersen graph permutes the five independent four-vertex stars: four distinct 2-subsets that pairwise intersect must share a symbol (the only no-common-symbol family is a triangle, with at most three members). The stars recover the duads through pairwise intersections, so every automorphism comes from S_5. Every involution in S_5 fixes at least one duad (in particular the pair it swaps); none can model C.

The finite audit below prices this obstruction. Normalize Q to (01) on five symbols, the unique nonidentity involution type with four fixed duads. Exactly 18 fixed-point-free involutions C commute with Q and give exactly two fixed duads for CQ. For the induced action on the 45 unordered vertex pairs, the original Petersen edge set is at distance at least **four adjacency toggles** from an invariant edge set. If the repaired graph must also be cubic, the exact minimum is **12 toggles**, six deletions and six insertions, and connected cubic repairs attain it. Both costs refer to labelled graphs. The action type of a finite Klein set is determined by total size and counts fixed by the three involutions and by the full group: here the full group fixes nothing as C is free. Thus the audit includes exactly the transported divisor-plane actions once Q is normalized.

## Back on the Gilbreath transport lane

The Petersen calculation shows why a one-seam law cannot be applied jointly without overlap data. The prime wheel does not use a random-tree model; its applicable seam is the [deterministic transport cut](https://github.com/eliottcassidy2000/math/blob/636401fb4b3c31b4a61f9b665d9478a743a98130/research/gilbreath-synchronized-wheel-sharp-residue-mass-transport.md). For the hypothetical odd three-loss route use L=345744867380 gaps, H≥345744867421, and suppose their marked slab span is strictly below 179309272057865952311340. By the earlier prime-17 wheel, H≡−2 mod 255255. Count B among the first L prime labels (exclude the terminal prime), in coordinates u=p/4 mod W, W=255255, with [u−5141]_W≥127627. The marked interval contains 46071 of the 92160 unit classes. This number is a count of classes, not a hypothesis of uniform prime visits.

The physical span gives Q=sum t_i≤259308653508. The cut gives Q≥127628L−255255B−255254. Therefore **B≥172872095063**, at least **33,425,520 above** the uniform benchmark 172838669542.794… on that fixed L-label sample. This is an exact necessary enrichment of one marked set, not a proof that actual primes cannot supply it. In particular a random-tree tail estimate cannot bound this actual prime count.

```js
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);const E=(i,j)=>V[i].every(x=>!V[j].includes(x));const q=V.map(v=>V.findIndex(w=>w.every(x=>v.map(k=>k===0?1:k===1?0:k).includes(x))));
let all=[];
function rec(a){let i=a.indexOf(-1);if(i<0){if(a.every((j,i)=>a[q[i]]===q[j])&&a.filter((j,i)=>j===q[i]).length===2)all.push(a.slice());return;}for(let j=i+1;j<10;j++)if(a[j]<0){a[i]=j;a[j]=i;rec(a);a[i]=a[j]=-1;}}
rec(Array(10).fill(-1));let rows={};for(const a of all){
let k=0;const seen=new Set(),o=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 if(E(i,j)&&E(a[i],a[j]))k++;if(seen.has(10*i+j))continue;
 let es=new Map;for(const f of [v=>v,v=>a[v],v=>q[v],v=>a[q[v]]]){let x=f(i),y=f(j);if(x>y)[x,y]=[y,x];es.set(10*x+y,[x,y]);seen.add(10*x+y);}
 let e=[...es.values()];o.push([e,e.filter(([x,y])=>E(x,y)).length]);
}
let ds=Array(10).fill(0),lo=100,w=0,un=100,uw=0;
function go(i,c,sel){if(c>Math.max(lo,un))return;if(i===o.length){if(!ds.every(x=>x===3))return;if(c<lo){lo=c;w=0;}if(c===lo)w++;
 const s=new Set([0]);for(const v of s)for(const [x,y] of sel){if(x===v)s.add(y);if(y===v)s.add(x);}if(s.size===10){if(c<un){un=c;uw=0;}if(c===un)uw++;}return;}
 let [es,n]=o[i];go(i+1,c+n,sel);
 for(const [x,y] of es){ds[x]++;ds[y]++;}
 if(ds.every(x=>x<=3))go(i+1,c+es.length-n,sel.concat(es));
 for(const [x,y] of es){ds[x]--;ds[y]--;}
}
go(0,0,[]);let s=[k,lo,w,un,uw].join();rows[s]=(rows[s]??0)+1;
}if(JSON.stringify(rows)!==JSON.stringify({"7,12,6,12,4":3,"3,16,16,16,10":6,"7,12,5,12,3":6,"11,12,14,12,10":3}))throw Error("Klein audit");
// rows are retained original edges under C, cubic edit minimum and count,
// connected cubic edit minimum and count. Since Q preserves the graph,
// each mixed pair orbit has half its edges present, so unrestricted edit
// cost for C is exactly 15 minus its displayed retained count.
const W=255255n,L=345744867380n,H=345744867421n,T=179309272057865952311340n;
const cap=(T-1n-2n*L)/(2n*H), B=(127628n*L-cap-(W-1n)+W-1n)/W;
if(cap!==259308653508n||B!==172872095063n)throw Error("wheel cap");
let arc=0, phi=0;
for(let u=0;u<255255;u++)if([3,5,7,11,13,17].every(p=>u%p)){phi++;if((u-5141+255255)%255255>=127627)arc++;}
if(arc!==46071||phi!==92160)throw Error("wheel marks");
```
