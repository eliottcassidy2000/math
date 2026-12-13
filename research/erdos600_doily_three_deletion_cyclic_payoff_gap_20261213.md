# The three-deletion Petersen repair reaches 48 edges, or 46 with cyclic marks

**Fixed-host theorem.** Start with the 45-edge graph KG(6,2) and delete exactly three old edges, allowing additions only from the original nonedges. Require every resulting edge to have one or two pages. Any feasible deletion set is a whole old triangle (finite exact certificate below). The maximum final edge count is 48, attained by 16 choices of additions per deleted triangle. If all new and surviving triangles must be cyclic in a single orientation, the maximum drops to 46. The original triangle system may also be required cyclic in the same ambient tournament without changing 46. This is a comparison of marked and unmarked local repairs, not the unrestricted [Erdős #600](https://www.erdosproblems.com/600) extremum.

## Inherited results

Read the [marked XOR repair card](https://github.com/eliottcassidy2000/each-problem/commit/cd7c25170d24061558362a90dc4d683ea45a6978) and the [two-endpoint constraint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/reciprocal-majority-port-entropy.md). The [seven-edit certificate](https://github.com/eliottcassidy2000/each-problem/commit/e331fe6c1c1511aa10987ce4c615c18abbcd25c4) proves zero, one, or two deletions cannot improve and provides a 46-edge cyclic witness after three deletions. The [sharp unmarked budget](https://github.com/eliottcassidy2000/math/commit/8298daae8d125f0abac4fba399a4f9f55c759419) independently identifies six additions as optimal. The new content here is the structure and count of those optima, their inevitable orientation obstruction, and the exclusion of five insertions when cyclic marks are required.

## Analytic structure for a whole-triangle deletion

The three duads of the deleted triangle are disjoint 2-element blocks A,B,C partitioning the six labels. Every new edge must join a block vertex to a mixed duad touching it. Indeed, every missing edge originally has three common neighbors and must lose at least one under deletion, so it must touch a deleted edge endpoint. Each eligible new edge from A to a mixed duad ab (a in A, b in B) has exactly two surviving old witnesses b'c, as c runs through C and b' is the other element of B. The third witness was C itself. So the new edge is already saturated. Every old edge survived with one original page, hence can carry only one additional page.

Two new neighbors at A cannot be disjoint (that would create a third page on a new edge), or share an old witness (that would add two pages to the same old spoke). Two A-to-AB contacts can therefore coexist exactly if they fix one a and use both b's. An A-to-AB contact and an A-to-AC contact cannot coexist: their witness sets intersect at the duad of the unused B and C coordinates. Thus each block vertex chooses at most one target block, and if it has two new neighbors it chooses an anchor label of its own and contacts both labels of its target. Two *distinct* block vertices aiming at the same target are incompatible if one uses both target labels: the new triangle of the singleton reuses an old edge between two mixed duads already used by one of the doubled vertex's triangles. Explicitly A-to-B with anchor a and C-to-B with neighbor cb' both use the old edge ab--cb' where b is opposite b'. When targets are distinct the old edges between mixed duads used by the different centers have different shared block type. There is then no conflict. There are no other triangles with two new edges: the three centers have no edges to one another, and there are no insertions between mixed duads.

Consequently six insertions choose one of the two directed 3-cycles on the blocks and one of two anchors independently in each, giving 16 boards, all equivalent under relabeling. Five insertions necessarily have loads 2,2,1 at the three centers, with distinct targets by the same shared-old-edge obstruction, so all five-insertion boards come from removing one edge of a six-insertion board. Up to relabeling there are only two ways to do so, according to whether the removed edge hits the anchored label at its target block.

## Two eight-step orientation obstructions

Take blocks 12,34,56 with anchors 1,3,5 and the target cycle 12→34→56→12. The six new edges are 12–13, 12–14, 34–35, 34–36, 56–15, 56–25. Use the reference cycle through each triangle in lexicographic duad order and let 0/1 denote whether it is reversed from that reference. An edge shared by two triangles forces their two directions on it to agree. The following closed chains list the required successive bits starting with 0; both return to 1 on the starting triangle. Only triangles present after the indicated omission are used.

```
omit 12–13:
(12,14,35)0 (12,14,36)0 (14,25,36)1 (25,34,36)0 (16,25,34)0
(16,34,35)1 (26,34,35)1 (14,26,35)0 (12,14,35)1

omit 12–14:
(13,24,56)0 (13,25,56)0 (14,25,56)0 (14,25,36)0 (25,34,36)1
(15,34,36)1 (15,24,36)1 (15,24,56)1 (13,24,56)1
```

Neither five-insertion type is orientable, so no six-insertion board is orientable either. The [published 46-edge witness](https://github.com/eliottcassidy2000/each-problem/commit/e331fe6c1c1511aa10987ce4c615c18abbcd25c4) has a consistent cyclic orientation; the three edges of the deleted old triangle can be oriented independently to orient that triangle too.

## Exact deletion-orbit certificate

The following Node.js replay covers all 14,190 triples of old edges in 40 S6-orbits. Discarding candidates with three pages is valid by monotonicity under insertion. Zero pages are allowed at internal nodes. Exactly the orbit of whole triangles has any valid completion. For one fixed triangle the histogram by number of additions 0 through 6 is (1,24,180,464,324,96,16).

```js
const S=[]; function perm(a,b=[]){if(!a.length)S.push(b);else for(const x of a)perm(a.filter(y=>y!==x),[...b,x]);}
perm([0,1,2,3,4,5]);
const V=[],E=[],N=[],G=new Uint16Array(15),pc=new Uint8Array(1<<15);
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)V.push((1<<a)|(1<<b));
for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const flip=([i,j])=>{G[i]^=1<<j;G[j]^=1<<i;};
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(V[i]&V[j])N.push([i,j]);else{E.push([i,j]);flip([i,j]);}
const idx=new Map(E.map(([i,j],k)=>[15*i+j,k]));
const maps=S.map(p=>{const w=V.map(m=>V.indexOf(p.reduce((a,x,i)=>a|((m>>i&1)<<x),0)));
  return E.map(([i,j])=>idx.get(15*Math.min(w[i],w[j])+Math.max(w[i],w[j])));});
const key=l=>l.sort((a,b)=>a-b).reduce((s,x)=>45*s+x,0);
function status(){let zero=false;for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(G[i]>>j&1){
  const n=pc[G[i]&G[j]];if(n>2)return -1;if(!n)zero=true;}return zero?0:1;}
const seen=new Set();let orbits=0,good=0,nodes=0;
for(let a=0;a<45;a++)for(let b=a+1;b<45;b++)for(let c=b+1;c<45;c++){
  const d=[a,b,c];if(seen.has(key(d)))continue;orbits++;
  for(const p of maps)seen.add(key(d.map(x=>p[x])));
  const verts=new Set(d.flatMap(x=>E[x]));d.forEach(x=>flip(E[x]));
  const C=N.filter(([i,j])=>pc[G[i]&G[j]]<=2), H=Array(7).fill(0);
  function walk(i,z,k){nodes++;if(z===1){if(k>=7)throw Error('too many');H[k]++;}
    for(;i<C.length;i++){flip(C[i]);const f=status();if(f>=0)walk(i+1,f,k+1);flip(C[i]);}}
  walk(0,status(),0);d.forEach(x=>flip(E[x]));
  if(H.some(Boolean)){good++;if(verts.size!==3||H.join()!=='1,24,180,464,324,96,16')throw Error('wrong orbit');}
}
if(orbits!==40||seen.size!==14190||good!==1||nodes!==36589)throw Error('incomplete replay');
```
