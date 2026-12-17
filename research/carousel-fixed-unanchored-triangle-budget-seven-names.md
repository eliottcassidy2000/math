# Exactly fourteen fixed triangle reads recover seven named circular labels

**FINITE-EXACT.** The [unframed carousel power model](https://github.com/eliottcassidy2000/abstract-structures/blob/cb1889a57eee83fe9b118b2ab07e504f91dd4138/research/carousel-unframed-power-exact-cyclic-order.md) gives ten adaptive triangle reads, and fifteen fixed reads when all triangles must meet a chosen anchor. The sharp **unrestricted fixed** cost is **14**. A bank (labels 0 through 6) is:

    012 014 016 023 025 034 135 136 145 235 246 256 346 456

It gives 720 distinct read words. The theorem concerns single named triangle orientations, not arbitrary linear combinations, false replies, or removing the names. It applies at every precision/order pair for which the source recovers triangle orientation.

## Lower bound and exact replay

Place any three nonempty disjoint blocks partitioning the names as three consecutive blocks. Swapping two blocks flips the triples meeting all three blocks and no others. Thus every 3-partition must have a transversal in the bank, as in the [anchored-read archive](https://github.com/eliottcassidy2000/abstract-structures/blob/9e4c1ad955a3d8a912ea736c2537c032294f263b/concepts/coherence-vs-cost/carousel-unbased-word-square-recovers-circular-order.md). For a singleton block v this forces the ordinary link graph at v to be connected, so every vertex appears at least five times. Certain identification requires at least twelve triples by summing degrees.

For a putative bank of size k=12 or 13 designate a maximum-degree vertex as 0, with d triangles through it. Since the other six vertices must have degree ≥5, ceil(3k/7)≤d≤3k−30. Its link is a connected d-edge graph on six vertices. Enumerate only the least binary mask of each link under the 720 relabelings of those six names. For each representative, add k−d of the 20 triples avoiding 0; discard banks with any degree outside [5,d]. Every putative optimum has a relabeling in this list. The 301 unordered 3-partitions give safe rejection masks; passing banks are checked for distinct signatures on every circular order by setting its first label to 0. Counts refer to the replay list, not isomorphism classes of whole banks.

| k | root-link representatives | banks after degrees | all cuts hit | distinguishing |
|--:|--:|--:|--:|--:|
| 12 | 13 | 1472 | 72 | 0 |
| 13 | 74 | 72948 | 9999 | 0 |

If a bank of size ≤11 existed it would violate degree connectivity. Exact replay below is independent of any search heuristic. The same direct tests on five and six names give optima six and nine, respectively (six-name example: 013,014,023,025,045,124,125,135,234).

## A Möbius strip shows why the cut rejection is not sufficient

Already on five names the triangles 013,023,024,124,134 meet every three-block partition but agree on the different circular orders 01234 and 02413. Each vertex link is a path on four names, and all pairs occur as edges, so this is a connected triangulated surface with boundary. The five boundary edges form the cycle 0–1–2–3–4–0. Euler characteristic is 5−10+5=0, hence it is a Möbius strip. In fact a five-triangle distinguishing bank would have each link a tree on four vertices. A link cannot be a star: its center and the original vertex would already use all their triangles together, leaving two further triangles to be chosen on the same three other names. Thus every link would be a path. Relabel one link to the path 1–3–2–4 at root 0; the degree condition forces the two remaining faces to be 124 and 134, hence this very collision.

This gives a finite connection to the [projective-plane selected fill](https://github.com/eliottcassidy2000/math/blob/5b2d46fe0c4b1f2a938dded74b12cb15cbb81bfd/research/hardy-nine-vertex-tournament-projective-pressure-return.md): partial faces can retain a coherent but misleading quotient. The radius at which this bank loses orientation is not a pressure-line theorem. In the present mod-two edge-comparison difference, the restriction is a genuine cocycle on the Möbius strip: evaluate it on the boundary-independent cycle 0→1→2→0, where the two orders disagree. It is not a vertex cut, even though every three-block exchange can be detected by some selected triangle.

<details><summary>Exact JavaScript replay for seven names</summary>

```js
const T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([i,j,k]);
const b=T.map((_,i)=>1n<<BigInt(i)), X=[1,2,3,4,5,6];
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const P=perm(X);
const words=P.map(p=>{const q=[0,...p],r=q.map((_,i)=>q.indexOf(i));return T.reduce((s,[i,j,k],l)=>s|(((r[i]<r[j])^(r[j]<r[k])^(r[i]<r[k]))?b[l]:0n),0n);});
const C=new Set();for(let k=0;k<3**7;k++){
  let z=k,a=[];for(let i=0;i<7;i++){a.push(z%3);z=Math.floor(z/3);}
  const w=T.reduce((s,[i,j,k],l)=>s|(a[i]!==a[j]&&a[i]!==a[k]&&a[j]!==a[k]?b[l]:0n),0n);if(w)C.add(w);
}
const cuts=[...C],lookup=new Map(T.map((a,i)=>[String(a),i]));
const renames=P.map(q=>T.slice(0,15).map(([_,j,k])=>1<<lookup.get([0,...[q[j-1],q[k-1]].sort((a,b)=>a-b)].join(","))));
function choose(n,k,f,i=0,a=[]){
  if(!k)return f(a);
  for(let j=i;j<=n-k;j++){a.push(j);if(choose(n,k-1,f,j+1,a))return true;a.pop();}
}
function scan(k){
  let graphs=0,checks=0,cutPass=0,distinct=0;
  for(let d=Math.ceil(3*k/7);d<=3*k-30;d++)choose(15,d,L=>{
    const m=L.reduce((s,i)=>s|1<<i,0);
    if(renames.some(q=>L.reduce((s,i)=>s|q[i],0)<m))return;
    const adj=Array.from({length:7},()=>[]), degrees=Array(7).fill(0);
    for(const i of L){const [o,a,b]=T[i];adj[a].push(b);adj[b].push(a);for(const v of T[i])degrees[v]++;}
    const seen=new Set([1]),que=[1];
    for(const a of que)for(const b of adj[a])if(!seen.has(b)){seen.add(b);que.push(b);}
    if(seen.size!==6)return;graphs++;
    choose(20,k-d,A=>{
      const e=degrees.slice();let mask=BigInt(m);
      for(const i of A){mask|=b[15+i];for(const v of T[15+i])e[v]++;}
      if(e.some(v=>v<5||v>d))return;checks++;
      if(cuts.some(x=>!(x&mask)))return;cutPass++;
      if(new Set(words.map(w=>w&mask)).size===720)distinct++;
    });
  }
  return [graphs,checks,cutPass,distinct];
}
if(String(scan(12))!=="13,1472,72,0"||String(scan(13))!=="74,72948,9999,0")throw Error("lower replay");
const bank="012 014 016 023 025 034 135 136 145 235 246 256 346 456".split(" ");
const mask=bank.reduce((s,t)=>s|b[lookup.get(t.split("").join(","))],0n);
if(new Set(words.map(w=>w&mask)).size!==720)throw Error("upper replay");

```

</details>
