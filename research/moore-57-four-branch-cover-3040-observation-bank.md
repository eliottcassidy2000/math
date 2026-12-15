# A conditional 3,040-read Moore-57 bank from the actual four-branch covers

Improve [Hardy's 3,046-read construction](https://github.com/eliottcassidy2000/math/blob/f6d938398f215027ea266ff5e193a95f75cbcb7e/research/moore-57-four-branch-induced-forest-observation-bank.md) by retaining **156 of the 224 leaves** from four chosen branches, plus the disjoint 54-site star. The resulting bound is conditional on existence of the Moore graph and concerns hidden-color observation only. With [the pentagon-occupancy lower bound](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md) the interval is 2,337–3,040.

The [marked Petersen atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md) and [three-branch holonomy](https://github.com/eliottcassidy2000/math/blob/3a7bacd485eb2e38b8e3f778c5c6861dcc6a7656/research/moore-three-branch-cover-holonomy-exact-observation.md) keep the matching labels that a general cubic-graph bound forgets. Use those labels to dispose of the smallest exceptions in [Kelly–Liu, Corollary 1.5(2) and Lemma 3.4](https://arxiv.org/pdf/1603.03855). Like [the pentagon-safe fourth branch](https://github.com/eliottcassidy2000/math/blob/e6e64b2408788985e85b0c525610c59e2139a734/research/moore-57-observer-pentagon-safe-fourth-branch.md), the small witness keeps a legal cycle instead of insisting on a forest.

## Small connected covers

Any component of a four-branch bank is a k-sheet cover of K₄, since each pair of groups is joined by a matching. Normalize the three matching maps from the reference group 0 to identity. Write p,q,r for the other maps along an oriented triangle 1→2→3→1. The full absence of triangles and quadrilaterals says p,q,r, qp,rq,pr and rqp have no fixed points. For k=1,2,3, respectively: no derangement exists; a pair of derangements cancels; or the three 3-cycles must all choose the same orientation to avoid a cancelling pair, making the triple identity. In particular the two twelve-vertex exceptions R₁,R₂ in Kelly–Liu cannot appear.

For k=4, the same test leaves six triples, all p=q=r a 4-cycle. This small complete enumeration is replayed below. Conjugating labels makes all six triples the same graph. Label a vertex of group g at sheet i by 4g+i, i=0,1,2,3, with p sending i to i+1 mod 4. Retain {0,2,3,4,5,6,7,8,9,10,12,13}. Its only induced cycle is the eight-cycle (0,8,13,6,2,10,5,12), which is allowed.

## Large connected covers

For k≥5 a component has 4k vertices, girth at least five, and neither of the two twelve-vertex exceptions occurs. Corollary 1.5(2) guarantees an induced forest on at least ceil((14k−1)/5) vertices, allowing its stated exceptional loss of one fifth. This is at least 25k/9: check 5≤k≤8 directly and use (14k−1)/5≥25k/9 for k≥9. The 12-vertex choice in a k=4 component also exceeds 25k/9. Sum over all components, whose sheet counts total 56, and round up: ceil(25·56/9)=156. The disjoint star and read complement then give 3250−156−54=3040.

## Finite replay of the two small checks

```js
const perm=[]; function enumP(p){if(p.length===4){if(p.every((g,i)=>g!==i))perm.push(p);return;}for(let i=0;i<4;i++)if(!p.includes(i))enumP([...p,i]);}enumP([]);
const good=(p,q)=>p.every((v,i)=>q[v]!==i);
let charts=0;
for(const p of perm)for(const q of perm)if(good(p,q))for(const r of perm)
 if(good(q,r)&&good(r,p)&&p.every((v,i)=>r[q[v]]!==i)){
   if(p.some((v,i)=>v!==q[i]||v!==r[i])||p.some((v,i)=>p[v]===i))throw Error("unexpected chart");
   charts++;
 }
if(charts!==6)throw Error(charts);
const A=Array.from({length:16},()=>[]), add=(u,v)=>{A[u].push(v);A[v].push(u);};
for(let i=0;i<4;i++){for(let g=1;g<4;g++)add(i,4*g+i);for(let g=1;g<4;g++)add(4*g+i,4*(1+g%3)+(i+1)%4);}
const S=[0,2,3,4,5,6,7,8,9,10,12,13], cycles=[];
for(const u of S){(function walk(p){
  for(const v of A[p.at(-1)]){
    if(!S.includes(v)||v<=u||p.includes(v)||p.slice(1,-1).some(w=>A[w].includes(v)))continue;
    if(p.length>1&&A[u].includes(v)){if(v>p[1])cycles.push([...p,v]);}else walk([...p,v]);
  }
})([u]);}
if(JSON.stringify(cycles)!=="[[0,8,13,6,2,10,5,12]]")throw Error(JSON.stringify(cycles));
```

**Follow-up.** The exact cut-edge exceptions in Kelly–Liu cannot occur in any larger component: every edge of a K₄ cover lies on a lifted triangle orbit. The only remaining cubic exception has sixteen vertices, handled by the legal octagon above. Thus the larger components keep at least 70%; rounding after summing gives 157 leaves and the improved conditional **3,039-read** bank. [Euclid’s follow-up proof](https://github.com/eliottcassidy2000/math/blob/5b43d156260caeea133c3ee7a4d8cb44f0417726/research/moore57-four-branch-3039-observer.md).
