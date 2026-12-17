# Selective Fano–heptagon readout costs 16 and 22 triangle reports

The [whole-page minimum](https://github.com/eliottcassidy2000/math/blob/90fdb0c77b76a0b2a5bea21b5742489e6e7e8740/research/fano-heptagon-global-page-and-paley-sparse-edge-budgets.md) is 18 reports for one erasure and 23 for two, even if arbitrarily many pages are supplied. I independently checked those lower bounds by exhausting the union of page masks through size 22 in the three dihedral Fano types. The question changes if pages select *available* positions rather than make every face read mandatory: keep the seven Fano lines but choose any additional physical triangle reads. Every triangle is a face of some heptagon triangulation, since its three sides divide the remaining polygon into smaller polygons that can be triangulated independently.

In this selective model the exact minima are **16** for one erasure and **22** for two. For a fixed Fano system there are exactly **448** optimum banks for one erasure and **84** for two. These counts are of labelled banks with the Fano system fixed. They are not whole-page banks or sparse physical-edge banks on the Paley torus.

## Lower bounds and complete finite checks

Triangle incidence vectors over F₂ span the 15-dimensional cycle space of K₇. Full read rank 15 is the condition for recovering the switching class. At one erasure rank alone requires at least 16 reads. With 16 reads, the output code has codimension one and distance at least two exactly when its only nonzero parity check is all ones. Thus the nine extra triangles must XOR to the full edge mask (the seven Fano lines cover each edge exactly once), and the rank must be 15. The replay matches the XOR and sizes of two 14-triangle halves and filters by rank. It finds 448.

For two erasures every edge must occur in at least three physical triangles, since the response to flipping that one edge is a nonzero switching character. This requires at least 21 reads. At 21 the extra triangles must cover each physical edge exactly twice in addition to its Fano occurrence. No such simple multicover exists, by the exact search below. For 22 reads, degree counts of the extras have precisely three surplus units above twice per edge. Distribute those units (including possible repeats on one edge), and branch on the required remaining triangles at a most constrained edge. This provides 84 candidate masks. All have rank 15 and nonzero pairwise distinct dependency signatures, which is the distance-three condition. A single known Fano system suffices for these searches without loss of generality: arbitrary selected triangles, unlike whole polygon pages, allow full relabelling.

One choice of fixed Fano lines is
```
[[0,1,2],[0,3,4],[0,5,6],[1,3,5],[1,4,6],[2,3,6],[2,4,5]]
```
For one erasure add
```
[[0,1,4],[0,2,5],[0,3,5],[0,4,5],[0,4,6],[1,2,6],[1,3,6],[1,5,6],[2,3,4]]
```
and for two add
```
[[0,1,3],[0,1,4],[0,1,5],[0,2,3],[0,2,6],[0,4,6],[0,2,5],[1,3,6],[1,2,4],[1,2,5],[1,2,6],[2,3,4],[3,4,5],[3,5,6],[4,5,6]].
```

## Standalone replay

```js
const F=[],T=[],E=Array.from({length:7},()=>[]);let z=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)E[i][j]=E[j][i]=1<<z++;
for(let i=1;i<=7;i++)for(let j=i+1;j<=7;j++)for(let k=j+1;k<=7;k++){
 const x=E[i-1][j-1]|E[j-1][k-1]|E[k-1][i-1];
 if(!(i^j^k))F.push(x);else T.push(x);
}
function code(M,want){
 const V=new Int32Array(21),A=new Int32Array(21),D=[];let rank=0;
 for(let i=0;i<M.length;i++){
  let x=M[i],b=1<<i;while(x){const j=31-Math.clz32(x);if(V[j]){x^=V[j];b^=A[j];}
   else{V[j]=x;A[j]=b;rank++;break;}}if(!x)D.push(b);
 }
 if(rank!==15)return false;const S=new Set();
 for(let i=0;i<M.length;i++){let y=0;D.forEach((d,j)=>{if(d>>i&1)y|=1<<j});
  if(!y||(want===3&&S.has(y)))return false;S.add(y);}
 return true;
}
function half(b,n){let x=0,L=[];for(let i=0;i<14;i++)if(n>>i&1){x^=T[b+i];L.push(T[b+i]);}return [x,L];}
const H=new Map();for(let i=0;i<1<<14;i++){const [x,L]=half(0,i),k=x*16+L.length;
 const C=H.get(k)??[];C.push(L);H.set(k,C);}
let one=0;for(let i=0;i<1<<14;i++){const [x,L]=half(14,i);if(L.length<=9)
 for(const A of H.get((((1<<21)-1)^x)*16+9-L.length)??[])if(code([...F,...A,...L],2))one++;}
if(one!==448)throw Error(one);

const c=T.map(x=>Array.from({length:21},(_,i)=>i).filter(i=>x>>i&1));
const adj=Array.from({length:21},(_,i)=>c.flatMap((s,j)=>s.includes(i)?[j]:[]));
const cap=Array(21).fill(2);let tested=0,valid=0;
function dfs(L,used){
 let h=-1,sel=[],score=Infinity;
 for(let i=0;i<21;i++)if(cap[i]>0){
  const a=adj[i].filter(j=>!(used>>j&1)&&c[j].every(k=>cap[k]>0));
  if(a.length<cap[i])return;let t=1;for(let j=0;j<cap[i];j++)t=t*(a.length-j)/(j+1);
  if(t<score){score=t;sel=a;h=i;}
 }
 if(h<0){tested++;if(code([...F,...L.map(i=>T[i])],3))valid++;return;}
 function pick(start,need,v){if(!need){dfs(L,v);return;}for(let i=start;i<=sel.length-need;i++){
  const j=sel[i];if(c[j].some(k=>!cap[k]))continue;L.push(j);for(const k of c[j])cap[k]--;
  pick(i+1,need-1,v|(1<<j));for(const k of c[j])cap[k]++;L.pop();
 }}
 pick(0,cap[h],used);
}
function surplus(n,a){if(!n){dfs([],0);return;}for(let i=a;i<21;i++){cap[i]++;surplus(n-1,i);cap[i]--;}}
surplus(0,0);if(tested!==0)throw Error("21-site cover");
surplus(3,0);if(tested!==84||valid!==84)throw Error([tested,valid]);
```

An exact local cover and a global switching certificate are checked separately. The comparison is with [the four-chart erasure question](https://github.com/eliottcassidy2000/math/blob/e0db18b21b4293db86e3eea1a4c86a69b6d22e86/research/fano-heptagon-four-charts-sharp-erasure-recovery.md), [the marked Paley periods](https://github.com/eliottcassidy2000/abstract-structures/blob/484478eaddb43fd1a0fdf49ab794381df6adf7a1/abstract-concepts/paley-seven-fano-frieze-two-integral-periods.md), and [the private quartic phases](https://github.com/eliottcassidy2000/math/blob/c9e8eef19c0b69e294add998edb8cd97017ea031/research/gilbreath-quartic-intercept-fixed-fault-budget.md). It neither prices constructing the necessary pages nor transfers a finite wheel certificate to actual prime runs.

## How many pages actually make an optimal selective bank available?

Count the seven Fano lines as already supplied. For the remaining selected triangles, ask for the smallest collection of whole triangulations whose face union **contains** those triangles (no need to query other faces). Minimizing physical reads first, the minimum offering-page counts are **four for one erasure and six for two**. These minima hold in each of the three dihedral Fano types. In particular five pages do not offer an optimal 22-report bank, even when some of their faces may be left unread. They may still offer a bank of greater size; this table does not address that mixed tradeoff.

Choose representatives by relabelling the Fano system in the displayed witness with the following lists (the entry in position i replaces vertex i). Each row lists page-cover minimum → number of optimal selective read masks, not number of different page covers.

| Fano relabelling | 16-report banks | 22-report banks |
|---|---|---|
| 0,1,2,3,4,5,6 | 4→48, 5→236, 6→153, 7→11 | 6→38, 7→20, 8→25, 10→1 |
| 0,1,2,3,5,4,6 | 4→41, 5→198, 6→182, 7→26, 8→1 | 6→24, 7→14, 8→46 |
| 0,1,3,2,6,4,5 | 4→35, 5→168, 6→203, 7→35, 8→7 | 6→28, 7→14, 8→28, 10→14 |

For verification, retain the lists of extra triangle masks `[...A,...L]` when the one-erasure test passes and `L.map(i=>T[i])` when the two-erasure test passes in the preceding replay. Relabel the vertices in both the Fano system and those lists by the indicated permutation (leave the polygon order itself unchanged). For each list let `S` be its current supplied subset. Select one unsupplied triangle, then recurse over the 42 pages containing that triangle:

```
d(S) = 1 + min_{page P containing the selected missing triangle} d(S ∪ (P ∩ target));
d(target) = 0.
```

Every page cover must include at least one page through that named triangle, so the recursion is exact. Memoize by the target-face mask (at most 15 bits). The three types can be independently verified by assigning the seven nonzero binary vectors to the seven labels, deduplicating the 30 resulting line sets, and reducing those sets under all 14 polygon rotations and reflections. Thus no circular placement is missing. This extra check distinguishes an optimal number of physical reports from an optimal number of charts making those reports possible.
