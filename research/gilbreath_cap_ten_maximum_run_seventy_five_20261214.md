# Cap ten: exactly 75 admissible sites and a binary deep collar

A cap-ten window means a finite sequence of consecutive odd primes, all physical gaps at most ten. More generally call an offset set **admissible** if its physical offsets are even, every adjacent gap is at most ten, and at every prime the offsets omit a residue. For admissible offsets the **maximum possible number of sites is 75**, or 74 gaps. Up to translation and reversal there are exactly three maximizers. Thus no actual cap-ten window can have 76 sites. Actual realization of the 75-site bound is not established; it follows conditionally from Dickson's conjecture with the usual additional congruence guards for skipped positions.

For the normalized gap array a_i=g_i/2−1 of [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712), count depth from a_i at row zero. In every actual cap-ten window, **all cells at depths 68 through 73 that exist are binary** (height 0 or 1), and no depth ≥74 is possible. In fact all three 75-site admissible words end at height one at depth 73. This does not find the first possible binary cutoff, rule out intermediate height-two cells, or address the prime-3 wall for the full unbounded array.

This is a different comparison from the [height-three cutoff at depth 31](https://github.com/eliottcassidy2000/math/commit/02646fe2448a2a097c69754f0534769e617078bc). The [height-three collar atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/7217638b556f401aac655cf0c95171780eb895c7) applies a bounded wheel component after a hot word has fixed the address. Here the domain is all wheel components before any height restriction, and the final color is read only after checking the whole sequence of offsets.

## Exact component recursion

Work in half-offsets (divide all physical offsets by two), where adjacent differences are at most five. This does not change the odd-prime residue criterion. For the wheel P={3,5,7,11,13,17,19} of modulus 4,849,845, each prime has some missed half-residue, and one CRT translation can make all these missed residues zero at once. All sites lie among the wheel units. Split the circular unit list at gaps greater than five. A connected set with gaps at most five lies entirely in one of these components, possibly omitting sites. The replay finds the split by locating an interior long gap and scanning exactly one cycle from it. The largest initial component has 84 sites.

For a current component W, if some p>19 is saturated by W, branch over all p ways to delete one residue class. Then split the surviving sites again at gaps greater than five. Any admissible subset of W omits at least one of those residues and must remain inside one child component. Conversely if W already passes all additional prime tests, every subset of W is admissible; there is no need to branch further. At each node we may choose whichever saturated prime produces the fewest weighted children. This changes cost, not completeness. Reversal and translation preserve the constraints, so normalized components can be deduplicated. We only retain components with at least 70 sites; a deleted point never returns. Primes above the component's cardinality are automatic, so the list need only run through 83. This is an exhaustive covering-family algorithm, not a heuristic selection of candidate words.

It leaves 40 terminal covering components, visited using 89 distinct normalized states. The largest has 75 sites. Enumerate every size-k subset of those components that still has gaps at most five, deduplicate up to translation and reversal, then run the absolute-difference recursion. This gives:

| sites k | depth k−2 | height 0 | height 1 | height ≥2 |
|---:|---:|---:|---:|---:|
| 75 | 73 | 0 | 3 | 0 |
| 74 | 72 | 32 | 45 | 0 |
| 73 | 71 | 464 | 458 | 0 |
| 72 | 70 | 3,198 | 3,650 | 0 |
| 71 | 69 | 18,486 | 16,900 | 0 |
| 70 | 68 | 68,378 | 66,957 | 0 |

The size-75 rows are necessarily whole terminal components, and certify sharpness for admissible offset sets. For actual prime starts >83 every needed screen is valid (no selected prime can equal the screening prime). For starts ≤83 trial division shows the run cannot cross 113 to 127 and hence has at most 29 odd primes; these starts cannot enter the table. To make the Dickson statement precise, choose a fresh distinct prime larger than the span for each skipped interior offset, and use CRT to force that position composite without killing any selected offset. At other primes admissibility gives an allowed residue. Dickson then applies to the resulting finite family of linear forms.

## Replay

```js
const P=[3,5,7,11,13,17,19],M=P.reduce((a,b)=>a*b,1),keep=new Uint8Array(M).fill(1);
for(const p of P)for(let i=0;i<M;i+=p)keep[i]=0;
let first=-1,prev=-1,cut=-1;
for(let i=0;i<M;i++)if(keep[i]){if(first<0)first=i;if(prev>=0&&i-prev>5){cut=i;break;}prev=i;}
if(cut<0)throw Error("no wheel break");
function normalize(W){const A=W.map(x=>x-W[0]),B=W.map((_,i)=>W.at(-1)-W[W.length-i-1]);const a=A.join(),b=B.join();return a<=b?[a,A]:[b,B];}
function collect(min){
 const L=new Map();let W=[];
 const add=()=>{if(W.length>=min){const [k,a]=normalize(W);L.set(k,a);}W=[];};
 for(let t=cut;t<cut+M;t++)if(keep[t%M]){if(W.length&&t-W.at(-1)>5)add();W.push(t);}add();
 return L;
}
const more=[23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
function covers(min){
 const todo=[...collect(min).values()],seen=new Set(),out=new Map();let maxKids=0;
 while(todo.length){
  const [id,W]=normalize(todo.pop());
  if(seen.has(id))continue;seen.add(id);
  let next=null,score=Infinity;
  for(const p of more){
   if(p>W.length)break;
   if(new Set(W.map(x=>x%p)).size<p)continue;
   const kids=[];
   for(let del=0;del<p;del++){
    let a=[];const dump=()=>{if(a.length>=min)kids.push(a);a=[];};
    for(const x of W)if(x%p!==del){if(a.length&&x-a.at(-1)>5)dump();a.push(x);}dump();
   }
   const cost=kids.reduce((s,a)=>s+a.length+1-min,0);
   if(cost<score){score=cost;next=kids;}if(cost===0)break;
  }
  if(next===null)out.set(id,W);else{maxKids=Math.max(maxKids,next.length);todo.push(...next);}
 }
 return {seen:seen.size,maxKids,words:[...out.values()]};
}
function apex(W){let a=W.slice(1).map((x,i)=>x-W[i]-1);while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
function subsets(W,want,f){
 const a=[];
 function dfs(i){if(a.length===want){f(a);return;}if(W.length-i<want-a.length)return;
 if(!a.length||W[i]-a.at(-1)<=5){a.push(W[i]);dfs(i+1);a.pop();}dfs(i+1);}
 dfs(0);
}
function results(min){
 const C=covers(min);const T=[];
 for(let k=75;k>=min;k--){
  const sets=[new Map(),new Map(),new Map(),new Map(),new Map()];
  for(const W of C.words)if(W.length>=k)subsets(W,k,A=>{const [id,w]=normalize(A);sets[apex(w)].set(id,w);});
  T.push([k,k-2,...sets.map(s=>s.size),[...sets[2].values()][0]??null]);
 }
 return {seen:C.seen,maxKids:C.maxKids,num:C.words.length,T};
}
const R=results(70),T=R.T.map(x=>x.slice(0,7));
const want=[[75,73,0,3,0,0,0],[74,72,32,45,0,0,0],[73,71,464,458,0,0,0],
 [72,70,3198,3650,0,0,0],[71,69,18486,16900,0,0,0],[70,68,68378,66957,0,0,0]];
if(R.seen!==89||R.num!==40||JSON.stringify(T)!==JSON.stringify(want))throw Error("table");
if(Math.max(...[...collect(70).values()].map(x=>x.length))!==84||
 covers(76).words.length!==0)throw Error("capacity");
const prime=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1;};
const small=Array.from({length:125},(_,i)=>i+3).filter(prime);
if(small.length!==30||small[28]!==113||small[29]!==127)throw Error("small starts");
console.log(covers(75).words);
```
