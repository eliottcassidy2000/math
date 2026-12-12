# Four site probes detect the last gap-20 completion defect

For the [3,711 inclusion-maximal marked completions](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2), in one fixed orientation, a probe asks whether a named half-offset is retained. The predicate is **“there is still a 2 at depth 23”**, which holds for exactly eight completions. It is a predicate on this finite marked residue model, not on all cap-20 prime blocks.

| Probe rule | Minimum reads | Number of optimal fixed banks |
|---|---:|---:|
| Anywhere in the envelope, no losses | 4 | 2 |
| Only inside the defect interval [210,302], no losses | 5 | 1 |
| Anywhere, one erasure at a known probe | 25 | 672 |
| One inaccurate membership bit at an unknown location, read each site once | Impossible | 0 |

Even adaptive noiseless probing needs four in the worst case, and five if restricted to the interval. Thus a remote site can strictly outperform an entirely local bank for detecting a local defect.

## The two global banks and the one local bank

Both optimal four-site banks test that 267 and 567 are omitted and 297 is retained. The fourth check can be either “39 omitted” or “275 omitted.” The local bank has to test that 215, 222, 297 are retained, while 267 and 275 are omitted. The site 288 is omitted in every positive completion but need not be read in any of those banks. Outside the specified family these tests need not classify the defect.

To see the compression, let \(X\) be an omitted set with the last defect, and \(Y\) an omitted set without it. Any probe bank must intersect every symmetric difference \(X\triangle Y\). There are 22,810 distinct such differences but only 25 inclusion-minimal ones, with size histogram 2:12, 3:6, 4:4, 5:2, 7:1. The resulting pair-separation matrix has one constraint row per minimal difference and one column per probe. Its support, not its ordinary rank, governs the read. Restricting probes to the interval intersects each difference with that interval; five singleton constraints then force all five local probes.

For the global adaptive lower bound, take the positive omitted set
`8,18,39,140,267,275,288,393,567,599,617`.
There is an opposing completion at each of these four pairwise disjoint change sets:
`{252,267}`, `{8,297}`, `{39,275,393,414}`, `{32,93,140,215,567,642}`.
A decision tree must read a site in every set along the branch for this positive, because within its unread coordinates each opponent is indistinguishable. Thus neither adaptivity nor a remote probe reduces the global worst-case below four.

## Erasure and noise

A fixed bank identifies the predicate after one known erasure exactly when it meets every opposing difference in **at least two** places. The 12 size-two differences force both probes in each; their union has 14 sites:
`8,74,252,267,270,297,353,402,480,527,528,539,557,729`.
After those sites are included, the residual constraints split into disjoint blocks. The exact additional sizes and numbers of optimal choices are:

| Remaining block | Additional reads | Choices |
|---|---:|---:|
| 32, 93, 140, 164, 215, 222, 422, 567, 588, 590, 642 | 4 | 14 |
| 360, 609 | 1 | 2 |
| 389, 555 | 1 | 2 |
| 228, 560 | 1 | 2 |
| 425, 674 | 1 | 2 |
| 39, 89, 275, 414, 620 | 2 | 1 |
| 38, 180, 464 | 1 | 3 |

The sizes add to 11; the choices multiply to 672. For a check independent of the minimum search, nine pairwise disjoint residual demands require respectively 1,1,1,1,1,2,1,1,2 reads on
`{422,588}`, `{360,609}`, `{389,555}`, `{228,560}`, `{425,674}`, `{39,275,414}`, `{93,164,590}`, `{38,180,464}`, and `{32,140,215,567,642}`.
An explicit erasure-safe bank is
`8,38,39,74,93,140,228,252,267,270,275,297,353,360,389,402,422,425,480,527,528,539,557,567,729`.

Finally, the opposing difference `{252,267}` already has distance two even under the full membership read. The two one-error balls intersect. Thus no bank with one reading per site can correct one erroneous answer; known erasures and unknown bit errors have different thresholds.

The distinction between the 24-gap local cone and its arithmetic context is operational here: the cone determines the height, but the maximal-completion constraints let distant membership act as a proxy. It does not assert that a distant edit changes that cone without changing its input.

## The different cost of reading the CRT address

Use offset residues: at each prime the observed label is a class that is allowed to stay empty (an empty half-offset class r means the ordinary starting number is −2r modulo that prime). Only **47,59,61,71,83,89** matter for the completion. At every other prime there is a class absent from the entire envelope, so an adversarial address can give that same answer for all completions. For primes above 208 this is immediate from the envelope size.

Each maximal completion gives a Cartesian product of its allowed classes at the six active primes. Those products are disjoint: if two completions had a common address, their union would pass every active prime and be admissible, contradicting inclusion maximality. The exact count is **4,200** active-prime addresses over the 3,711 completions. Nine addresses, over the eight positive completions, carry the last depth-23 defect. These are uniform finite address counts, not prime-tuple weights.

A fixed bank must hit the set of primes at which every opposing pair of completions has disjoint allowed classes. The inclusion-minimal pairs of constraints are all singletons: one each for **59,61,71,83**. Thus this is the **unique** minimum CRT bank, even if primes outside the six active ones are permitted. The lower bound is adaptive too. The positive address `(6,39,18,8,18,65)`, ordered by the six active primes, has for each of those four indispensable primes a negative address matching it at every *other* coordinate. An adaptive reader must ask all four along that positive branch. A known erasure of any of the four is impossible to repair by reading other primes once: the corresponding positive and negative can agree on all the other answers. In contrast, the site-membership decoder above can correct one known erasure by using 25 reads.

The same disjoint-address proof explains why inclusion-maximality gives automatic composite guards *throughout the envelope*, not just at size 200. If an omitted site could be added without filling a residue class, it would contradict maximality. Therefore some active prime has just one missing class and that site occupies it; every allowed start class for the completion makes it divisible by that prime. Outside the envelope, the fixed initial primes already supply guards. Under the prime-tuples conjecture this gives consecutive occurrences for the marked sets on their allowed progressions, but no unconditional occurrence is claimed.

## Replay

The first block of the program reproduces Hardy's six-base envelope and maximal completions. The new part builds opposing difference constraints and searches only the remaining hit obligations.

```js

const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const marks=[263,275,540,542,560,564],Sigs=[],maxima=[],cert=[[],[]],allMaximal=new Set();
const pools=[new Set(),new Set(),new Set(),new Set()],sizes=[];
function yes(c,msg){if(!c)throw Error(msg);}
function holes(S,p){const seen=new Set(S.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(i=>!seen.has(i));}
function row(S){const a=S.slice(1).map((v,i)=>v-S[i]);let l=a.length;for(let d=0;d<122;d++,l--)for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);return a.slice(0,l);}
const occ=S=>Q.filter(p=>p>2&&p<=S.length).every(p=>holes(S,p).length);
function pack(xs){return xs.reduce((m,x)=>m|(1n<<BigInt(x)),0n);}
function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const force=[[3,1],[5,1],[7,6],[11,9],[13,4],[17,9],[19,2],[23,6],[29,26],[31,26],[37,3],[41,37],[43,22],[53,49]];
let U,all;
for(let k=0;k<B.length;k++){
 const S=B[k];yes(S.length===124&&row(S)[0]===7&&occ(S),"boundary");
 const cuts=Q.filter(p=>p>2&&p<=125).map(p=>[p,holes(S,p)]).filter(([,H])=>H.length===1).map(([p,H])=>[p,H[0]]);
 yes(same(cuts,force),"forced classes");
 const E=Array.from({length:738},(_,x)=>x).filter(x=>cuts.every(([p,r])=>x%p!==r));
 if(k===0){U=E;all=pack(U);}else yes(same(U,E),"single-site envelope");
 const C=U.filter(x=>!S.includes(x));yes(U.length===208&&C.length===84,"universe sizes");
 const P=Q.filter(p=>p>2&&p<=208).map(p=>[p,holes(S,p).map(r=>C.filter(x=>x%p===r))]);
 yes(P.every(([,A])=>A.length),"base admissibility");
 const active=P.filter(([,A])=>A.every(r=>r.length));
 yes(same(active.map(([p])=>p),[47,59,61,71,83,89]),"active primes");
 const pairTest=active.filter(([,A])=>A.length===2);yes(pairTest.length===1&&pairTest[0][0]===47,"pair-only prime");
 const guard=active.map(([,A])=>A.map(pack)),seen=new Set();
 function go(i,m){if(i===guard.length){seen.add(m);return;}for(const x of guard[i])go(i+1,m|x);}
 go(0,0n);
 const o=[...seen].map(m=>[pop(m),m]).sort((a,b)=>a[0]-b[0]),M=[];
 for(const [n,m] of o) {
  if(!M.some(p=>(p&m)===p)){M.push(m);pools[0].add(m);}
  for(let target=8;target<=9;target++){
   if(n===target)pools[1+target-8].add(m);
   if(n===target-1)for(const x of C){const bit=1n<<BigInt(x);if(!(m&bit))pools[1+target-8].add(m|bit);}
  }
 }
 sizes.push([o.length,M.length]);
}

const N=[],Y=[];
for(const m of pools[0]){
 const w=U.filter(x=>!(m&(1n<<BigInt(x)))),a=w.slice(1).map((x,i)=>x-w[i]);
 for(let d=0;d<23;d++){for(let i=0;i+1<a.length;i++)a[i]=Math.abs(a[i+1]-a[i]);a.pop();}
 if(a.some(x=>x>1))Y.push(m);else N.push(m);
}
yes(N.length===3703&&Y.length===8,"family count");
const ix=m=>U.filter(x=>m&(1n<<BigInt(x))),k=m=>pop(m);
function ins(D){
 const R=[...new Set(D)].sort((a,b)=>k(a)-k(b)),B=[];
 for(const a of R)if(!B.some(b=>(b&a)===b))B.push(a);
 return B;
}
const DD=Y.flatMap(a=>N.map(b=>a^b)),D=ins(DD),hist={};
for(const d of D)hist[k(d)]=(hist[k(d)]??0)+1;
yes(new Set(DD).size===22810&&JSON.stringify(hist)==='{"2":12,"3":6,"4":4,"5":2,"7":1}',"minimal difference spectrum");
function minimal(D,required,base=0n){
 let size=Infinity,ans=new Set();
 function visit(m){
  const c=k(m);if(c>size)return;
  const x=D.find(d=>k(d&m)<required);
  if(x===undefined){if(c<size){size=c;ans.clear();}ans.add(m);return;}
  for(let r=x&~m;r;r&=r-1n)visit(m|(r&-r));
 }
 visit(base);
 return {size,ans:[...ans].map(ix).sort((a,b)=>a.join().localeCompare(b.join()))};
}
const local=pack(U.filter(x=>210<=x&&x<=302)),L=ins(DD.map(w=>local&w));
const A=minimal(D,1),B1=minimal(L,1),forced=D.filter(x=>k(x)===2).reduce((a,b)=>a|b,0n),E1=minimal(D,2,forced);
yes(A.size===4&&same(A.ans,[[267,275,297,567],[39,267,297,567]]),"global banks");
yes(B1.size===5&&same(B1.ans,[[215,222,267,275,297]]),"local bank");
yes(k(forced)===14&&E1.size===25&&E1.ans.length===672,"erasure banks");
const x=pack([8,18,39,140,267,275,288,393,567,599,617]),witness=[[252,267],[8,297],[39,275,393,414],[32,93,140,215,567,642]].map(pack);
yes(Y.includes(x)&&witness.every((d,i)=>N.includes(x^d)&&witness.slice(0,i).every(f=>!(d&f))),"adaptive lower bound");
console.log({A,B1,forced:ix(forced),E1:[E1.size,E1.ans.length],ex:E1.ans[0]});

const q=[47,59,61,71,83,89];
yes(Q.filter(p=>p>2&&p<=208&&!q.includes(p)).every(p=>holes(U,p).length),"other primes have a common class");
function residues(m){const W=U.filter(x=>!(m&(1n<<BigInt(x))));return q.map(p=>holes(W,p));}
const rpos=Y.map(residues),rneg=N.map(residues);
const pp=rpos.map(r=>r.map(pack)),nn=rneg.map(r=>r.map(pack));
const families=[...rpos,...rneg];
const mult=r=>r.reduce((n,x)=>n*x.length,1);
yes(families.reduce((n,r)=>n+mult(r),0)===4200&&rpos.reduce((n,r)=>n+mult(r),0)===9,"address count");
const masks=new Set();
for(const h of pp)for(const k of nn){let b=0;for(let i=0;i<q.length;i++)if(!(h[i]&k[i]))b|=1<<i;masks.add(b);}
const essentials=[...masks].filter(m=>![...masks].some(a=>a!==m&&(a&m)===a)).sort((a,b)=>a-b);
yes(same(essentials,[2,4,8,16]),"four required primes");
const addr=[6,39,18,8,18,65],v0=pack([8,18,39,140,267,275,288,393,567,599,617]);
yes(Y.includes(v0)&&residues(v0).every((R,i)=>R.includes(addr[i])),"single positive address");
for(const i of [1,2,3,4])yes(rneg.some(R=>R.every((H,j)=>j===i||H.includes(addr[j]))),"adaptive obstruction");
```
