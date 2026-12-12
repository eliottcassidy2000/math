# Gap-20 Gilbreath: all inclusion-maximal extensions of the height-seven bank are binary

**Proved by exact finite replay, in the residue-admissible model.** Fix one of the twelve [depth-122 boundary words](https://github.com/eliottcassidy2000/math/blob/81d5cfb71fb6ed930813d57340c610f0cd0dde27/05-knowledge/results/gilbreath_gap20_boundary_menu_and_finite_depth122_erdos_20261212.md) of apex 7, and allow extra sites only within its span. There are exactly **3,711 distinct inclusion-maximal augmentations up to reflection**, which all enter the binary alphabet by **depth 24**, sharply for this class. The maximum size is **200 sites**, attained by the same 31 sets for each of the six oriented starting shapes. By contrast, inserting just one or two sites reduces every depth-122 apex to at most **5**, not necessarily to one. These are exact results about specified marked residue sets, not existence claims for prime tuples or a general binary cutoff.

## Six shapes, one candidate envelope

Use half-offsets on [0,737]: \(x\) represents a potential prime at \(p+2x\). The six oriented words each start with the same core of 121 sites, then select 263 or 275 and one pair from (540,560), (540,564), (542,560). A set of sites is admissible if it omits a residue at every odd prime; modulus two is automatic on the actual even offsets. Reflection treats the other six words.

The fourteen singleton holes, identical for all six, occur at
```
(3,1) (5,1) (7,6) (11,9) (13,4) (17,9) (19,2)
(23,6) (29,26) (31,26) (37,3) (41,37) (43,22) (53,49)
```
in (prime, forbidden half-offset residue) notation. Every added site has to avoid them, and that is sufficient for adding a *single* site. Hence the same envelope \(U\) of 208 sites contains all possible augmentations of every shape; each starts with 124 sites, leaving 84 individually available additions. For pairs only modulus 47 can forbid a combination: its two missing classes have 2 and 4 available sites, so exactly 8 of the 3,486 pairs are forbidden. The remaining 3,478 are legal for each shape.

Compute the whole unsigned row 122 after each insertion or pair. The sole one-site insertion reaching 5 is 729, with the two apexes (5,1). The sole two-site insertion reaching 5 is {8,15}, with apexes (0,1,5). The locations are the same for all six oriented shapes. No insertion can increase the raw cap, since it only splits old gaps.

## A complete omission certificate

Let \(S\) be the chosen initial set. At a prime \(q\), inspect each class missing from \(S\), and form its subset of \(U\setminus S\). To keep some class missing, one of those subsets must be omitted in its entirety. If any such subset is empty the prime places no constraint. Only **47, 59, 61, 71, 83, 89** remain active for each shape. No prime above 208 can possibly be filled by a subset of \(U\).

Consequently every admissible augmentation is contained in \(U\setminus D\) for some \(D\) formed by taking one missing class per active prime and uniting their subsets. Conversely every such complement is admissible. Thus **inclusion-maximal augmentations correspond exactly to inclusion-minimal unions** \(D\). This gives a finite six-column mask calculation instead of testing \(2^{84}\) subsets. For clarity, even restricting to either five-prime list (47,59,61,71,83) or (47,61,71,83,89) already forces at least eight omissions. The replay counts respectively 45 and 209 size-eight omission sets in those relaxed problems, for each base.

| First menu | Second menu | Distinct full omission unions | Inclusion-maximal augmentations |
|---:|:---:|---:|---:|
| 263 | 540, 560 | 32,934 | 3,215 |
| 263 | 540, 564 | 35,992 | 3,539 |
| 263 | 542, 560 | 30,125 | 3,152 |
| 275 | 540, 560 | 26,427 | 1,978 |
| 275 | 540, 564 | 28,881 | 2,163 |
| 275 | 542, 560 | 26,427 | 1,978 |

Deduplication across starting shapes leaves 3,711 maximal sets in this orientation. All enter the binary alphabet by depth 24, by the literal unsigned row test. They remain so later by closure of \(\{0,1\}\) under absolute difference. This is **not** an upward- or downward-monotonicity claim about arbitrary residue subsets: the exact small-insertion counterexamples above are part of the result.

The full mask calculation attains eight omissions in exactly 31 ways, independently of which base was prescribed. Each optimal set contains the entire 127-site union of all six boundary words and omits 288, 414 and 617. For instance, deleting {8,18,140,252,288,414,567,617} from \(U\) is optimal. Thus the bases have different families of maximal extensions but identical size-maximizing families. This is complementary to [Noether's CRT guard covers](https://github.com/eliottcassidy2000/math/commit/62c457ba3080da852cff5630fc81b5a24c32e8d2), which instead aim to keep every skipped site composite.

## Sharp first binary row

The independent [Hardy sharp-depth replay](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) gives the same sharp bound. Scanning from the raw gaps rather than just at the boundary depth gives the full first-binary-row census, deduplicated over orientations by counting one orientation only:

| Depth | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 22 | 24 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Sets | 1 | 1,100 | 456 | 1,484 | 251 | 192 | 161 | 47 | 10 | 1 | 8 |

The eight depth-24 cases show sharpness for inclusion-maximal residue-model extensions. No other depths occur. Among the 31 size maximizers, the five with omission 39 all enter at 13. The other 26 enter at 13 (20 sets), 15 (five sets) or 16 (one set). The last omits {18,140,288,414,480,567,617,729}. These are the two components of the single-swap graph on the maximizers. To see this, join their eight-site omission masks when they differ in one exchanged site; the two components are distinguished by omission 39. The small-depth difference test separates their dynamics even though they have the same size. Again, arbitrarily chosen nonmaximal extensions are not covered by this cutoff.

## Three archive draws

- [March metagraph Jaccard twins](https://github.com/eliottcassidy2000/math/commit/507fc0d664d57a916c163a44df01b8f84c0bbdd8) distinguishes exact equality of neighborhoods from sharing summary counts. Here the six boundary words really do have the same 208-site envelope and the same 31 optimum sets; their full maximal families need not coincide.
- [July CRT window decomposition](https://github.com/eliottcassidy2000/math/commit/4f136476e0189d6f319e71b7f787020726daef6e) suggested isolating prime-local residue columns before joining. The new exact pruning test keeps only primes for which every missing class can be filled in the common envelope.
- [November two-contact restoration](https://github.com/eliottcassidy2000/math/commit/60edc7213c0e75e769bb3dd7a5b6523eb9e2b613) suggested checking heterogeneous added sites in pairs. A single insertion at one end and a pair at the other reach the same height; this is not captured by counting added sites alone.

## Exact replay

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const marks=[263,275,540,542,560,564],Sigs=[],maxima=[],cert=[[],[]],allMaximal=new Set();
const histogram={},seenTimes=new Set(),split={five:{},twentysix:{}};
function binaryTime(a){
 for(let d=0,n=a.length;n>=1;d++,n--){
  let fail=false;for(let i=0;i<n;i++)if(a[i]>1){fail=true;break;}if(!fail)return d;
  for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
 }
 throw Error("empty difference row");
}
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
 const maxPos=[[],[]];let n2=0;
 for(let i=0;i<C.length;i++){
  const x=C[i],v=row(sort([...S,x]));yes(Math.max(...v)<=5,"one insertion");
  if(v.includes(5))maxPos[0].push([[x],v]);
  for(let j=i+1;j<C.length;j++){
   const y=C[j];if(pairTest[0][1].every(A=>A.includes(x)||A.includes(y)))continue;
   n2++;const v=row(sort([...S,x,y]));yes(Math.max(...v)<=5,"two insertions");
   if(v.includes(5))maxPos[1].push([[x,y],v]);
  }
 }
 yes(n2===3478&&same(maxPos,[[[[729],[5,1]]],[[[8,15],[0,1,5]]]]),"sharp insertions");

 const guard=active.map(([p,A])=>[p,A.map(pack)]);
 function omissions(G){
  const seen=new Set();
  function go(i,m){if(i===G.length){seen.add(m);return;}for(const x of G[i][1])go(i+1,m|x);}
  go(0,0n);
  return [...seen].map(m=>[pop(m),m]).sort((a,b)=>a[0]-b[0]);
 }
 for(let j=0;j<2;j++){
  const kept=guard.filter(([p])=>p!==(j===0?89:59)),a=omissions(kept);
  yes(a[0][0]===8,"five-prime bound");cert[j].push(a.filter(x=>x[0]===8).length);
 }
 const o=omissions(guard),M=[],top=new Set();
 for(const [n,m] of o){
  if(M.some(([,p])=>(p&m)===p))continue;
  M.push([n,m]);allMaximal.add(m);
  const W=U.filter(x=>!(m&(1n<<BigInt(x)))),v=row(W);
  yes(v.length>0&&Math.max(...v)===1,"maximal binary row");
  if(!seenTimes.has(m)){
   seenTimes.add(m);const t=binaryTime(W.slice(1).map((x,i)=>x-W[i]));
   histogram[t]=(histogram[t]??0)+1;
   if(n===8){const h=(m&(1n<<39n))?split.five:split.twentysix;h[t]=(h[t]??0)+1;}
  }
  if(n===8){yes(marks.every(x=>W.includes(x)),"full optimal menu");top.add(m);}
 }
 yes(o[0][0]===8&&top.size===31,"size optimum");
 if(k>0)yes([...top].every(x=>maxima[0].has(x)),"common optimum set");
 maxima.push(top);Sigs.push([o.length,M.length]);
}
yes(allMaximal.size===3711,"distinct maximal completions");
yes(same(Sigs,[[32934,3215],[35992,3539],[30125,3152],[26427,1978],[28881,2163],[26427,1978]]),"completion census");
const misses=[...maxima[0]].map(m=>U.filter(x=>m&(1n<<BigInt(x))));
yes(same(misses[0].filter(x=>misses.every(y=>y.includes(x))),[288,414,617]),"intersection");
const visited=new Set(),components=[];
for(let i=0;i<misses.length;i++)if(!visited.has(i)){
 const v=[i];visited.add(i);
 for(let j=0;j<v.length;j++)for(let k=0;k<misses.length;k++)
  if(!visited.has(k)&&misses[v[j]].filter(x=>!misses[k].includes(x)).length===1){
   visited.add(k);v.push(k);
  }
 components.push([v.length,v.every(k=>misses[k].includes(39)),v.some(k=>misses[k].includes(39))]);
}
yes(same(components.sort((a,b)=>a[0]-b[0]),[[5,true,true],[26,false,false]]),"swap components");
yes(same(histogram,{"12":1,"13":1100,"14":456,"15":1484,"16":251,"17":192,"18":161,"19":47,"20":10,"22":1,"24":8}),"entry histogram");
yes(same(split,{five:{13:5},twentysix:{13:20,15:5,16:1}}),"optimum components");
console.log({Sigs,cert,distinct:allMaximal.size,misses:misses.length,histogram,split});
```
