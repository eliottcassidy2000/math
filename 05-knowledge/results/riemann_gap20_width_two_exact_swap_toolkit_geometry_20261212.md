# Two-dial geodesics use 12 swap types, with 432 optimal toolkits

On the gap-20 wheel lifted by {103,127}, forbidding simultaneous changes of three or more CRT residues can force a longer trip through the [unique 844 pivot](https://github.com/eliottcassidy2000/math/commit/0f328c10c276f404ce24da3a6fa1ca41419e74d8). Yet it makes a shared physical swap toolkit **smaller**: 12 literal pairs suffice for all 130 shortest width-two trips, instead of the [18 required for every unconstrained shortest physical trip](https://github.com/eliottcassidy2000/math/commit/12ce32bb26aa666e1f1ed436e0ab3671c610e49c). All budgets retain six bases and the worse endpoint's depth cap. Insertions and deletions do not consume labels, although they still cost actions. Swap positions and lengths use ordinary offsets.

| Route demand on the same lift | Minimum literal toolkit | Minimum lengths |
|---|---:|---:|
| Shortest within width two | 12 | 12 |
| Shortest within width two, with least total dial changes as a tie-break | 12 | 12 |
| Both the fast physical geodesics and shortest width-two routes supported | 18 | 18 |
| Both the fast physical geodesics and dial-optimal shortest width-two routes supported | 20 | 20 |

Here the fast physical benchmark admits every exact wheel image in a shortest path, with no limit on successive changes of CRT coordinates. The width-two benchmark requires one coherent address trajectory throughout.

## Exact toolkit geometry

Without the dial-total tie-break, there are five forced literal pairs. The optional part splits into five disjoint tool spaces: three require one of three labels, and two require one of four two-label choices. Their exchange graphs, where an edge replaces just one tool, are respectively three copies of a triangle and two copies of the four-vertex path. Therefore the full set of minimum toolkits is the Cartesian product
```
                  K₃ □ K₃ □ K₃ □ P₄ □ P₄ .
```
It has exactly 432 toolkits and diameter nine. The same counts hold for the absolute-length bank. This 432 is a product of small finite choices, not the 432-vertex cancellation component despite their equal sizes.

With the lexicographic dial-total requirement, **11** literal labels become forced and there are just **two** minimum toolkits. One switches 594 with 1176, the other 594 with 1054; otherwise the toolkits agree. Thus the minimum cost can stay fixed while all but one choice is lost. If each mode's forced labels are protected, withstanding the loss of any one other literal label costs 19 in the board-optimal mode and 13 in the dial-optimal mode. The latter is not a claim of stronger raw redundancy: it protects 11 labels instead of five.

## Coherence and exact minimization

Use the [counting replay for the unique gate](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec). Its two arms terminate at fixed, compatible pivot addresses. Each arm adds a required omission on every action at the optimum, possibly pairing it with a disappearing omission. Retain the sets of physical swap labels of its board paths rather than their multiplicities. Reverse the second arm; the unordered swap labels are unchanged. Taking the union of one option from each arm and the crossing label gives all legal tool options for the pair. The 130 lists contain 370 distinct pair-indexed sets at the shortest length and 150 after requiring minimum dial cost. All caps are enforced in the recurrence, not afterward.

Optimizing one option per required row uses the [same exact disjunctive search](https://github.com/eliottcassidy2000/math/commit/12ce32bb26aa666e1f1ed436e0ab3671c610e49c) as for the fast toolkit. Forced labels are removed, redundant options and rows discarded, then disjoint remaining label spaces separate. The small spaces also let us exhaust every minimum choice and calculate its exchange graph. For the combined demands simply concatenate the width-two rows and the fast rows after identifying common labels. This does not require one route to be both fast and width two, which is impossible for many endpoint pairs.

## Archive connections

- [Neutral exchanges at a marked totient cusp](https://github.com/eliottcassidy2000/math/commit/1963a666ff7b7374164f4e687aa864945c40e774) separate the existence of a minimum from uniqueness of its witnesses. Here a secondary constraint leaves the optimum value unchanged but collapses the minimum family.
- [Two-dial guard-cover components at cap 241](https://github.com/eliottcassidy2000/math/commit/e58ae41dbb1d6a3b1c0ca506eb3b8ab9aef22c85) identify a local exchange graph after retaining exact prime labels. Here the exchange graph belongs to toolkits, not to the board or address paths themselves.
- [Three-color Kneser harmonic factors](https://github.com/eliottcassidy2000/math/commit/f2174ec402233ad97e9936905f0cae369e227d88) split a large marked read into small reusable pieces. The factorization here is a literal Cartesian product after eliminating shared forced labels, not a spectral analogy.

## Replay

Use the [width-two counting replay](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec) through the function `arm`, leaving out `const totals=` and the output below it. In `arm`, change the final array to `[n,z.w,z.total,z.opt,BigInt(z.t.size),BigInt(z.s.size),z.t,z.s]`. Copy the three functions `minimize`, `solve`, and `eraseRows` from the [fast toolkit replay](https://github.com/eliottcassidy2000/math/commit/12ce32bb26aa666e1f1ed436e0ab3671c610e49c). Then append the code below. To verify the joint rows, call `joint(fam[1],labels,false)` and `joint(fam[1],labels,true)` with the **fast** replay's two inputs (run it in a separate scope to avoid confusing the two label arrays).
```js
const labels=[],mp=new Map();
const decodeMask=x=>U.flatMap((v,i)=>x&ids[i]?[2*v]:[]);
function decode36(s){let n=0n;for(const v of s)n=36n*n+BigInt(parseInt(v,36));return n;}
function register(a,b){const q=a^b;if(pop(q)!==2)return 0n;
 const key=decodeMask(q).join(",");if(!mp.has(key)){mp.set(key,labels.length);labels.push(decodeMask(q));}
 return 1n<<BigInt(mp.get(key));
}
function armBank(a,S){
 return [...new Set([...S].map(text=>{
  let n=0n,u=a;
  for(const s of text.split("/").filter(Boolean)){const v=decode36(s);n|=register(v,u);u=v;}
  return n;
 }))];
}
const gate=register(X,Y),both=[[],[]], metadata=[...L,...K].map(()=>new Map()), arms=[[],[]];
for(const [i,a] of L.entries())for(const [j,b] of K.entries()){
 const d=Math.max(entry0(a),entry0(b)),v=arm(a,X,d,gates[0][0],39),w=arm(b,Y,d,gates[0][1],18);
 metadata[i].set(d,v[1]);metadata[j+L.length].set(d,w[1]);
 for(let mode=0;mode<2;mode++){
  const A=armBank(a,v[6+mode]),B=armBank(b,w[6+mode]);
  both[mode].push([...new Set(A.flatMap(z=>B.map(x=>String(gate|z|x))))]);
  arms[mode].push([i,j,d,A.map(String),B.map(String)]);
 }
}
const lengths=[...new Set(labels.map(x=>x[1]-x[0]))], bits=labels.map(a=>1n<<BigInt(lengths.indexOf(a[1]-a[0])));
const ranges=both.map(rs=>rs.map(a=>[...new Set(a.map(x=>String(bits.reduce((s,t,i)=>(BigInt(x)>>BigInt(i)&1n)?s|t:s,0n))))]));

function optimum(rows,labels,reward=false){
 const a=reward?eraseRows(rows):{F:0n,B:rows};
 const z=minimize(a.B),p=z.parts.map(o=>solve(o.rs));
 const M=p.reduce((s,q)=>s|q.best,z.forced|a.F);
 if(a.B.some(row=>row.every(x=>(BigInt(x)&M)!==BigInt(x))))throw Error("certificate");
 return labels.filter((_,i)=>M>>BigInt(i)&1n);
}
const outcome=[...both.map(q=>optimum(q,labels)),...ranges.map(q=>optimum(q,lengths)),
 ...both.map(q=>optimum(q,labels,true))];
if(outcome.map(x=>x.length).join()!=="12,12,12,12,19,13")throw Error("budgets");
if(both.map(q=>q.reduce((s,a)=>s+a.length,0)).join()!=="370,150"||
   metadata.some(x=>new Set(x.values()).size>1))throw Error("row labels");
const dec=minimize(both[0]),dec2=minimize(both[1]);
const must=x=>x.toString(2).split("1").length-1;
if(must(dec.forced)!==5||must(dec2.forced)!==11)throw Error("forced");
for(const [mode,z] of [dec,dec2].entries()){
 const shapes=[];
 for(const a of z.parts){
  const k=solve(a.rs).n,V=[],B=[];
  for(let m=a.m;m;m&=m-1n)V.push(m&-m);
  function choose(i,n,x){
   if(!n){if(a.rs.every(q=>q.some(t=>(x&t)===t)))B.push(x);return;}
   for(;i<=V.length-n;i++)choose(i+1,n-1,x|V[i]);
  }
  choose(0,k,0n);
  shapes.push(B.map(x=>B.filter(y=>x!==y&&must(x&~y)===1).length).sort((a,b)=>a-b).join(""));
 }
 if(shapes.sort().join(",")!==(mode===0?"1122,1122,222,222,222":"11"))throw Error("toolkit graph");
}
function joint(physical,physicalLabels,byLen){
 const lab=x=>byLen?x[1]-x[0]:x.join(",");
 const keys=[...new Set(physicalLabels.map(lab).concat(labels.map(lab)))];
 function cast(A,L){
  const b=L.map(v=>1n<<BigInt(keys.indexOf(lab(v))));
  return A.map(q=>q.map(x=>String(b.reduce((m,z,i)=>BigInt(x)>>BigInt(i)&1n?m|z:m,0n))));
 }
 const a=cast(physical,physicalLabels);
 const minima=both.map(q=>optimum(a.concat(cast(q,labels)),keys).length);
 if(minima.join()!=="18,20")throw Error("joint minima");
 return minima;
}
```
