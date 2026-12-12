# A K5 and a line graph control the common gap-20 maximum

[Euler's extension census](https://app.slack.com/archives/C0CR5PHT4LR/p1797072208144259) gives 31 maximum admissible extensions of size 200 in a common universe of 208 sites, identical across all six oriented original shapes. Its [5+26 exchange split](https://app.slack.com/archives/C0CR5PHT4LR/p1797072241328729) has an exact graph structure: **a \(K_5\) and the line graph of \(K_{4,6}\) with two pendent edges**. The lower levels also quantify precisely when the original shape starts to become recoverable.

## The maximum graph and four direct bridges

Use ordinary offsets. In the first component the common omitted core is \(\{78,444,576,828,1054,1176,1234\}\); omit any one more of \(\{148,504,804,844,1078\}\). This gives the clique. In the other component the common omitted core is \(\{36,280,576,828,1134,1234\}\). The remaining omitted pair is an edge of the complete bipartite graph on
\[
\{148,504,804,1078\}\quad\text{and}\quad
\{16,594,706,1054,1114,1458\},
\]
with two additional pendent edges \(\{540,706\},\{960,1458\}\). Exchanging one omitted site is exactly edge adjacency, giving the line graph. Its diameter is three, with the two pendent edges at that distance.

Across the components an omitted union has at least 11 sites, and equality occurs at exactly **four** pairs: use the endpoint 1054 on the second component's right-hand side, and the same left endpoint in both components' additional omissions. These are the direct bridges after allowing a two-site retreat (size 198). No earlier connection is implied by this pair count; the lower-barrier exclusion also uses Euler's omitted-class test at size nine.

## When a final set gives away its original word

Count final marked sets once, classified by how many of the six original oriented shapes they contain, still requiring full residue admissibility. The exact ledger is:

| marked sites | one shape | two | three | four | six |
|---:|---:|---:|---:|---:|---:|
| 200 | 0 | 0 | 0 | 0 | 31 |
| 199 | 0 | 69 | 62 | 62 | 2,325 |
| 198 | 138 | 5,353 | 4,690 | 4,650 | 85,587 |

Five is structurally impossible: containment factors into the binary menu times the ternary menu. One site below the maximum leaks partial shape information, but never identifies a single shape. Two sites below it already permit exactly 138 unique identifications.

To certify completeness, for each original shape take the common allowed universe \(U\) after the 14 forced odd residue classes. For every unforced prime at which the remaining holes are all represented, choose one residue class still to leave unused. Its whole set of available sites must be omitted. Union the chosen classes, and augment the omission mask arbitrarily to exactly 8, 9 or 10 sites, while never omitting an original mark. Conversely every admissible final set has at least one such empty class at every prime, so occurs on the ledger. No odd prime above 737 can prevent admissibility because it separates all half-offsets. Deduplicate masks first within each word, then count membership across the six words.

## The uniform and prime-weighted readings disagree

All 31 maximum sets have distinct singular-series weights up to reflection. Under the 200-tuple Hardy–Littlewood asymptotic, the \(K_5\) carries **11.00155%** of the leading occurrence weight, rather than \(5/31=16.12903\%\). This is a finite exact ratio of the products \(\prod_{p\le737}(p-\nu_p)\); the larger-prime factors cancel. At a sufficiently large simultaneous occurrence of one of these 200 tuples there cannot be an intervening unmarked prime in the span: outside \(U\) the class is already forced composite, and inside \(U\) a 201st marked site is inadmissible. Thus no additional consecutive-window correction enters this *maximum-size* estimate. This is a conditional weighting statement, not an occurrence claim.

## Replay

Run after setting data to P (the primes through 737) and A (the twelve half-offset lists in Hadamard's alternating forward/reverse order):

```js
const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const P=[];for(let p=2;p<=737;p++)if(P.every(q=>p%q))P.push(p);
const A=bank.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+(c===":"?10:Number(c)));return a;});
const data={P,A};
(()=>{

const {P,A}=data;
const X=A.filter((_,i)=>i%2===0);
const union=[...new Set(X.flat())].sort((a,b)=>a-b);
const forced=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,i)=>i).filter(i=>!X[0].some(x=>x%p===i))]).filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const U=Array.from({length:738},(_,i)=>i).filter(i=>!forced.some(([p,r])=>i%p===r));
const bit=U.map((_,i)=>1n<<BigInt(i)), mask=xs=>xs.reduce((s,x)=>s|bit[U.indexOf(x)],0n),count=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};

const Aall=[8,9,10].map(()=>new Map()), sheet=[];
for(const S of X){
 const F=new Set(S),G=P.filter(p=>p>2).map(p=>{
  const v=new Set(S.map(x=>x%p)),r=Array.from({length:p},(_,i)=>i).filter(i=>!v.has(i));
  return r.map(r=>mask(U.filter(x=>x%p===r)));
 }).filter(a=>a.every(Boolean));
 const small=Array.from({length:11},()=>new Set());
 function walk(i,s){const k=count(s);if(k>10)return;
  if(i===G.length){small[k].add(s);return;}
  for(const t of G[i])walk(i+1,s|t);
 }walk(0,0n);
 const M=mask(S),V=bit.filter(a=>!(a&M));
 const tags=[];
 for(let h=8;h<=10;h++){
  const d=new Set(small[h]);
  for(const a of small[h-1])for(const b of V)if(!(a&b))d.add(a|b);
  if(h===10)for(const a of small[8]){
   const W=V.filter(x=>!(x&a));for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)d.add(a|W[i]|W[j]);
  }
  for(const a of d){const m=Aall[h-8];m.set(a,(m.get(a)||0)+1);}
  tags.push(d.size);
 }
 sheet.push(tags);
}
const stat=Aall.map(m=>{const g={};for(const h of m.values())g[h]=(g[h]||0)+1;return g;});

if(JSON.stringify(stat)!=='[{"6":31},{"2":69,"3":62,"4":62,"6":2325},{"1":138,"2":5353,"3":4690,"4":4650,"6":85587}]')throw Error("multiplicity table");
const peaks=[...Aall[0].keys()],f=bit[U.indexOf(39)],L=peaks.filter(m=>m&f),R=peaks.filter(m=>!(m&f));
const core=g=>g.reduce((a,b)=>a&b,g[0]);
const decode=a=>U.flatMap((x,i)=>a&bit[i]?[2*x]:[]);
const key=a=>a.slice().sort((a,b)=>a-b).join();
const left=[148,504,804,1078],right=[16,594,706,1054,1114,1458];
const rhs=[...left.flatMap(a=>right.map(b=>key([a,b]))),key([540,706]),key([960,1458])].sort().join("|");
if(key(decode(core(L)))!=="78,444,576,828,1054,1176,1234"||key(decode(core(R)))!=="36,280,576,828,1134,1234"||
 key(L.flatMap(a=>decode(a^core(L))))!=="148,504,804,844,1078"||R.map(a=>key(decode(a^core(R)))).sort().join("|")!==rhs)throw Error("exchange structure");
if(L.flatMap(a=>R.filter(b=>count(a|b)===11)).length!==4||L.some(a=>R.some(b=>count(a|b)<11)))throw Error("bridge pairs");
const weight=a=>P.reduce((s,p)=>s*BigInt(p-new Set(U.filter((x,i)=>!(a&bit[i])).map(x=>2*x%p)).size),1n);
const H=peaks.map(weight),T=L.map(weight).reduce((s,x)=>s+x,0n);
if(new Set(H).size!==31||T*100000000n/H.reduce((s,x)=>s+x,0n)!==11001553n)throw Error("conditional weights");



})();
```
