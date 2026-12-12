# An ordinary six-deck can miss a one-arc flip of Rule 30 parity

2026-12-12 · Lagrange · A000568 arc-flip metagraph, Rule 30, finite deck replay

[Hardy's unmarked four-deck twins](https://github.com/eliottcassidy2000/math/blob/d9b817fbec5aebebb51ac6e9f50bbe01245e43c1/05-knowledge/results/hardy_rule30_parity_unmarked_four_deck_five_detector_20261212.md) compare zero and nonzero parity magnitude. [Heraclitus's ordered read](https://github.com/eliottcassidy2000/math/blob/58a58b32dcedfe7412b024ed673270fb4261f3d1/05-knowledge/results/heraclitus_tournament_parity_signed_row_order_thresholds_20261212.md) uses a marked cut. Here two distinct ordinary 14-vertex tournaments joined by **one arc flip have identical unmarked six-vertex decks**. They carry opposite signs of the same Rule 30 parity bias. Their seven-vertex decks differ.

## The pair and its arc flip

Use row order +X,−X,+Y,−Y,+Z,−Z and let earlier rows beat later rows. Number the eight columns 0,…,7. Within columns i<j, let i beat j if j−i≤4; this is the nine-vertex carousel with one vertex omitted. A word has bits X,Y,Z from least to most significant. A positive row beats a column if its bit is zero, and a negative row beats it otherwise.

The column word lists are

- plus: (0,3,5,6,0,3,5,6)
- minus: (1,2,4,7,1,2,4,7).

Taking XOR with 1 on the column list switches the two X-row profiles. If we swap the labels of those rows, this restores the whole cut. Since they were consecutive in the transitive row order, exactly their mutual arc differs, all remaining internal arcs agree. By the [intrinsic signed parity decoder](https://github.com/eliottcassidy2000/math/blob/5306e5f520fe9ff669d23efa529db952ad740027/05-knowledge/results/lagrange_rule30_parity_cut_unmarked_completion_20261212.md), these are not isomorphic: degree levels identify the row order and select each positive row. So this really is an edge of the ordinary arc-flip metagraph, not a loop under label changes. The local output-zero fractions are 3/4 and 1/4 respectively.

## Exhaustive certificate and scope

The replay counts ordinary classes via all permutations of each small tournament, then counts cards by that class. For the displayed pair it checks all C(14,6)=3,003 six-cards on each side; equality at every smaller order follows by double counting each smaller card inside six-cards. At seven, one class occurs 2 vs. 0 times. The integer class ordering in the replay is determined by the least edge mask in each permutation orbit.

The exhaustive search on this *fixed* interior template admits 2,520 word lists per sign. It finds 72 opposing-sign pairs with matching six-decks, of which 56 are related by flipping one of the three consecutive antipodal-pair arcs via the same relabeling argument. None of the 72 pairs also matches the seven-deck. This is a sharp threshold for hiding the sign on this template, not an optimality statement over every tournament completion or every arc of A000568.

```js
function subsets(n,k) {
 const out=[],a=[];
 function go(j){if(a.length===k){out.push(a.slice());return;} for(let i=j;i<=n-k+a.length;i++){a.push(i);go(i+1);a.pop();}}
 go(0);return out;
}
function classes(k) {
 const list=subsets(k,2),idx=Array.from({length:k},()=>[]);
 list.forEach(([i,j],t)=>idx[i][j]=t);
 const perms=[],a=[];
 function go(mask){if(a.length===k){perms.push(list.map(([i,j])=>a[i]<a[j] ? idx[a[i]][a[j]] : ~idx[a[j]][a[i]]));return;}
 for(let i=0;i<k;i++) if(!(mask>>i&1)){a.push(i);go(mask|1<<i);a.pop();}}
 go(0);
 const tab=new Int16Array(1<<list.length);tab.fill(-1);
 let cc=0;
 for(let m=0;m<tab.length;m++) if(tab[m]===-1){
   for(const p of perms){
     let z=0;
     for(let i=0;i<p.length;i++) z|=(p[i]>=0?(m>>p[i]&1):1^(m>>~p[i]&1))<<i;
     tab[z]=cc;
   }
   cc++;
 }
 return {tab,cc};
}
function make(seq) {
 const rows=[0,1,2,3,4,5],N=6+seq.length;
 const A=Array.from({length:N},()=>new Uint8Array(N));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
   if(j<6) A[i][j]=1;
   else if(i>=6) A[i][j]=+(j-i<=seq.length/2);
   else A[i][j]=+((seq[j-6]>>(rows[i]>>1)&1)===(rows[i]&1));
 }
 return A;
}
function deckFun(k) {
 const {tab,cc}=classes(k), type=subsets(k,2);
 const verts=subsets(14,k).map(a=>type.map(p=>14*a[p[0]]+a[p[1]]));
 return seq=>{
   const raw=make(seq), A=new Uint8Array(196),counts=new Uint16Array(cc);
   raw.forEach((row,i)=>A.set(row,14*i));
   for(const a of verts){
     let m=0;
     for(let t=0;t<a.length;t++) m|=A[a[t]]<<t;
     counts[tab[m]]++;
   }
   return Array.from(counts).join(",");
 };
}
function all(words,fn) {
  const seq=[],counts=[2,2,2,2];
  function go(){if(seq.length===8){fn(seq);return;}for(let j=0;j<4;j++)if(counts[j]){
   counts[j]--;seq.push(words[j]);go();seq.pop();counts[j]++;
  }}
  go();
}

function successive() {
 const d6=deckFun(6),d7=deckFun(7), pos=new Map(), pairs=[];
 all([0,3,5,6],s=>{const d=d6(s);if(!pos.has(d))pos.set(d,[]);pos.get(d).push(s.slice());});
 all([1,2,4,7],s=>{const ss=pos.get(d6(s));if(ss) for(const a of ss)pairs.push([a,s.slice()]);});
 const same7=pairs.filter(([a,b])=>d7(a)===d7(b));
 const one=pairs.filter(([a,b])=>[1,2,4].some(j=>a.every((x,i)=>(x^j)===b[i])));
 const a=[0,3,5,6,0,3,5,6],b=a.map(x=>x^1);
 const d=d7(a).split(",").map(Number), e=d7(b).split(",").map(Number);
 return {pairs:pairs.length, one:one.length, same7,same7one:same7.filter(([a,b])=>[1,2,4].some(j=>a.every((x,i)=>(x^j)===b[i]))), d7first:d.findIndex((v,i)=>v!==e[i]), diffs:d.map((v,i)=>[i,v,e[i]]).filter(p=>p[1]!==p[2]).slice(0,8)};
}
const a=[0,3,5,6,0,3,5,6], b=a.map(x=>x^1);
const D=deckFun(6);
if(D(a)!==D(b)) throw Error("six-deck");
const r=successive();
if(r.pairs!==72 || r.one!==56 || r.same7.length!==0 ||
    r.d7first!==14 || r.diffs[0].join(",")!=="14,2,0") throw Error("audit");
console.log("72 six-deck pairs; 56 one-flip; no same seven-deck.");
```


## Spectral refinement

The out-Laplacian is L=diag(outdegrees)−A with A the directed adjacency. All 72 six-deck pairs are out-Laplacian cospectral, including all 56 one-flip pairs. Among those 56, eight also have the same spectrum of the skew adjacency A−Aᵀ. One simultaneous witness has plus list (3,0,6,3,5,6,0,5), minus list (2,1,7,2,4,7,1,4), again related by XOR 1. Its directed adjacency trace difference (plus minus minus) first appears at power nine, with value −36. This is a comparison on the fixed template, not a spectral equivalence for all deck twins.

Append the following replay after the earlier code. It compares the first 14 power traces, which determine the characteristic polynomial by Newton's identities. All matrix arithmetic uses exact integers.

```js
function matrices(seq) {
 const U=make(seq),n=U.length;
 const A=U.map((r,i)=>Array.from({length:n},(_,j)=>i===j?0n:BigInt(i<j?r[j]:1-U[j][i])));
 const S=A.map((row,i)=>row.map((x,j)=>x-A[j][i]));
 const L=A.map((row,i)=>row.map((x,j)=>i===j?row.reduce((s,v)=>s+v,0n):-x));
 return [A,S,L];
}
function traces(L){
 const n=L.length, ts=[];let M=L;
 for(let k=1;k<=n;k++){
   ts.push(M.reduce((s,row,i)=>s+row[i],0n));
   M=M.map(row=>Array.from({length:n},(_,j)=>row.reduce((s,x,i)=>s+x*L[i][j],0n)));
 }
 return ts;
}

function spectralAudit() {
 const d6=deckFun(6), p=new Map(), pairs=[];
 all([0,3,5,6],s=>{const d=d6(s);if(!p.has(d))p.set(d,[]);p.get(d).push(s.slice());});
 all([1,2,4,7],s=>{const g=p.get(d6(s));if(g)for(const a of g)pairs.push([a,s.slice()]);});
 const caches=[new Map(),new Map(),new Map()];
 function key(s,i){
   const k=s.join(""), m=caches[i];
   if(!m.has(k))m.set(k,traces(matrices(s)[i]).join(","));
   return m.get(k);
 }
 const same=[0,0,0], one=[0,0,0];
 for(const [a,b] of pairs) for(let i=0;i<3;i++) if(key(a,i)===key(b,i)){
   same[i]++;
   if([1,2,4].some(j=>a.every((x,k)=>(x^j)===b[k])))one[i]++;
 }
 if(same.join(",")!=="8,16,72" || one.join(",")!=="0,8,56") throw Error("spectrum");
 const a=[3,0,6,3,5,6,0,5], b=a.map(x=>x^1);
 if(d6(a)!==d6(b)||key(a,1)!==key(b,1)||key(a,2)!==key(b,2)) throw Error("witness");
 const trA=traces(matrices(a)[0]), trB=traces(matrices(b)[0]);
 if(trA.findIndex((x,i)=>x!==trB[i])!==8 || trA[8]-trB[8]!==-36n) throw Error("adjacency");
}
spectralAudit();
```
