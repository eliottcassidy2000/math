# The single-32 norm-120 packet cannot have class signature 4+8+16

This sharpens the [marked quotient and six class signatures](https://github.com/eliottcassidy2000/math/blob/ecfc53da4fffe093714765493e2545086c7070e1/research/moore57-norm120-single32-class-component-signatures.md). Work conditionally in a degree-57 Moore graph with an integral −8 mode of squared norm 120. The two shores are of size 60; the binary support incidence B is 8-regular and has no four-cycles. Its deficiency graphs on the two shores are cubic, with adjacency R and S and intertwiner RB=BS. Keep the [single-32 word and class model](https://github.com/eliottcassidy2000/math/blob/f6c61f48e9f5314fa7088ea11d74569af0679318/research/moore57-norm120-single-32-transversal-equivalence.md), with an initial tetrahedron on the word shore. Then:

* The putative class signature **4+8+16 is impossible**.
* In class signature **4+8+8+8**, the three eight-vertex word components and the three eight-vertex class components must all have the same specific cubic graph type (fifth adjacency list in the replay). This second assertion is necessary, not a realization.

## Why a 16-column ledger is forced

The marked quotient pairs class signature 4+8+16 (plus the letter component of order 32) with word-shore sizes 4+8+16+32. The class tetrahedron covers only the word component of size 32. Every outside word has four letter neighbors. Therefore on the word component U8 of size eight, the remaining degrees k_8 and k_16 into the class components of sizes eight and sixteen satisfy
[
k_8+k_{16}=4,qquad k_8^2/8+k_{16}^2/16=1.
]
The second equation is the diagonal component Gram equation after the four letter edges have been charged, as in the marked census. Integer bits force k_8=0, k_16=4. By column totals, each of the sixteen class vertices then has exactly two neighbors in U8.

The cubic deficiency graph D on U8 has 16 complementary edges. The 16 class vertices each pick an unordered pair of words in U8. No word pair can be picked twice (a four-cycle of the original incidence), and no pair can be a deficiency edge. Therefore the 16 projected columns are **exactly** the sixteen distinct edges of the simple complement of D. Their incidence matrix is X; their deficiency graph C must obey
[
D X=X C.
]
This last equation operates on individual columns, not their weighted component norms.

The 4+8+8+8 signature reduces to exactly the same binary test. For every size-eight word component, its four class degrees (excluding the tetrahedron with zero contact) sum to 4 across the three size-eight targets and have squared sum 8. Thus they are 2,2,0 in some order. The 16 contacted columns again pick precisely the complementary edges of D, but this time C must have component sizes 8+8. Each size-eight class component is used twice, by the 8×8 quotient column sums, so the resulting restrictions cover all six named small components.

## Exact local search and output

For e={u,v} in the complement of D, the column (DX)_e is the 8-vector counting the multiset N_D(u)⊎N_D(v). A proposed cubic class-deficiency graph C chooses three neighboring complementary edges for e. Their endpoint multiset must equal that vector. That gives a small list of unordered triples for each e. Enforce reciprocal membership, then branch on any remaining multiple choice. This is exhaustive for DX=XC with C a simple cubic graph on the named projected columns; no assumption about the other 44 words is used.

There are 19,355 labelled simple cubic graphs on eight vertices, which the script quotients by explicit permutations. The five connected types, in replay order, admit respectively 0,0,0,2,1 candidate C graphs. Both outputs of the fourth type split as **4+12**; the fifth output splits as **8+8**. In particular **no connected C16 is possible**. Both size-eight components in the last output are isomorphic to the fifth D. For the latter check their triangle count is zero and their four-cycle count is four; among the five connected D types these two counts single out that type (checked below). Sizes 4+12 from this screen are not numerical evidence for a different full quotient; that output only describes the local test.

## Node.js replay

```js
const E=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)E.push([i,j]);
const deg=new Int8Array(8),rem=new Int8Array(8).fill(7),all=[];
function gen(i,m){if(i===28){all.push(m);return}let[a,b]=E[i];rem[a]--;rem[b]--;
 if(deg[a]<3&&deg[b]<3&&deg[a]+rem[a]>=2&&deg[b]+rem[b]>=2){deg[a]++;deg[b]++;gen(i+1,m+(1<<i));deg[a]--;deg[b]--}
 if(deg[a]+rem[a]>=3&&deg[b]+rem[b]>=3)gen(i+1,m);
 rem[a]++;rem[b]++;
}gen(0,0);
const I=Array.from({length:8},()=>Array(8).fill(0));E.forEach(([a,b],i)=>I[a][b]=I[b][a]=1<<i);
function ds(N){let seen=new Set, lens=[];for(let i=0;i<N.length;i++)if(!seen.has(i)){let Q=[i];seen.add(i);for(let j=0;j<Q.length;j++)for(let k of N[Q[j]])if(!seen.has(k)){seen.add(k);Q.push(k)}lens.push(Q.length)}return lens.sort((a,b)=>a-b).join(",")}
const seen=new Set,reps=[],out=[];
for(let m of all)if(!seen.has(m)){
 const G=E.filter((_,i)=>m>>i&1),p=[];
 function perm(w){if(p.length===8){seen.add(G.reduce((r,[a,b])=>r+I[p[a]][p[b]],0));return;}for(let i=0;i<8;i++)if(!(w>>i&1)){p.push(i);perm(w|(1<<i));p.pop();}}
 perm(0);const N=Array.from({length:8},()=>[]);for(const[a,b]of G){N[a].push(b);N[b].push(a)}if(ds(N)!=="8")continue;
 const H=E.filter((_,i)=>!(m>>i&1));const D=H.map(([a,b],i)=>{
  const aim=Array(8).fill(0);for(const u of [...N[a],...N[b]])aim[u]++;
  const U=[];for(let j=0;j<16;j++)if(j!==i&&H[j].every(x=>aim[x]>0))U.push(j);
  let res=[];for(let p=0;p<U.length;p++)for(let q=p+1;q<U.length;q++)for(let r=q+1;r<U.length;r++){const t=aim.slice();for(const j of [U[p],U[q],U[r]])for(const x of H[j])t[x]--;if(!t.some(Boolean))res.push((1<<U[p])|(1<<U[q])|(1<<U[r]));}
  return res;
 });
 let nodes=0,solutions=0,hist={},one={};let seenSol=new Set();
 function go(V){
  nodes++;
  for(;;){let more=false;for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){
    if(!V[i].length||!V[j].length)return;
    let A=0,B=0;for(const m of V[i])A|=1+(m>>j&1);for(const m of V[j])B|=1+(m>>i&1);const s=A&B;
    if(!s)return;
    if(s!==3){let a=V[i].filter(m=>(1+(m>>j&1))===s),b=V[j].filter(m=>(1+(m>>i&1))===s);
       if(a.length<V[i].length||b.length<V[j].length){V[i]=a;V[j]=b;more=true}}
  }if(!more)break;}
  let i=V.findIndex(a=>a.length>1);
  if(i<0){const Q=V.map(a=>Array.from({length:16},(_,j)=>j).filter(j=>a[0]>>j&1));const d=ds(Q);solutions++;hist[d]=(hist[d]??0)+1;one[d]??=V.map(a=>a[0]);return;}
  for(const m of V[i]){let a=V.slice();a[i]=[m];go(a);}
 }
 go(D.map(v=>v.slice()));
 out.push({G,H,domain:D.map(v=>v.length),nodes,solutions,hist,one});
}
const tally=out.map(a=>a.hist);
if(all.length!==19355||JSON.stringify(tally)!==
 '[{},{},{},{"4,12":2},{"8,8":1}]')throw Error("C16");
function sig(G){
 const a=Array.from({length:16},()=>[]);for(const[u,v] of G){a[u].push(v);a[v].push(u);}
 let c3=0,c4=0;
 for(let u=0;u<a.length;u++)for(const v of a[u])for(const w of a[v])if(w!==u){
  if(a[w].includes(u))c3++;
  for(const q of a[w])if(q!==v&&a[q].includes(u))c4++;
 }
 return [c3/6,c4/8];
}
const c=out[4].one["8,8"],N=c.map(m=>Array.from({length:16},(_,j)=>j).filter(j=>m>>j&1));
const done=new Set();
for(let i=0;i<16;i++)if(!done.has(i)){
 const Q=[i];done.add(i);
 for(let j=0;j<Q.length;j++)for(const k of N[Q[j]])if(!done.has(k)){Q.push(k);done.add(k);}
 const H=Q.flatMap(j=>N[j].filter(k=>k>j).map(k=>[j,k]));
 if(Q.length!==8||String(sig(H))!=="0,4")throw Error("type");
}
if(out.filter(a=>String(sig(a.G))==="0,4").length!==1||
   String(sig(out[4].G))!=="0,4")throw Error("invariant distinguishes");
console.log(tally,out.map(a=>sig(a.G)));
```

The surviving 8+8 ledger does not certify the four-coordinate word chart, and excluding one class signature does not exclude norm 120 or Moore-57.
