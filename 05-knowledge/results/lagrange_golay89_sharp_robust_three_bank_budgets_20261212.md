# Sharp budgets for one or two missing entries in three Golay banks

2026-12-12. [Littlewood's exact bank optimization](littlewood_golay89_optimal_frobenius_three_bank_budgets_20261212.md) gives 58 entries for plain coverage by three separately chosen Frobenius-invariant banks in the decoded center-zero cell. Here a bank is a set; its storage positions are pairs (bank index, syndrome), so placing the same syndrome in two banks costs two entries. After choosing the banks, an adversary may remove entries and each target must still have some ordered three-factor witness.

| Allow any loss of… | Minimum total entries | Optimal size allocation | Unordered minimizers | Minimum largest bank |
|---|---:|---|---:|---:|
| One entry | 67 | 22+22+23 | 4 | 23 |
| Two entries | 77 | 22+22+33 | 16 | 33 |

The same total-size minima hold for a stricter model where deleting one syndrome removes it from **all** banks simultaneously. All four 67-entry minimizers survive any one global label deletion; thirteen of the sixteen 77-entry minimizers survive any two global label deletions. Global robustness implies slot robustness, because every slot loss is dominated by deleting its corresponding label in all banks. This tests arbitrary individual losses, not deletion of entire eleven-element Frobenius orbits.

## Why ordered witness count alone is not enough

Use exponent coordinates for multiplication, as in the earlier note: let A,B,C be the chosen banks in Z/2047. For a target t, witnesses form a tripartite 3-uniform hypergraph with edges (a,b,c) satisfying a+b+c=t. Deleting bank entries is taking a vertex cover. One loss is safe iff each of the three coordinate projections of the witness set contains at least two values, independently at every target. For example, two witnesses sharing their C entry can both be lost in one move.

For two losses, each projection must first have size at least three, but that does not preclude a cover using two different banks. For an exact test take any one witness. Any cover must contain one of its three entries. For each of those choices throw away all witnesses hit by that entry. A second loss can kill all survivors iff the remaining witnesses have a common value in one coordinate (or there are no survivors). This is both necessary and sufficient. For global losses use the same argument with uncolored witness sets, ignoring the coordinate positions when comparing values.

## Certificate and examples

The field arithmetic and the chart setup below follow the credited Littlewood replay. The nine center-zero orbits, in bit order, have least exponent representatives 0,21,39,95,159,205,381,703,887. They have lengths 1,11,…,11. Enumerate all unordered bank triples up to the stated total. The Cartesian product must contain at least (k+1)·2047 ordered triples to endure k deletions, since otherwise some target has at most k witnesses. This is a necessary pruning condition, not a test for robustness. A rotating bitset counts distinct contributing summands in each of the three projections, truncating at k+1. For k=1 that already decides coverage. For k=2 the exact cover test finishes the surviving cases. Since banks are Frobenius-invariant, it suffices to run this last test on one target per doubling orbit; a deletion and its witness roles transport together.

- Through total 67, 113,876 candidates pass the product bound and four survive; none has smaller total. For example masks 66,136,289 (the stated nine-orbit bit chart) are pairwise disjoint and optimal.
- Through total 77, 192,696 candidates pass the product bound; 22 pass the projection test and 16 pass the exact cover test, all at total 77. For example masks 10,192,304 withstand both slot losses and global label losses. The extra six projection survivors really require the final cross-bank check.
- Size cap 22 implies total at most 66, so it fails for one loss. For two losses the only possible bank sizes less than 33 are at most 23. At cap 23, 34,104 candidates pass the product bound and none passes the projection test. This proves both minimax values without enumerating every schedule at cap 33.

The 77 minimum counts seven eleven-element orbit slots with multiplicity. The original [Golay center-zero fiber](heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md) also had 77 triple errors, but the optimizer need not consist of the seven triple orbits. This is an instance where a repeated number has an exact common unit (eleven-element Frobenius orbits) but denotes two different objects.

## Replay

```js

const M=2047,P=2048,G=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&P)a^=G;}return c};
let expo,ln,alpha;
for(alpha=2;alpha<P;alpha++){
 expo=[];ln=new Map();let z=1;while(!ln.has(z)){ln.set(z,expo.length);expo.push(z);z=mul(z,alpha)}
 if(expo.length===M)break;
}
const s=[1];for(let i=1;i<23;i++)s.push(mul(s.at(-1),2));
const F=[0];
for(let i=0;i<23;i++)for(let j=i+1;j<23;j++){
 if((i+j)%23===0)F.push(ln.get(s[i]^s[j]));
 for(let k=j+1;k<23;k++)if((i+j+k)%23===0)F.push(ln.get(s[i]^s[j]^s[k]));
}
const O=[],used=new Set,Fset=new Set(F);
for(const a of F.sort((a,b)=>a-b))if(!used.has(a)){
 let x=a,list=[];
 do{if(!Fset.has(x))throw Error("orbit");used.add(x);list.push(x);x=(2*x)%M;}while(x!==a);
 O.push(list);
}

const K=(1n<<2047n)-1n;
function rot(w,k){const z=BigInt(k);return ((w<<z)&K)|(w>>(2047n-z));}
const sets=[];
for(let m=1;m<512;m++){
 const x=O.flatMap((o,j)=>(m>>j)&1?o:[]),by=new Uint8Array(M);let B=0n;
 for(const a of x){by[a]=1;B|=1n<<BigInt(a);}
 sets.push({m,x,L:x.length,B,by});
}
sets.sort((a,b)=>a.L-b.L||a.m-b.m);
const memo=new Map();
function pair(A,B){
 const k=Math.min(A.m,B.m)*512+Math.max(A.m,B.m);
 if(!memo.has(k)){let w=0n;for(const b of B.x)w|=rot(A.B,b);memo.set(k,w);}
 return memo.get(k);
}
function coverK(w,x,k){
 const q=Array(k).fill(0n);
 for(const a of x){
  const z=rot(w,a);
  for(let j=k-1;j>=1;j--)q[j]|=q[j-1]&z;
  q[0]|=z;
  if(q[k-1]===K)return true;
 }
 return false;
}
const reps=[],marked=new Set();
for(let a=0;a<M;a++)if(!marked.has(a)){reps.push(a);let z=a;do{marked.add(z);z=2*z%M;}while(z!==a);}
function witnesses(A,B,C,t){
 const W=[];
 for(const a of A.x)for(const b of B.x){let c=t-a-b;if(c<0)c+=M;if(c<0)c+=M;if(C.by[c])W.push([a,b,c]);}
 return W;
}
function twoExact(A,B,C){
 for(const t of reps){
  const W=witnesses(A,B,C,t);
  if(W.length<3)return false;
  for(let j=0;j<3;j++){
   const remain=W.filter(h=>h[j]!==W[0][j]);
   if(!remain.length||[0,1,2].some(i=>remain.every(h=>h[i]===remain[0][i])))return false;
  }
 }
 return true;
}
function search(budget,cap,k){
 const Q=sets.filter(x=>x.L<=cap),ans=[];let checked=0,passes=0;
 for(let i=0;i<Q.length;i++){const A=Q[i];if(A.L*3>budget)break;
 for(let j=i;j<Q.length;j++){const B=Q[j];if(A.L+B.L*2>budget)break;
 if(A.L*B.L*Math.min(cap,budget-A.L-B.L)<(k+1)*M)continue;
 for(let l=j;l<Q.length;l++){const C=Q[l];if(A.L+B.L+C.L>budget)break;
 if(A.L*B.L*C.L<(k+1)*M)continue;checked++;
 if(coverK(pair(B,C),A.x,k+1)&&coverK(pair(A,C),B.x,k+1)&&coverK(pair(A,B),C.x,k+1)){
 passes++;
 if(k===1||twoExact(A,B,C))ans.push([A.L+B.L+C.L,[A.m,B.m,C.m],[A.L,B.L,C.L]]);
 }
 }}}
 return {ans,checked,passes};
}
const byM=new Map(sets.map(s=>[s.m,s]));
function globalExact(masks,k){
 const [A,B,C]=masks.map(x=>byM.get(x));
 for(const t of reps){
  const W=witnesses(A,B,C,t);if(!W.length)return false;
  for(const v of new Set(W[0])){
   const remain=W.filter(h=>!h.includes(v));
   if(!remain.length)return false;
   if(k===2&&remain[0].some(w=>remain.every(h=>h.includes(w))))return false;
  }
 }
 return true;
}
const r1=search(67,67,1),r2=search(77,77,2),u=search(69,23,2);
if(r1.ans.length!==4||r2.ans.length!==16||u.ans.length||r1.ans.some(t=>t[0]!==67)||r2.ans.some(t=>t[0]!==77))throw Error("threshold");
const g1=r1.ans.filter(t=>globalExact(t[1],1)),g2=r2.ans.filter(t=>globalExact(t[1],2));
if(g1.length!==4||g2.length!==13)throw Error('global deletion');
console.log({r1,r2,u,g1,g2});

```
