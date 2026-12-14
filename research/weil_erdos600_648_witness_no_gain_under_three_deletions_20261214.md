# The known 648-edge host cannot gain by deleting at most three edges

At order 62 the current [unrestricted comparison](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) leaves 648 ≤ F₂(62) and F₁(62) ≤ 657. The [zero-through-four fiber ceiling](https://github.com/eliottcassidy2000/math/blob/17c603b9384bd928b11354e82981dd4ed7591553/research/hardy_erdos600_order62_zero_through_four_fiber_ceiling_20261214.md) rules out smaller-fiber changes in that pagewise template. Here we allow *any* original nonedges, including those crossing old pages: **the specific 648-edge witness cannot gain if at most three of its old edges are deleted**, regardless of how many new edges are added. This does not bound other 648-edge hosts, larger edits, or the unrestricted conjecture.

## Additions leave monotone local blockers

Given a fixed old-edge deletion set D, temporarily ignore the requirement of at least one page and test insertion of one old nonedge uv into the reduced graph. Call it eligible if that insertion respects upper cap two. Every new edge of any feasible final graph must be eligible: adding further edges cannot remove a page. Eligibility persists under enlarging D, so it suffices to build minimal deletion certificates for each old nonedge. In the original witness, only 86 old nonedges have at most five common neighbors. Others cannot be made eligible by at most three deletions because a deleted edge removes at most one common neighbor.

For each of those 86, branch only on a local violated constraint.

1. If at least three common neighbors remain, select three. At least one of their six spokes must be deleted in any completion.
2. Otherwise, if a common neighbor w has a saturated spoke (say uw), select its two current pages. To make uv eligible, a completion must either delete one of uw and vw (eliminating this new triangle), or delete a non-uw edge in at least one of the two selected old pages on uw.

This is a complete branching rule, not a heuristic choice of deletion candidates. Every old edge in a branch is present at that node. Recompute the rule to depth three and keep inclusion-minimal certificates; there are 48 of size one, 720 of size two, and 2688 of size three across 66 old nonedges. Each deletion set's eligible additions are the union of the bitsets at all certificates it contains. Neither the certification nor the final union test assumes that positive-page edges surviving a deletion stay positive.

The exact histogram is:

| Old edges deleted | 0 eligible additions | 1 | 2 | 3 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 |
| 1 | 600 | 48 | 0 | 0 |
| 2 | 179130 | 29244 | 1254 | 0 |
| 3 | 35478556 | 8864532 | 773820 | 22988 |

In each row the eligible count is at most the number deleted, which proves the claim even allowing zero-page edges in a would-be final graph. Some eligible additions cannot actually coexist, so this is an upper certificate rather than an exact neighbor count for the feasible graph space. Contrast the [local crown completion defect](https://github.com/eliottcassidy2000/abstract-structures/blob/b2e1c68ed6e558c5be7c17f8e9414342276753b6/concepts/marks/book-crown-local-completion-and-hall-defect.md): here no crown or fixed page carries the constraint; the blockers are the exact surviving neighborhood and page marks of each candidate edge.

## Standalone replay for the three-deletion layer

Counts are exact integers. The bitset union represents the distinct eligible insertion edges (not the number of certificates), and runs over all 45,139,896 triples. The single and pair layers are obtained by using only the corresponding singleton and pair certificate masks.

```js
function witness62(){
 const pair=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pair.push([i,j]);
 function has(u,v){
  if(v<12)return u<6&&v>=6&&u!==v-6;
  if(u<12)return pair[v-12].includes(u%6);
  return pair[u-12].every(x=>!pair[v-12].includes(x));
 }
 const big=new Set([0,1,2,3,6,7,10,11]);let k=0;
 const fibers=Array.from({length:27},(_,v)=>Array.from({length:big.has(v)?3:2},()=>k++));
 const A=Array.from({length:k},()=>new Uint8Array(k));
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let z=j+1;z<27;z++)if(has(i,j)&&has(i,z)&&has(j,z)){
  const F=[i,j,z].map(v=>fibers[v]).sort((a,b)=>b.length-a.length);
  for(let p=0;p<3;p++)for(let q=p+1;q<3;q++)for(let a=0;a<F[p].length;a++)for(let b=0;b<F[q].length;b++){
   if(a===b&&p===0&&F[0].length===3&&(q===1||F[2].length===3))continue;
   A[F[p][a]][F[q][b]]=A[F[q][b]][F[p][a]]=1;
  }
 }
 let pages=[0,0,0];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(A[i][j]){
  let p=0;for(let v=0;v<k;v++)p+=A[i][v]&A[j][v];
  if(p<1||p>2)throw Error("invalid page count");pages[p]++;
 }
 if(k!==62||pages[1]!==48||pages[2]!==600)throw Error("wrong graph");
 return A;
}

function blockers(A,K){
const n=A.length, ee=[], eid=Array.from({length:n},()=>new Int16Array(n).fill(-1)),words=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){eid[i][j]=eid[j][i]=ee.length;ee.push([i,j]);}
const E=ee.length,S=new Set(),base=[];
const has=(u,v)=>A[u][v]&&!S.has(eid[u][v]);
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!A[u][v]){
 let d=0;for(let w=0;w<n;w++)d+=A[u][w]&A[v][w];if(d<=2+K)base.push([u,v]);
}
function bad(u,v){
 const T=[];for(let w=0;w<n;w++)if(has(u,w)&&has(v,w))T.push(w);
 if(T.length>2)return T.slice(0,3).flatMap(w=>[eid[u][w],eid[v][w]]);
 for(const w of T)for(const x of [u,v]){
  const P=[];for(let y=0;y<n;y++)if(has(x,y)&&has(w,y))P.push(y);
  if(P.length>1)return [eid[u][w],eid[v][w],...P.slice(0,2).flatMap(y=>[eid[x][y],eid[w][y]])];
 }
 return null;
}
for(const [u,v] of base){
 const found=[],seen=new Set();
 function rec(){
   const dx=[...S].sort((a,b)=>a-b),key=dx.join(",");
   if(seen.has(key)||found.some(x=>x.every(i=>S.has(i))))return;
   seen.add(key);const f=bad(u,v);
   if(!f){found.push(dx);return}
   if(S.size===K)return;
   for(const i of new Set(f)){if(i<0||S.has(i))throw Error("bad blocker");S.add(i);rec();S.delete(i);}
 }
 rec();
 const minimal=found.filter(x=>!found.some(y=>y.length<x.length&&y.every(i=>x.includes(i))));
 words.push(minimal)
}
return{ee,base,words};
}

function three(R){
const E=R.ee.length, nW=R.base.length;const B=3;const one=new Uint32Array(E*B),two=new Uint32Array(E*E*B),th=new Map(), key=(a,b,c)=>(a<<20)|(b<<10)|c;
for(let i=0;i<nW;i++)for(const w of R.words[i]){
 const bit=(1<<(i%32))>>>0,j=i>>>5;
 if(w.length===1)one[w[0]*B+j]|=bit;
 else if(w.length===2)two[(w[0]*E+w[1])*B+j]|=bit;
 else if(w.length===3){const k=key(...w);const f=th.get(k)??[0,0,0];f[j]|=bit;th.set(k,f);}
}
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const hist={},six=[];
for(let i=0;i<E;i++)for(let j=i+1;j<E;j++){
 const p=(i*E+j)*B,a0=one[i*B]|one[j*B]|two[p],a1=one[i*B+1]|one[j*B+1]|two[p+1],a2=one[i*B+2]|one[j*B+2]|two[p+2];
 for(let k=j+1;k<E;k++){
  const q=(i*E+k)*B,r=(j*E+k)*B,t=th.get(key(i,j,k));
  const b0=a0|one[k*B]|two[q]|two[r]|(t?.[0]??0),b1=a1|one[k*B+1]|two[q+1]|two[r+1]|(t?.[1]??0),b2=a2|one[k*B+2]|two[q+2]|two[r+2]|(t?.[2]??0);
  const c=pc(b0)+pc(b1)+pc(b2);hist[c]=(hist[c]??0)+1;
  if(c>=4)six.push([i,j,k,[b0,b1,b2]]);
 }}
return{hist,six};
}

const R=blockers(witness62(),3), result=three(R);
const H={};for(const S of R.words)for(const w of S)H[w.length]=(H[w.length]||0)+1;
if(JSON.stringify(H)!==JSON.stringify({1:48,2:720,3:2688}))throw Error("certificate census");
if(JSON.stringify(result.hist)!==JSON.stringify({0:35478556,1:8864532,2:773820,3:22988}))throw Error("triple census");
console.log(result.hist);

```
