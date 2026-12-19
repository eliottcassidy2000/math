# Exact enumeration of every one-tag tower height

This extends the [minimum-leaf rigidity](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) and [near-minimum Euler product](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md) to arbitrary size. The input here is the already proved one-tag arity-list carry model, not an arbitrary finite group.

## Exact height census as a disjoint-path polynomial

Let the host tree consist of arity lists a, with root the empty list and with an edge from a to (r,a) for each r≥2. A type a has mass w(a), the product of its entries (the empty product is 1). Write μ(a) for its initial multiplicity. By the exact carry rule, height ≥h is the union over pairs (a,r) of the following events:
- μ(a)=r≥2;
- μ=1 at the next h−1 vertices on the path starting with (r,a) and continuing by prepending 2.
For h=1 the path just consists of a. The total demanded mass is m(P)=rw(a)2^(h−1), since it is rw(a) times 1+1+2+…+2^(h−2) for h≥2.

**Two distinct compatible witnesses never share a vertex.** If their sources coincide they demand different multiplicities at the source. Otherwise intersecting descending paths have comparable sources, and the deeper source belongs to the shallower path before or at the intersection. There one witness demands ≥2 and the other demands 1. Thus their compatibility is literally vertex-disjointness, with no numerical balancing test.

Put A(z)=∏_a(1−z^w(a))⁻¹, the generating function for all initial multisets. For each witness put B(P)=−z^m(P)∏_{a∈P}(1−z^w(a)). Then the generating function of towers of height <h is A(z) times the weighted disjoint-path polynomial ∑_S ∏_{P∈S} B(P), the sum over vertex-disjoint witness families including the empty family. This is direct inclusion–exclusion: at a forced multiplicity k, replace the free factor by z^(kw). To obtain exactly height h, subtract the <h series from the <h+1 series.

**A tree recursion, not subset enumeration.** For coefficient cutoff N, discard types of weight>N and paths with demanded mass>N. Let D(v) be the disjoint-path polynomial below v. The empty occupation of v contributes ∏_{c child of v}D(c); for every eligible witness starting at v add B(P) times the product of D(c) over all children c of vertices of P that lie outside P. A selected path leaves exactly those independent rooted components. This gives the full answer using finite polynomial arithmetic truncated at N.

For 2^h≤n<2^(h+1), only demanded starting masses rw(a)=2 or 3 can contribute. These are the two paths starting at the empty list with r=2 or 3, which are incompatible. This gives the two shifted Euler products on the entire interval, not just the part below the ternary threshold. Above the interval multiple independent carries can coexist; the tree recursion prices that exactly rather than counting configurations twice.

## Exact replay

Enumerates all 8,566 multisets of weight at most 20 on the 61 available arity types, compares their round-by-round merger heights against the witness test, and independently checks the disjoint-path formula through height four (511 signed terms across the four cutoffs). The replay evaluates inclusion–exclusion directly rather than relying on the faster tree recursion.

```js
console.log((function(){

const B=20, ts=[[]],wt=[1];
for(let i=0;i<ts.length;i++)for(let r=2;r*wt[i]<=B;r++){ts.push([r,...ts[i]]);wt.push(r*wt[i]);}
const name=a=>a.join(",");
const ids=new Map(ts.map((a,i)=>[name(a),i]));
const v=new Uint8Array(ts.length),H=Array.from({length:B+1},()=>[0,0,0,0,0]),idx=wt.map((_,i)=>i).sort((i,j)=>wt[i]-wt[j]);let count=0;
function visit(n,last){
 const V=new Map(ts.flatMap((a,i)=>v[i]?[[name(a),v[i]]]:[]));let h=0;
 for(;;){const D=[...V].filter(([a,r])=>r>=2);if(!D.length)break;h++; const adds=[];for(const [a,r] of D){V.delete(a);adds.push(a?r+","+a:String(r));}for(const a of adds)V.set(a,1+(V.get(a)||0));}
 const pp=[...V];H[n][h]++;count++;
 let height=0;
 for(let i=0;i<v.length;i++)if(v[i]>=2){const r=v[i];let a=[r,...ts[i]],k=1;while(v[ids.get(name(a))]===1){k++;a=[2,...a];}height=Math.max(height,k);}
 if(height!==h)throw Error("marked rule");
 if(h>=1&& n<2**(h+1)&&v[0]!==2&&v[0]!==3)throw Error("near minimum");
 for(let j=last;j<idx.length;j++){const i=idx[j],w=wt[i];if(n+w>B)break;v[i]++;visit(n+w,j);v[i]--;}
}
visit(0,0);
for(let h=1;h<=4;h++){
 for(let n=2**h;n<Math.min(2**(h+1),B+1);n++){
 let ans=0;
 for(const r of [2,3]){let d=n-r*2**(h-1);if(d<0)continue;const used=new Set([""]);let a=[r];for(let j=0;j<h-1;j++){used.add(name(a));a=[2,...a];}
 const c=Array(d+1).fill(0);c[0]=1;for(let i=0;i<ts.length;i++)if(!used.has(name(ts[i])))for(let m=wt[i];m<=d;m++)c[m]+=c[m-wt[i]];ans+=c[d];}
 if(ans!==H[n][h])throw Error(JSON.stringify([n,h,ans,H[n][h]]));
 }}

let totalTerms=0;
for(let h=1;h<=4;h++){
 const E=[];
 for(let i=0;i<wt.length;i++)for(let r=2;r*wt[i]*2**(h-1)<=B;r++){
  const w=r*wt[i]*2**(h-1),S=[i];let a=[r,...ts[i]];for(let j=1;j<h;j++){S.push(ids.get(name(a)));a=[2,...a];}
  const mask=S.reduce((m,j)=>m|(1n<<BigInt(j)),0n);E.push({w,S,mask});
 }
 const A=Array(B+1).fill(0);A[0]=1;
 for(const w of wt)for(let n=w;n<=B;n++)A[n]+=A[n-w];
 const C=Array(B+1).fill(0);
 function rec(k,m,lo,P,sign){
  totalTerms++;for(let n=0;n+lo<=B;n++)C[n+lo]+=sign*P[n];
  for(let j=k;j<E.length;j++){
   const {w,S,mask}=E[j];if((mask&m)||lo+w>B)continue;
   const Q=P.slice();for(const i of S)for(let n=B;n>=wt[i];n--)Q[n]-=Q[n-wt[i]];
   rec(j+1,m|mask,lo+w,Q,-sign);
  }
 }
 rec(0,0n,0,A,1);
 for(let n=0;n<=B;n++)if(C[n]!==H[n].slice(0,h).reduce((a,b)=>a+b,0))throw Error(JSON.stringify([n,h,C[n],H[n]]));
}
return [ts.length,count,totalTerms];


})());
```
