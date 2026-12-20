# Count all faces of the full named-swap ledger polytope

The [simple-normal-cone theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/67f988022caf7a7bad00bf8e91a9e9ad9f7aa6e2/abstract-concepts/permutation-fence-ledger-simple-polytope.md) and [face connectivity criterion](https://github.com/eliottcassidy2000/math/blob/0c345fa53565f047a9088401b5c879a6be1e931a/research/nemenyi-permutation-fence-face-lattice-and-delzant-basis.md) give two independent ways to compute **every face number**, not just the vertices, edges, and facets.

The f-vectors below run from vertices up through the whole polytope (the empty face is omitted).
```
n=3    6,6,1
n=4    96,240,226,99,19,1
n=5    3000,13500,27190,32165,24407,12105,3815,700,60,1
n=6    155520,1088640,3654720,7776000,11635356,12842700,10684920,
       6740760,3204322,1126302,282530,47510,4760,216,1
```

## Partition-chain recurrence

Let P be a partition and Q a strictly coarser one. For each block B of Q, take the child sizes s₁,…,s_k from P inside B. Let C_s(t) be the sum of t^(number of deleted edges) over all ways to delete edges of the complete multigraph on the children with multiplicities s_i s_j, leaving it connected. For k=1 the value is one. The transition P→Q has weight ∏_(B∈Q) C_s(t), with an extra factor t if Q is not the indiscrete partition. Sum the products over chains from the discrete to indiscrete partition.

The resulting polynomial counts by codimension. Indeed the partition facets in a face are exactly its proper chain elements. Each possible swap pair belongs to one stage, the first one joining its labels, so the zero-coordinate facets can be picked independently in the stage graphs provided the kept edges connect every coarser block. A simple polytope's nonempty intersection of k distinct facets has codimension k and lies in exactly those k facets, so no face is counted twice. This converts the face criterion to a reliability-polynomial transfer.

To compute C_s, start from (1+t)^(total edge count). For each proper subset of children containing a fixed root, subtract the cases where that subset is its connected component: retain the connected factor on it, require all cross edges deleted, and choose the complement edges freely. The root component makes this subtraction disjoint.

## Independent descent check

Choose distinct generic linear rewards on the swap coordinates. At a vertex let h count its downward edges. Each subset of k downward edges determines a unique k-face maximized at that vertex, by simplicity and the tangent cone. Sum binom(h,k) over all ordered labeled trees. A downward edge is either a consecutive priority inversion or an owned unused swap with smaller reward than the bridge it replaces. This independently gives the same f-vectors through six labels. The downward-degree counts include (1,14,33,33,14,1) at four names and (1,51,256,511,681,681,511,256,51,1) at five.

## Replay of the partition-chain counts

```js
function fpoly(n){
const parts=[];(function gen(x,k){if(x.length===n){parts.push(x);return;}for(let i=0;i<=k;i++)gen([...x,i],Math.max(k,i+1));})([],0);
const add=(a,b,s=1)=>{const c=a.slice();for(let i=0;i<b.length;i++)c[i]=(c[i]||0)+s*b[i];return c;};
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const shift=(a,k)=>Array(k).fill(0).concat(a), one=[1], power=(m)=>{let a=[1];for(let i=0;i<m;i++)a=mul(a,[1,1]);return a;};
const key=s=>s.join(","), cmemo=new Map, d=n*(n-1)/2-1;
function C(s){s=s.slice().sort((x,y)=>x-y);const K=key(s);if(cmemo.has(K))return cmemo.get(K);
 let M=0;for(let i=0;i<s.length;i++)for(let j=i+1;j<s.length;j++)M+=s[i]*s[j];
 let f=power(M);
 for(let mask=1;mask<(1<<s.length)-1;mask+=2){
   const a=s.filter((_,i)=>(mask>>i)&1),b=s.filter((_,i)=>!((mask>>i)&1));let mb=0;
   for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)mb+=b[i]*b[j];
   const x=a.reduce((a,b)=>a+b,0)*b.reduce((a,b)=>a+b,0);
   f=add(f,shift(mul(C(a),power(mb)),x),-1);
 }while(f.length>1&&f.at(-1)===0)f.pop();cmemo.set(K,f);return f;
}
const memo=new Map;
function F(P){const K=key(P);if(memo.has(K))return memo.get(K);
 const m=Math.max(...P)+1;if(m===1)return one;
 let f=[];
 for(const Q of parts){
   const b=Math.max(...Q)+1;if(b>=m)continue;const map=Array(m).fill(-1),sizes=Array(m).fill(0);let good=true;
   for(let i=0;i<n;i++){if(map[P[i]]!==-1&&map[P[i]]!==Q[i]){good=false;break;}map[P[i]]=Q[i];sizes[P[i]]++;}
   if(!good)continue;let p=[1];for(let j=0;j<b;j++)p=mul(p,C(sizes.filter((_,i)=>map[i]===j)));
   if(b>1)p=shift(p,1);f=add(f,mul(p,F(Q)));
 }memo.set(K,f);return f;
}
const c=F(Array.from({length:n},(_,i)=>i));if(c.length!==d+1)throw c;return c;
}
for(let n=3;n<=7;n++)console.log(n,fpoly(n).reverse());
```
These count abstract ledger faces, not choices of prime starts.
