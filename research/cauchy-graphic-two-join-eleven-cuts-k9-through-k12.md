# Exactly eleven extra cuts for two-edge joins on K9 through K12

In the same **fixed original vertex coordinates plus binary cut coordinates** model as [Hardy's K4–K8 result](./hardy-graphic-two-join-exact-small-cut-banks.md), the exact minimum on each of K9, K10, K11 and K12 is **11**. There is a jump from 7 at K8 to 11 at K9. The upper bank is valid over every target field. This is not a lower bound for arbitrary hull embeddings.

Label each vertex by its bit vector of cut memberships. For any four distinct vertices, each of their three partitions into two pairs needs a coordinate constant on each pair and different across the pairs. This is exactly Hardy's disjoint-edge condition. Fix two vertices a,b and complement cuts to put a at zero. Among coordinates where they differ, the projections of all other vertices must be an antichain: for two other vertices u,v, the crossing partitions (a,u)|(b,v) and (a,v)|(b,u) require both ordered disagreements of their projections. For n=9 there are seven other vertices, so four coordinates are insufficient by the antichain bound binom(4,2)=6. Every pair has Hamming distance at least 5.

## Excluding ten cuts

It suffices to exclude a 9-vertex bank of length exactly 10; append unused coordinates if necessary. A 9-word bank at length 10 must have a pair at distance 5: distance at least 6 would give total pair distance at least 216, but ten cuts contribute at most 200. Translate and permute so that this pair is 0 and 31. A third vertex can be normalized under the stabilizer of that pair by keeping its ones first within the first five and last five coordinate blocks. For each such normalized third row, the exact search takes all compatible remaining rows in increasing order; any orbit of a putative bank occurs in the search.

For faster pruning, a pair of words with opposite weight parity has distance at least 5 and a same-parity pair at least 6. Among nine words this costs at least 196 in the aggregate. Therefore the sum of already incurred excess above the parity-dependent pair minima, the least penalty for completing the current parity counts, and the least loss in available cut capacity from current column counts can never exceed 4. For a coordinate presently split with larger side of size b, its final contribution to pair distance is at most k(9−k), k=max(b,5). Each term is a lower bound on an independent component of the same total-distance inequality, so their sum is a valid prune. The replay visits 113,708 nodes and finds no ten-cut bank.

## Eleven-cut witness for twelve vertices

Here are the 12 rows, with bits indexing cuts:
```
0, 1477, 907, 1814, 1581, 1115, 183, 366, 732, 1464, 881, 1762.
```
This is a normalized order-12 Hadamard sign matrix with its constant column removed. In fact **any** normalized Hadamard matrix of order N gives an (N−1)-cut bank for N vertices. For a fixed desired bipartition of four distinct rows, its unoriented pattern indicator expands to one eighth times a constant, six signed degree-two products, and the degree-four product (its sign is positive because the desired pattern has two signs of each kind). Summing over columns annihilates all six pair products by orthogonality. The surviving sum is (N + sum of the fourfold products)/8. The constant column has fourfold product +1, so this is strictly positive; that column itself supplies no separating cut. Restricting the 12-row witness gives the same 11-cut upper bound for 9–11 vertices. The all-field claim only uses a cut difference of 1 or −1.

## Exact replay

```javascript

function solve(n,m){
const Z=1<<m, mask=Z-1,pop=new Uint8Array(Z);for(let i=1;i<Z;i++)pop[i]=pop[i>>1]+(i&1);
const base=5*n*(n-1)/2+Math.floor(n/2)*(Math.floor(n/2)-1)/2+Math.ceil(n/2)*(Math.ceil(n/2)-1)/2;
const budget=m*Math.floor(n*n/4)-base;
function oct(a,b,c,d){const x=a^b,y=a^c,z=a^d;return !!((~x&y&z)&&(x&~y&z)&&(x&y&~z));}
function cost(x){return pop[x]-5-((pop[x]&1)?0:1);}
let w=[0,31], seen=0, per=[];const all=Array.from({length:Z},(_,i)=>i).filter(x=>pop[x]>=5&&pop[x^31]>=5);
let counts=Array.from({length:m},(_,i)=>(31>>i)&1);
function dfs(C,spent,odd){
 seen++;
 if(w.length===n)return w.slice();
 if(w.length+C.length<n)return null;
 for(let j=0;j<C.length;j++){
  if(w.length+C.length-j<n)return null;
  const x=C[j],o=odd+(pop[x]&1);let v=spent;for(const y of w)v+=cost(x^y);
  if(v>budget)continue;
  let extra=Infinity;for(let r=o;r<=o+n-w.length-1;r++)extra=Math.min(extra,(r*(r-1)+(n-r)*(n-r-1))/2-(base-5*n*(n-1)/2));
  for(let s=0;s<m;s++)counts[s]+=(x>>s)&1;
  let defect=0;for(let s=0;s<m;s++){let k=Math.max(counts[s],w.length+1-counts[s],Math.ceil(n/2));defect+=Math.floor(n*n/4)-k*(n-k);}
  if(v+extra+defect<=budget){
   const L=[];for(let f=j+1;f<C.length;f++){const y=C[f];if(pop[x^y]<5||v+cost(x^y)>budget)continue;
    let ok=true;for(let a=0;a<w.length&&ok;a++)for(let b=a+1;b<w.length;b++)if(!oct(w[a],w[b],x,y)){ok=false;break;}
    if(ok)L.push(y);
   }
   w.push(x);const r=dfs(L,v,o);w.pop();if(r)return r;
  }
  for(let s=0;s<m;s++)counts[s]-=(x>>s)&1;
 }
 return null;
}
for(let i=0;i<=5;i++)for(let j=0;j<=m-5;j++){
 const a=((1<<i)-1)|(((1<<j)-1)<<5);if(!all.includes(a))continue;
 w.push(a);for(let s=0;s<m;s++)counts[s]+=(a>>s)&1;
 const C=all.filter(y=>pop[a^y]>=5&&oct(0,31,a,y));
 const old=seen,res=dfs(C,cost(a)+cost(a^31),1+(pop[a]&1));per.push([i,j,C.length,seen-old]);if(res)return{n,m,seen,per,res};
 w.pop();for(let s=0;s<m;s++)counts[s]-=(a>>s)&1;
}
return{n,m,seen,per,res:null};
}
const check=solve(9,10);
if(check.res!==null||check.seen!==113708)throw Error(JSON.stringify(check));
const w=[0,1477,907,1814,1581,1115,183,366,732,1464,881,1762];
for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)
 for(let c=b+1;c<12;c++)for(let d=c+1;d<12;d++){
   const x=w[a]^w[b],y=w[a]^w[c],z=w[a]^w[d];
   if(!(2047&~x&y&z)||!(2047&x&~y&z)||!(2047&x&y&~z))
     throw Error([a,b,c,d]);
 }
```

The jump is in the marked cut-bank model. As in the earlier results, the arcs do not change the underlying two-edge join question.
