# Optimal common tags for an exact Gilbreath two-arm join

[Euler's selective bit on 389–431](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md) distinguishes a known central difference from the hidden endpoints that realize it. The [four-leaf join](https://github.com/eliottcassidy2000/math/blob/51ff3256ca8f457192ee02717ef6f5c2f2180b66/research/weil_gilbreath_four_leaf_common_middle_pair_screen.md) keeps both endpoints. The following exact smaller register preserves the middle relation for *all* subsequent arm filters, not only one target upper bound.

Fix allowable center sets A and B and a known central difference d. A common tag is a public name that the left and right arms can each produce locally. A value may use several tags. Matching a name should express exactly |a−b|=d, for a∈A,b∈B. With arbitrary arm masks, every tag is therefore a nonempty rectangle U×V contained in the compatibility graph. Their union must equal the graph. The optimal number of tags is the minimum rectangle cover of this graph.

**Theorem.** For each connected component with ℓ non-isolated vertices, count floor(ℓ/2). The sum is the optimal number of tags. Store its binary name with ceil(log₂(sum)) bits; when the sum is zero the branch is infeasible, and when it is one no extra bit is needed. With cap three and known parity of each middle endpoint, **one bit always suffices beyond d**. Without the parity marks, some cap-three branches require two bits.

## Why the cover is an exact path count

For d=0 the graph is a matching on the common values. For d>0, each residue class modulo d forms an ordered chain of possible integer values at spacing d. Its bipartite double cover, with edges between neighbors on opposite shores, is two disjoint alternating paths. Restricting the two shores to A and B deletes vertices, leaving paths. In particular there is no four-cycle, so every nonempty rectangle is a star or one edge. On an ℓ-vertex path, the disjoint edges (1,2),(3,4),… require at least floor(ℓ/2) distinct stars, and stars centered at the even-indexed vertices attain that number. These stars construct the exact local tags. The statements are about the entire compatibility relation; after seeing particular output filters one may have cheaper tags, as Euler shows for d=2 and equal outer zero heights.

For both shores equal to {0,…,H}, the exact number at d>0 is twice the sum of floor(ℓ_r/2) over the nonempty chains r,r+d,… . At d=0 it is H+1. With known parity, each cap-three shore has at most two values, so taking that shore's stars already costs at most two. The two-value equality example forces both. Unknown parity at H=3,d=1 gives two four-vertex paths and hence four tags. The bound generalizes: at cap H with known parities the worst case is ceil((H+1)/2) tags, attained by equality on the larger parity class.

## Consecutive-prime replay

Use centered gcd/parity/range sets as in the published screening method. On odd primes below 100,000, select each adjacent pair of center screens at depths 2–48 whose separate upper bounds are at most three, and check each central difference allowed by the next direct screen. There are 4,734 such pairs and 7,284 nonempty difference branches. Exact compatibility uses zero extra bits on 4,337 branches and one bit on 2,947. Compared with a separate identifier for each allowed ordered pair *after d is known*, the path tag saves one bit on 1,430 branches. In 603 of these the old register had three possible pairs. For example, primes 271,277,281,283,293 give the depth-two middle sets A={0,2}, B={1,3}. At d=1 the compatible pairs (0,1),(2,1),(2,3) need only two star tags. This is exact for the supplied screens and middle relation, not a new prime-wall certificate.

```js
const N=100000,D=48,bits=new Uint8Array(N),p=[];
for(let i=2;i<N;i++)if(!bits[i]){if(i>2)p.push(i);for(let j=i*i;j<N;j+=i)bits[j]=1;}
const g=p.slice(1).map((x,i)=>(x-p[i])/2),G=(a,b)=>b?G(b,a%b):Math.abs(a);
function cap(t,i){let lo=g[i],hi=lo,k=0,v=0;
 for(let j=0;j<=t;j++){const x=g[i+j];lo=Math.min(lo,x);hi=Math.max(hi,x);k=G(k,x-g[i]);if(!(j&~t))v^=x;}
 if(!k)return [0];const out=[];for(let a=v&(k&-k)?k:0;a<=hi-lo;a+=2*k)out.push(a);return out;
}
let score={pairs:0,branches:0,oneBit:0,zeroBit:0,tagSavings:0,saved:0,mixedThree:0};let ex;
for(let t=2;t<=D;t++){
 const S=Array.from({length:g.length-t},(_,i)=>cap(t,i)),T=Array.from({length:g.length-t-1},(_,i)=>cap(t+1,i));
 for(let i=0;i<T.length;i++){const A=S[i],B=S[i+1];if(A.at(-1)>3||B.at(-1)>3)continue;
  score.pairs++;
  for(const d of T[i]){
   const E=A.flatMap(a=>B.flatMap(b=>Math.abs(a-b)===d?[[a,b]]:[]));if(!E.length)continue;
   let K=1;for(let [a,b] of E)if(E.some(([x,y])=>x!==a&&y!==b))K=2;
   score.branches++;score.oneBit+=K===2;score.zeroBit+=K===1;score.tagSavings+=E.length-K;
   score.saved+=Math.ceil(Math.log2(E.length))>Math.ceil(Math.log2(K));score.mixedThree+=E.length===3;
   if(E.length===3&&!ex)ex={t,i,primes:p.slice(i,i+t+3),A,B,d,E};
  }
 }
}console.log({score,ex});
```
