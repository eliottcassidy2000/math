# Ternary Lucas supports: exact near-full banks that can lose two reports per site

Let N=3^k and d=(3^k−1)/2. The base-three digits of d are all 1, so an indexed Lucas window sees the cyclic translate of S={0,1}^k (ordinary base-three digits). [Pairwise overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/1a153c0c83fd448fc436a587c5eb3bb0fd605889/research/gilbreath-odd-lucas-clique-cover-and-unbounded-rounding-loss.md) says we can omit only one start if every site must retain all but one of its |S| reports. What if each site can lose **two** reports? The exact answer through five ternary digits is:
 
| Circle size | Largest set of omitted starts | Minimum read bank | Rounded simple counting bound |
|---:|---:|---:|---:|
| 9 | 4 | 5 | 5 |
| 27 | 5 | 22 | 21 |
| 81 | 7 | 74 | 71 |
| 243 | 10 | 233 | 228 |

In particular at 243 sites the rounded lower bound misses by five, even though we permit a second omission on each site. One optimal omission set is {0,7,21,62,69,124,137,158,175,200}. These are distinct indexed starts, and the coverage target at N=243 is 30 reports per site.

## Exact obstruction: triples and balanced ternary

The omitted starts B are allowed iff no three elements of B lie in the same translate of −S. One can equally test translates of S, since −S is a translate of S (complement every digit). For prescribed sites a,b,c, express b−a and c−a in their unique balanced ternary representations mod 3^k, with digits −1,0,1. They lie in a common translated S iff **no slot has opposite nonzero digits across those two differences**. Indeed, inside the same S, a positive difference forces the anchor's digit to be zero, and a negative difference forces it to be one. Conversely choose a consistent anchor digit in every slot; the two compatible difference words then supply exactly the other two S addresses. This criterion concerns three-way intersection, not the already known pairwise clique.

## Exhaustive proof of the finite frontier

Translate an optimal omission set to contain 0. For a chosen pair of positions (i,j), precompute the union of all translates containing both. No third selected position may lie in that union. In a recursive branch, when adding j remove from the candidate mask the unions for (i,j) for all previously selected i. The remaining increasing-order additions are all and only the feasible extensions. Truncate only if even all remaining candidates cannot beat the record. The replay derives each optimum without assuming a formula at large k.

```js
function search(k){
 const N=3**k,S=Array.from({length:N},(_,i)=>i).filter(i=>!i.toString(3).includes("2"));
 const P=Array.from({length:N},(_,i)=>1n<<BigInt(i)),full=(1n<<BigInt(N))-1n;
 const F=Array.from({length:N},()=>Array(N).fill(0n)), index=new Map(P.map((p,i)=>[p,i]));
 for(let z=0;z<N;z++){
  const G=S.map(x=>(x+z)%N),m=G.reduce((v,i)=>v|P[i],0n);
  for(const i of G)for(const j of G)F[i][j]|=m;
 }
 const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 let best=0,W=[];
 function run(a,b){
  if(a.length>best){best=a.length;W=a.slice();}
  let n=pc(b);
  while(b&&a.length+n>best){
   const v=b&-b,j=index.get(v);b^=v;n--;
   let z=b;for(const i of a)z&=~F[i][j];
   run([...a,j],z);
  }
 }
 run([0],full^1n);
 for(let z=0;z<N;z++)if(W.filter(x=>S.includes((x-z+N)%N)).length>2)throw Error(W);
 return best;
}
if([2,3,4,5].map(search).join()!=="4,5,7,10")throw Error("frontier");
```

The [complementary-bit binary tiling](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md) attains its counting bound, but the all-ones ternary mask has carries and a triple test. This is an indexed-covering result. It neither assumes that ternary coefficient residues expose exactly these integer sites nor addresses the leading prime wall.
