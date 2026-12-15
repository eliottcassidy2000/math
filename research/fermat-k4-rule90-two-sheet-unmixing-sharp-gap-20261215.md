# Two Rule 90 sheets in marked K4 tiles: exact unmixing depth

Use the [directed square with its two marked diagonals](https://github.com/eliottcassidy2000/math/blob/f5ae51392ffee679d407304ddf2339e3ca6b5a98/05-knowledge/results/glued_xor_20260921_tournaments.md). The four directed cycle arcs stay fixed. Their diagonals carry a,b; the signed Pfaffian reads a XOR b, and the simultaneous marked-diagonal test reads ab. The identity a+b=(a XOR b)+2ab is over the integers, and the four diagonal states have the same unlabelled tournament type. In sheared coordinates the [additive Rule 90 evolution](https://content.wolfram.com/sw-publications/2020/07/algebraic-properties-cellular-automata.pdf#page=6) is D=1+S over F₂. Place a=(D^t x)_i and b=(D^t y)_i for two finite binary sheets at tile (t,i).

## Exact result

On a line, suppose the initial XOR s=x XOR y and the collision bits c_t(i)=(D^t x)_i(D^t y)_i through depths 0,…,T are available. Let A={i:s_i=1}. Cut the ordered A across consecutive gaps larger than T and let C be the number of nonempty pieces. Every consistent observation has precisely **2^C ordered decompositions**. Each ambiguity is the independent interchange of the two sheets at the active sites of one piece. For nonempty A, full recovery up to a single interchange first occurs at the **largest consecutive gap**, with depth zero for a singleton. Conditional on the initial XOR and collision and nonempty A, the exact minimum later-query count for global recovery is **|A|−1**, with an explicit bank given below. The empty case is already known from the initial collision.

Proof. At s_i=0 the initial collision gives both initial values. At s_i=1 set u_i=x_i; the other sheet has 1+u_i. Subsequent XOR values are determined by s. Where a subsequent XOR is one the collision is zero. Where it is zero the collision equals D^t x. Its unknown support is an even subset of A in a single interval of diameter ≤T, hence in one piece, so the independent piece swaps preserve all observations. Conversely for consecutive active sites i<j in a piece, look at the tile (j−i,i). Its source indices are i+d with d a binary submask of j−i, so it sees both endpoints and no other active site. Its collision yields u_i+u_j after the known common-sheet contributions are removed. These stitching equations form one path per piece and give the stated fiber. The |A|−1 lower bound follows from 2^(|A|−1) possibilities modulo swap, even for adaptive binary queries. For disconnected A the same method reconstructs each piece up to its own swap from |A|−C marks.

On a cycle of n sites with T<n every causal interval is an arc (no repeated source position). The same theorem uses the graph joining consecutive active sites across circular gaps ≤T. With at least two active sites the exact threshold is now the **second-largest circular gap** including multiplicity: one gap can be cut with the rest still a path. A prescribed sheet label at one active site of each component removes the ambiguity there.

For two impulses the required stitch is their first possible common live tile. More generally the sharp statistic is the largest hole in the XOR support, not the area of geometric overlap. This is an inverse theorem for two artificial Rule 90 sheets with marked overlap observations. It gives no integer-height information on actual consecutive-prime Gilbreath arrays; their extra carries are not these supplied collision bits.

## Exact replay

Check all 256 marked XOR words and 8 depth cutoffs at width eight. At a zero-XOR tile the code reads the unknown linear row restricted to A. Known common-sheet offsets do not affect rank.

```js
function check(n=8){
 let checked=0;
 for(let s=0;s<1<<n;s++){
  let support=[];for(let i=0;i<n;i++)if(s>>i&1)support.push(i);
  for(let T=0;T<n;T++){
   const want=support.length?support.reduce((k,x,i)=>k+(!i||x-support[i-1]>T),0):0;
   let rows=[],S=s;
   for(let t=0;t<=T;t++){
    for(let i=0;i<n-t;i++)if(!(S>>i&1)){
     let r=0;for(let j=t;;j=(j-1)&t){r|=1<<(i+j);if(!j)break;}rows.push(s&r);
    }
    S=(S^(S>>1))&((1<<(n-t-1))-1);
   }
   const piv=[];let rank=0;
   for(let x of rows)while(x){const i=31-Math.clz32(x);if(piv[i])x^=piv[i];else{piv[i]=x;rank++;break;}}
   if(support.length-rank!==want)throw [s,T,want,rank];
   checked++;
  }
 }return checked;
}
if(check()!==2048)throw Error("wrong check total");
```
