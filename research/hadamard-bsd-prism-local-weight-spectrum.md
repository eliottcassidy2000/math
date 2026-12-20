# Local prism spectrum after the old bank is exact

This describes the insertion block in the [uniform prism lift](https://github.com/eliottcassidy2000/math/blob/8d2ee09cd37a26596bff0112eef89449d750a7c0/research/hadamard-bsd-mixed-bank-prism-proof-all-distances.md), not the full recursively concatenated code. A discrepancy is the cut of a pair of layer subsets S,T, counted modulo simultaneous complementation. Its weight is |δ_G(S)|+|δ_G(T)|+|S△T|.

For d≥3 the minimum weight d comes only from an isolated vertex of the prism, so there are exactly 4n minimum words. Indeed, two partial sections cost at least 2d−2>d, and one partial section against a trivial one has horizontal cost at least d−1, forcing a single vertical crossing. Two trivial layers cost 0 or 2n. For d≥4 weight d+1 never occurs: two partial sections cost at least 2d−2>d+1; one partial section could have at most two vertical crossings, but a two-vertex section has horizontal cut at least 2(d−1)−2, making its total at least 2d−2. The next weight is at most 2d−2, attained by two adjacent vertices, but no claim here rules out every intermediate weight for d≥5.

For d=3 the base G is C_(2n). Weight four comes in exactly two forms:
- One layer is empty modulo complement and the other is an adjacent pair, giving 4n.
- Both layers are the same nonempty proper cyclic arc, giving 2n(2n−1)/2 modulo complement.

Thus there are exactly 2n²+3n words of weight four. For the full histogram, let a,b be two-bit columns, H(a,b) their Hamming distance, and v(b)=1 when b has different bits. Form T(a,b)=z^(H(a,b)+v(b)). Then the weight enumerator is tr(T^(2n))/2. This is an exact four-state transfer using the shared column, analogous to the earlier named-pair clock: marginal layer weights do not compute the vertical term. Simultaneous bit complement splits T into a symmetric 2×2 block [[1+z²,2z²],[2z,z+z³]] and two antisymmetric modes with eigenvalues 1−z² and z(1−z²).

Enumerating all cuts modulo complement for n=3,4,5 reproduces the whole transfer histogram and the weight-three/four counts (12,27), (16,44), (20,65).

```js

for(let n=3;n<=5;n++){
 const L=2*n,N=2*L,H=Array(3*L+1).fill(0); 
 for(let mask=0;mask<(1<<(N-1));mask++){
  let w=0;for(let i=0;i<L;i++){
   const j=(i+1)%L,a=mask>>i&1,b=mask>>(L+i)&1;w+=(a^(mask>>j&1))+(b^(mask>>(L+j)&1))+(a^b);
  }H[w]++;
 }
 if(H[3]!==4*n||H[4]!==2*n*n+3*n)throw Error([n,H]);
 const T=Array.from({length:4},(_,a)=>Array.from({length:4},(_,b)=>((a^b)&1)+(((a^b)>>1)&1)+Number(b===1||b===2)));
 const W=Array(H.length).fill(0);
 for(let a=0;a<4;a++){
  let P=Array.from({length:4},(_,b)=>b===a?[1]:[0]);
  for(let i=0;i<L;i++){
    let Q=Array.from({length:4},()=>Array(H.length).fill(0));
    for(let q=0;q<4;q++)for(let s=0;s<4;s++)P[q].forEach((x,j)=>{if(x)Q[s][j+T[q][s]]+=x;});
    P=Q;
  } P[a].forEach((x,j)=>W[j]+=x/2);
 }
 if(H.some((v,i)=>v!==W[i]))throw Error("transfer");
 console.log({n,min:H[3],next:H[4],count:H.reduce((a,b)=>a+b)});
}
```
