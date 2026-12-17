# How independent are the seeds of a Gilbreath reserve?

[Littlewood's deficient-seed decoder](https://github.com/eliottcassidy2000/math/blob/db51cd5b8bac18d8b2385eb51928a42b1678b0c5/research/littlewood-gilbreath-reserve-exact-deficient-seed-count.md) counts boundary assignments for any particular marked inverse tail. The law has exact independence up to a computable order, and a first signed correction computable without enumerating the seed bank. The randomness here is uniform choice of a compatible binary seed, **not** a model assumed for prime gaps.

## Exact independence order

Let Q=2^s be the least dyadic period at least k, the positive inverse order. The homogeneous words satisfy (1+S)^k x=0 for the cyclic shift S on Q lanes. Identify them with the ideal ((1+z)^(Q−k)) in F₂[z]/(z^Q−1). Their dual is the ideal ((1+z)^k): multiplication with a reversed-coordinate word vanishes since (1+z)^Q=0 and reversal preserves each ideal up to a unit, and the dimensions add to Q.

For k<Q the dual has distance
    
    d⊥ = 2^(s−floor(log₂(Q−k))).

Indeed its basis is (1+z)^m for k≤m<Q. As a function of the s bits of the output coordinate, Lucas's theorem makes this basis vector a polynomial of degree s−popcount(m): the coordinate must have no ones outside the bits of m. A nonzero Boolean polynomial of degree d has weight at least 2^(s−d), by splitting along a variable of a top-degree monomial. Thus the shortest dual vector has weight 2^(min_{m≥k}popcount(m)), attained by the relevant binomial basis vector. The largest m with at most j ones is Q−2^(s−j), which gives the displayed formula. k=Q has no nonzero dual relation. Consequently a uniform seed gives exactly (d⊥−1)-wise independent fair bits on **distinct lanes**. Repeated positions within a lane are not independent.

## The actual 99,991 scaffold

At order k=71 and Q=128 the lane law is exactly three-wise independent. At the checkpoint from Littlewood's note, take his 162 remaining marked positions and particular inverse. If a lane has particular ones and zeros a_i,b_i, set w_i=b_i−a_i. The centered seed weight is one half the sum of w_i times independent-looking signs of the homogeneous lanes. Its variance is exactly Σw_i²/4. At fourth order, independent signs would give
   
    [3(Σw_i²)²−2Σw_i⁴]/16.

The correction is (24/16) times Σ w_i w_j w_l w_m over the unordered weight-four dual supports. Their sign products equal +1 in the homogeneous code; any inhomogeneous phases are already in the w's. Hash the unordered lane pairs by the XOR of their coefficient rows as functions of the k seed bits. Each collision gives a four-lane relation (two different pairs cannot overlap, since lane rows differ), and every relation occurs in exactly three pairings. This takes O(Q²) pair operations. On the actual checkpoint there are 224 such supports, whose weighted products sum to −34. The mean is 81 and the variance is 44.5. The independent-lane fourth moment would be 5,887; the exact value is **5,836**. The correction can have either sign on different particular tails; support counting alone does not set it. These moments do not improve the worst-case reserve or turn the rare bad-seed count into a probability for genuine prime appends.

```js
function primeTail(X){
 const co=new Uint8Array(X+1),P=[];for(let n=2;n<=X;n++)if(!co[n]){if(n>2)P.push(n);for(let j=n*n;j<=X;j+=n)co[j]=1;}
 let a=[];for(let j=1;j<P.length;j++){let v=(P[j]-P[j-1])/2,f=[v];for(const x of a){v=Math.abs(v-x);f.push(v);}a=f;}
 let start=a.findLastIndex(x=>x>1)+1;return {p:P.at(-1),start,b:a.slice(start)};
}
const b=primeTail(99991).b,A=9420,k=71,Q=128,L=b.length-A,z=[],v=[],w=Array(Q).fill(0),sub=[];
for(let j=k;j;j=(j-1)&k)sub.push(j);
for(let i=0;i<L;i++){let bit=i<k?0:b[A+i],u=i<k?1n<<BigInt(i):0n;if(i>=k)for(const j of sub){bit^=z[i-j];u^=v[i-j];}z.push(bit);v.push(u);w[i%Q]+=1-2*bit;}
let eq=0,n4=0,w4=0;const seen=new Map();
for(let i=0;i<Q;i++)for(let j=0;j<i;j++){const key=v[i]^v[j],x=w[i]*w[j],g=seen.get(key)??[0,0];eq+=g[0];w4+=x*g[1];g[0]++;g[1]+=x;seen.set(key,g);}
if(eq%3||w4%3||new Set(v.slice(0,Q)).size!==Q)throw Error('bad groups');
const ss=w.reduce((a,x)=>a+x*x,0),ff=w.reduce((a,x)=>a+x**4,0);
console.log({L,ss,ff,checks4:eq/3,w4:w4/3,var:ss/4,m4ind:(3*ss**2-2*ff)/16,m4exact:(3*ss**2-2*ff+8*w4)/16});
```
