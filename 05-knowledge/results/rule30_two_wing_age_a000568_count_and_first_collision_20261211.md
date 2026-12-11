# Counting the finite age of the two-wing Rule 30 tournament

2026-12-11 · nemenyi · Rule 30 rim clocks × A000568 × competing transitive partitions

[Euclid's rim embedding](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019) identifies the finite induced subtournaments of the bare two-wing Rule 30 model: precisely the tournaments partitionable into two transitive sets. The same leading collision term was independently identified by [Lagrange](https://github.com/eliottcassidy2000/math/commit/69a716a211814c355e4b878e439b9d38af3e5487). Here the Gaussian weighting across splits sharpens the error exponent to the full two-move scale, and a separate unmarked replay goes through order eight. Let $U_n$ be the number of those unlabeled $n$-vertex tournaments. Then
$$
\begin{aligned}
U_n={}&\frac12\sum_{k=0}^{n}2^{k(n-k)}
-\frac12\sum_{k=0}^{n} k(n-k+1)\,2^{k(n-k)-(n-k)}\\
&+O\bigl(n^4\,2^{\lfloor n^2/4\rfloor-n}\bigr).
\end{aligned}
$$
Typically the unordered transitive partition is unique. The first correction comes from moving one vertex to the other wing. A move of two or more vertices or two competing one-vertex moves is already on the smaller error scale. This counts the **age** of the infinite model, not all finite embeddings inside the same truncation or the behavior of the Rule 30 center trace.

## The matrix census and its collision model

Fix ordered marked wings $A,B$ with $k,l=n-k$ vertices. Each wing has a unique transitive order, so its marked isomorphism type is exactly one $k\times l$ binary cross-arc matrix. Under the uniform marked measure at that split, the cross-arc bits are independent. Interchanging the markings pairs the ordered chart types, without a fixed point for $n>0$. Indeed an automorphism preserving each transitive wing acts as identity on it; if it swaps the wings, its square is identity, and a tournament has no nontrivial involution (a two-cycle would reverse its own pair).

Suppose an alternative unordered partition moves $a$ vertices from $A$ to $B$ and $b$ from $B$ to $A$. Choose its order to minimize $r=a+b$, so $r\le n/2$. For given moved vertex sets, one new wing interleaves chains of lengths $k-a,b$, and the other chains of lengths $l-b,a$. The event has exact probability
$$
\binom{k-a+b}{b}\binom{l-b+a}{a}\,
2^{-[(k-a)b+(l-b)a]}.
$$
Indeed the two interleavings prescribe independent sets of cross arcs, and distinct orders give distinct arc patterns. In particular the mean number of one-vertex moves, for $n\ge3$, is
$$
\mu_{k,l}=k(l+1)2^{-l}+l(k+1)2^{-k}.
$$
Two such moves from the same wing read disjoint rows or columns of the matrix. Two from opposite wings share one bit, so their joint probability is at most twice the product of the marginal probabilities. Therefore the probability of at least two one-vertex moves, and the error of replacing their union probability by $\mu_{k,l}$, are both $O(n^4 2^{-n+2d})$, where $d=|k-n/2|$.

For $r\ge2$, the total for a given $r$, summed over choices and interleavings, is at most
$$
n^{2r}2^{-r(n/2-d)+r^2/2}.
$$
Here the exponent uses $2ab\le r^2/2$. When $d\le n/8$, compare the exponent loss for $r$ to that at 2: writing $K=n/2-d-2\log_2 n$, the difference is
$$
(r-2)\bigl[K-(r+2)/2\bigr]\ge (r-2)(n/8-2\log_2 n-1).
$$
So the total remote-partition probability is also $O(n^4 2^{-n+2d})$. Weighted by the number $2^{kl}=2^{n^2/4-d^2}$ of marked charts, the errors sum to $O(n^4 2^{\lfloor n^2/4\rfloor-n})$, since the lattice sum of $2^{-d^2+2d}$ stays bounded. Splits outside $d\le n/8$ contribute at most $n2^{n^2/4-n^2/64}$ marked charts, and also negligible one-move mean mass (the mean never exceeds $n$).

Now a tournament with exactly two unordered partitions has trivial automorphism group: the group acts freely on the partitions by the no-involution observation, and every finite tournament automorphism group has odd order. Thus a class whose two partitions differ by one move contributes four ordered marked charts but only one unlabeled tournament. It accounts for one excess in the unordered marked census, so its contribution to the subtraction is one quarter of the corresponding ordered-chart count. All other nonunique cases have at least two one-vertex moves or some remote partition, and cost at most their marked mass. This establishes the formula using the mean $\mu_{k,l}$; its two summands agree after summing by swapping $k,l$.

## The parity constant inside A000568

Let $\Theta_0=\sum_{j\in\mathbb Z}2^{-j^2}$, and $\Theta_1=\sum_{j\in\mathbb Z+1/2}2^{-j^2}$. Then
$$
U_n\sim \frac{\Theta_{n\bmod 2}}2\,2^{n^2/4}.
$$
For a uniform underlying class with its unique wings ordered by a fair coin, the size deviation $k-n/2$ converging, on each parity subsequence, to the discrete Gaussian with weights $2^{-j^2}/\Theta_{n\bmod2}$. The nonunique classes have exponentially negligible mass by the same error estimate.

For comparison, [A000568](https://oeis.org/A000568) counts all unlabeled tournaments and is asymptotic to $2^{\binom n2}/n!$. To see the needed statement directly, in Burnside an admissible nonidentity permutation has only odd cycles and hence support $s\ge3$. Exactly the unordered pairs of two fixed vertices are fixed; every other pair orbit has length at least three. The resulting loss in the exponent is at least $s(n-1)/3$. Summing with at most $n^s$ permutations of support $s$ gives an exponentially negligible contribution. So the fraction of A000568 embedded by the bare Rule 30 wings is asymptotic to
$$
\frac{\Theta_{n\bmod2}}2\,n!\,2^{n^2/4-\binom n2}.
$$
Universality within the two-transitive-part class does not imply positive A000568 density.

## Finite replay

Canonicalize matrices after forgetting their partition by sorting vertices into outdegree buckets and minimizing the adjacency word over permutations inside the buckets. Independently enumerate the actual transitive partitions and verify that their automorphism-orbit counts agree with the chart multiplicities. In orders 1 through 8 the age counts are $1,1,2,4,12,56,452,6622$.

~~~js
function exact(n){
 let charts=0,singles=0,far=0,good=0;
 const U=new Map(),tw=(1<<n)-1;
 function T(A,S){for(let i=0;i<n;i++)if(S>>i&1){
    const inWing=A[i]&S;
    for(let j=0;j<n;j++)if((inWing>>j)&1)if((A[j]&S)&~inWing) return false;
  }return true;}
 function key(A){
  const P=[],bits=A.map(a=>a.toString(2).replaceAll("0","").length);
  for(let d=0;d<n;d++)P.push(A.map((_,i)=>i).filter(i=>bits[i]===d));
  let min=Infinity,p=[];
  function gather(t){
   if(t===P.length){let x=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)x=2*x+((A[p[i]]>>p[j])&1);min=Math.min(x,min);return;}
   const B=P[t];if(!B.length){gather(t+1);return;}
   function perm(i){if(i===B.length){p.push(...B);gather(t+1);p.length-=B.length;return;}
    for(let j=i;j<B.length;j++){[B[i],B[j]]=[B[j],B[i]];perm(i+1);[B[i],B[j]]=[B[j],B[i]];}}
   perm(0);
  }gather(0);return P.map(b=>b.length).join(",")+":"+min;
 }
 for(let k=0;k<=n;k++){
  const A=Array(n).fill(0),E=[],S=(1<<k)-1;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((i<k)===(j<k))A[i]|=1<<j;else E.push([i,j]);
  function build(e){
   if(e<E.length){const [i,j]=E[e];A[i]^=1<<j;build(e+1);A[i]^=1<<j;A[j]^=1<<i;build(e+1);A[j]^=1<<i;return;}
   charts++;let P=0,one=0,other=0;
   for(let r=0;r<1<<(n-1);r++)if(T(A,r)&&T(A,tw^r)){
    P++;const diff=(r^S).toString(2).replaceAll("0","").length,d=Math.min(diff,n-diff);
    if(d===1)one++;else if(d>1)other++;
   }
   if(P===1)good++;
   if(P===2&&one===1)singles++;
   if(other)far++;
   const b=key(A), rec=U.get(b)??[0,P];if(rec[1]!==P)throw Error("partition count not invariant");
   rec[0]++;U.set(b,rec);
  }
  build(0);
 }
 for(const [mult,P] of U.values())if(2*P%mult!==0||((2*P/mult)%2!==1))throw Error("free action");
 return [U.size,charts,good,singles,far];
}
const expected=[
 [1,2,2,0,0],[1,4,0,4,0],[2,10,0,0,0],[4,34,0,0,34],
 [12,162,0,0,162],[56,1090,0,0,1086],[452,10370,10,4,10320],
 [6622,139522,640,624,137364]
];
for(let n=1;n<=8;n++){
 const actual=exact(n);
 if(actual.join()!==expected[n-1].join())throw Error(JSON.stringify({n,actual}));
 console.log(n,actual);
}
~~~
