# The entire signed-Pfaffian order-read distance spectrum

This extends [Fermat's signed subset-read bank](https://github.com/eliottcassidy2000/math/commit/0cf871a8d4ed75c052a58a6ab66e42dced630857). We use the model where every selected subset of the q labeled blocks is read, including the normalized trivial reports on empty and one-element subsets. The relative distance between two hidden total orders is the fraction of subsets on which their induced-order parities differ.

For q>=2, the exact distance set is:
- 0 for identical orders.
- 1/2 - 2^(-j-1) for 1 <= j <= floor(q/2).
- 1/2 if q >= 3.
- 1/2 + 2^(-j-1) for 2 <= j <= floor(q/2).

The nearest different orders are exactly single swaps of two adjacent, nonempty intervals, with no change of either interval's internal order. Each order has precisely binom(q+1,3) nearest neighbors. For q>=4 the next distance is 3/8 and the farthest distance is 5/8 (not 1).

## Quadratic parity proof

Relabel so one order is increasing, and let G be the inversion graph of the other order. On a subset indicator x the discrepancy is the quadratic Q(x)=sum_{ij in E(G)}x_i x_j over F2. Its polar matrix is the adjacency matrix A over F2, of even rank 2j. The mean b of (-1)^Q satisfies

    b^2 = E_h [(-1)^Q(h) * 1_{A h=0}].

Indeed in the square, substitute y=x+h and average the linear character in x. On the kernel of A the function Q is linear; hence b is 0 if this restriction is nonzero, or b=±2^(-j) otherwise. The distance equals (1-b)/2. Rank zero has Q=0 since this is a homogeneous graph quadratic with no singleton terms.

To rule out negative bias at rank two, label each vertex by the image of its basis vector in the two-dimensional nondegenerate polar quotient. The three nonzero vector types pair nontrivially exactly when distinct. Thus the graph consists of isolated vertices plus a complete multipartite graph with either two or three nonempty parts. With two, Q is the product of two independent fair subset parities and has bias 1/2. With all three, the sum of one basis vector of each type lies in the radical and has Q=1, so the bias is zero.

For realizability, independently swap j disjoint adjacent pairs to get j independent product terms and bias 2^(-j). Reversing a consecutive triple gives the rank-two unbiased case. Reversing a consecutive quartet gives the graph K4 and bias -1/4: exactly ten of its sixteen subsets have odd inversion parity. Combine it with j-2 disjoint adjacent-pair swaps to get -2^(-j). Use unchanged entries elsewhere.

## Geometry of nearest pairs

A nearest inversion graph must be complete bipartite plus isolates by the rank-two argument. In the first order write the two parts as A and B. If a B lies between two As, reversing both cross comparisons and keeping the internal A comparison would create a directed contradiction in the second total order. The same rules out ABA with the letters interchanged. Thus the active subsequence is one part followed by the other. No isolated entry can fall between two entries from opposite parts, since those two reverse their relative order while each retains its relation to the isolate. Every gap inside the active span admits such a straddling cross pair. So the two parts are consecutive intervals with no intervening isolate. Conversely swapping any such intervals creates exactly their complete bipartite inversion graph. Choose the three interval boundaries among the q+1 gaps.

This concerns signed full subset reports after fixing the gauge and the cyclic triple orientation as in Fermat's note. It is not a distance result for unsigned determinants or for an arbitrary bank with repeated subset reports.

## Replay

All permutations against the reference order, all subset parities through q=8. At q=8, 84 nearest alternatives and 210 farthest alternatives; the spectrum counts appear in the output.

```js
function* permutations(a,l=0){
 if(l===a.length){yield a.slice();return;}
 for(let i=l;i<a.length;i++){[a[l],a[i]]=[a[i],a[l]];yield* permutations(a,l+1);[a[l],a[i]]=[a[i],a[l]];}
}
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function census(q){
 const n=2**q, w=new Uint8Array(n), hist={};
 for(const p of permutations(Array.from({length:q},(_,i)=>i))){
   const pos=[];p.forEach((x,i)=>pos[x]=i);
   const adj=pos.map((v,i)=>pos.reduce((s,z,j)=>s+(((i<j&&v>z)||(i>j&&v<z))?2**j:0),0));
   let wt=0;
   for(let x=1;x<n;x++){
     const a=x&-x,y=x^a,i=31-Math.clz32(a);
     w[x]=w[y]^(pc(adj[i]&y)&1);wt+=w[x];
   }
   hist[wt]=(hist[wt]||0)+1;
 }
 const expected=[0];
 if(q>=3)expected.push(n/2);
 for(let k=1;k<=Math.floor(q/2);k++){
   expected.push(n/2-n/2**(k+1));
   if(k>=2)expected.push(n/2+n/2**(k+1));
 }
 if(expected.sort((a,b)=>a-b).join()!=Object.keys(hist).join())throw Error([q,hist]);
 if(q>=2&&hist[n/4]!==q*(q-1)*(q+1)/6)throw Error([q,"nearest"]);
 return [q,hist];
}
console.log([2,3,4,5,6,7,8].map(census));
```
