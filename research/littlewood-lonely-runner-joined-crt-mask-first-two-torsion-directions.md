# Joining two runners creates two independent Smith defects at denominator 56

The [one-runner circular-interval rule](https://github.com/eliottcassidy2000/math/blob/c0aa1dabc18a6cec8c76bcd2761d108475b51eb6/research/lonely-runner-crt-interval-tensor-smith-winding.md) has at most one nonunit Smith factor. That restriction fails under Boolean union of actual bad-time masks: the first denominator allowing **two even Smith factors** in a joined two-unit-speed mask at radius 1/16 is **56**. It happens for speeds 1 and 9, across 8×7, and its integral factors are **1,1,1,1,1,2,2**. It has rank seven over the rationals and five over the binary field.

For each numerator z mod Q we mark the cell (z mod m,z mod n) iff either runner has strict distance less than 1/16 at z/Q. The two unit speeds can be reduced to 1 and s by a simultaneous permutation of the residue axes. Replacing s by −s does not change its bad set; exchanging the speeds sends s to s^−1 up to axis permutations. For Q=56, the only relative speeds after dropping the ± ambiguity are 9 and 25, which are inverses.

## Graph presentation at two hits per row

A row with two hits imposes e_i+e_j=0 in the integral column quotient. A singleton imposes e_i=0. Thus a connected graph component contributes nothing if it has a singleton, a free integer if ungrounded and bipartite, and one Z/2 if ungrounded and nonbipartite. Propagate the sign on a spanning tree; extra edges crossing a parity mismatch impose twice the common generator, and no other relation is possible. This is the same incidence mechanism studied by [Grossman, Kulkarni and Schochetman](https://www.sciencedirect.com/science/article/pii/002437959300173W), here applied after taking the union of physical timing masks.

At Q=56, the singleton is column 0, and the other nonzero rows give exactly two triangles on {1,2,4} and {3,5,6}. Each produces its own parity defect. For these rows there is no cyclic-order permutation making all rows intervals: a two-hit triangle cannot be embedded as adjacent pairs in a seven-column cycle.

## Arbitrarily many new factors with both input lattices saturated

Let n=7^k, m=2n+1, Q=mn, and use radius 1/(2n) (the threshold for 2n total runners). Observe only two moving speeds on this clock. Choose u mod n of order three with u≡2 mod 7, by lifting the simple root 2 of X²+X+1 mod 7. Take the two unit speeds 1 and s, with s≡1 mod m and s≡u mod n.

The strict bad window for a product is |z|<m/2, exactly m consecutive residues. So each mod-m row contains one bad product with a column r mod n. At speed s the bad time on that same row has column u^−1 r. Both one-runner matrices therefore have one hit per row and span the full integer column lattice, since every residue mod n occurs within the window. The union produces a singleton at 0 and precisely (n−1)/3 disjoint triangles: multiplication by u has order three and fixes only 0 because u−1 is a unit. The join is rationally full rank, but its integral column quotient is (Z/2)^((n−1)/3), despite trivial quotients for the inputs. The construction concerns the masks of two runners at this threshold, not a construction of all 2n runners or a counterexample.

For example n=49,m=99,u=30,s=2872 yields sixteen 2-factors and 33 unit factors. At n=7 the family uses radius 1/14; the minimum example at radius 1/16 above remains a separate calculation.

## Minimum replay

Modulo 1009 computes the rational rank exactly for this census: each square minor has order at most 7, and the Hadamard bound for 0/1 minors of order at most 7 is <1009. The rank drop mod 2 is the number of even nonzero Smith factors. This proof concerns all coprime factorizations with both factors at least 2 and both speeds units, not arbitrary mixed valuations.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function rank(A,p){
 const R=A.map(a=>a.slice());let k=0;
 for(let j=0;j<A[0].length;j++){
  let i=k;while(i<R.length&&!R[i][j])i++;if(i===R.length)continue;
  [R[k],R[i]]=[R[i],R[k]];const d=R[k][j];
  for(let s=k+1;s<R.length;s++)if(R[s][j]){
   const u=R[s][j];for(let t=j;t<A[0].length;t++){
    const x=(R[s][t]*d-u*R[k][t])%p;R[s][t]=x<0?x+p:x;
   }
  } k++;
 }
 return k;
}
const bad=(z,Q)=>16*Math.min(z%Q,Q-z%Q)<Q, hits=[];
for(let Q=2;Q<=56;Q++)for(let n=2;n*n<=Q;n++)if(Q%n===0){
 const m=Q/n;if(gcd(m,n)!==1)continue;
 for(let s=1;s<=Q/2;s++)if(gcd(s,Q)===1){
  const A=Array.from({length:m},()=>Array(n).fill(0));
  for(let z=0;z<Q;z++)if(bad(z,Q)||bad(s*z,Q))A[z%m][z%n]=1;
  if(Q===56&&s===9&&JSON.stringify(A.map(a=>a.flatMap((v,j)=>v?[j]:[])))!=="[[0],[1,4],[1,2],[3,5],[],[2,4],[5,6],[3,6]]")throw Error("triangle blocks");
  const r=rank(A,1009),b=rank(A,2);if(r-b>=2)hits.push([Q,m,n,s,r,b]);
 }
}
if(JSON.stringify(hits)!=="[[56,8,7,9,7,5],[56,8,7,25,7,5]]")throw Error(hits);
```

The full mask is an exact input to a recursive checker. A verifier that remembers only a single-runner Smith shape cannot infer the joined shape, even for two runners with integer speeds. This is not a lower bound for all possible nonlinear cover algorithms, and is not a proof of Lonely Runner.
