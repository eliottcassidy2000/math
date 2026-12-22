# Clean binary single-high decoding at any width and any count

The high slot is unknown among K ordered compressed slots. It has a known binary label, and we need only that label. A physical nonwrapping interval of at most w slots reports whether it contains the high slot. There is no reread and all reports are clean. This extends [the optimal-count width result](https://github.com/eliottcassidy2000/abstract-structures/blob/dcfb24f9928f0f96d3466c0919687e2ad5030fc0/abstract-concepts/gilbreath-coarse-binary-clean-width-and-even-cumulant-bank-count.md) and [the no-width single-high run frontier](https://github.com/eliottcassidy2000/math/blob/54c4224c2df019fd19c5a0ca881dd59b397b7589/research/hadamard-gilbreath-coarse-binary-single-high-run-frontier.md) to the full fixed-bank width/count tradeoff. Count runs on the **physical line**, without fusing the two end runs even when their colors agree.

For color c, define A_c(w)=Σ_R ceil(|R|/w), over its maximal runs R. Then the exact minimum number of fixed intervals is

    min(A_0(w), A_1(w)).

An optimum reads disjoint chunks of one color, each of length at most w. If any answer is positive, the high slot has that color; otherwise it has the other. This works for reports in any modulus q≥2 because single-high reports are 0 or 1.

## Lower bound against arbitrary nonlinear decoders

Give each slot its 0/1 vector of interval answers. Let c be the color *opposite* the color of an actual slot with the all-zero vector, if there is one. All actual slots with that vector must agree in color. If the zero vector never occurs, either choice of c works. Every selected position of color c thus has a nonzero answer vector.

Within each c-run, select its first position and then every w-th position. This selects exactly ceil(|R|/w) slots. Vectors for consecutive selections in the same run have disjoint support because no interval of length ≤w reaches both, so their Hamming distance is at least two. Insert one opposite-color position between consecutive selections from different c-runs; each of the two comparisons then has distance at least one, since otherwise the decoder fails. Add two fictitious all-zero vectors just outside the physical line. The comparisons to the first and last selected positions each cost at least one. The resulting monotone sample of the answer-vector sequence therefore has total Hamming variation at least 2A_c(w). Each physical interval can toggle its own bit at most twice on this ordered sample. If m intervals were read, the variation is at most 2m, proving m≥A_c(w)≥min(A_0,A_1). The constant-color case needs no queries.

For example, `000111000111` and `001100001111` have identical length, color populations, and cyclic transition count, but their width-two fixed budgets are four and three. At unconstrained width the minimum reduces to half the cyclic transition count. Inverting the formula gives the least width for every allowed number of reads, including nonminimal counts. This result does not concern faults, adaptive switching, uncompressed offsets, or whether each target word occurs on actual primes.

## Exhaustive replay

The checker enumerates **310,684** named banks and all Boolean colorings of their report classes, over **740** color/width cases. In particular it does not assume a parity decoder or a one-color form when testing the lower bound.

```js
function formula(C,w){
 const K=C.length;const B=[0,0];
 for(let j=0;j<K;){let k=j+1;while(k<K&&C[k]===C[j])k++;B[C[j]]+=Math.ceil((k-j)/w);j=k;}
 return Math.min(...B);
}
function census(K,w){
 const A=[];for(let i=0;i<K;i++)for(let j=i+1;j<=Math.min(K,i+w);j++)if(i||j!==K)A.push([i,j]);
 const B=new Uint8Array(1<<K).fill(255);
 for(let m=0;m<1<<A.length;m++){
  let k=0,R=Array(K).fill(0);
  for(let z=0;z<A.length;z++)if(m>>z&1){k++;for(let j=A[z][0];j<A[z][1];j++)R[j]|=1<<z;}
  const distinct=[...new Set(R)],idx=R.map(r=>distinct.indexOf(r));
  for(let q=0;q<1<<distinct.length;q++){let t=0;for(let j=0;j<K;j++)t|=(q>>idx[j]&1)<<j;B[t]=Math.min(B[t],k);}
 }
 for(let m=0;m<1<<K;m++){
  const C=Array.from({length:K},(_,i)=>m>>i&1);
  if(B[m]!==formula(C,w))throw Error(JSON.stringify({K,w,m,exact:B[m],prediction:formula(C,w)}));
 }
 return 1<<A.length;
}
let cases=0,banks=0;
for(let K=2;K<=7;K++)for(let w=1;w<=Math.min(K-1,3);w++){cases+=1<<K;banks+=census(K,w);}
console.log({cases,banks});
```

## Archive transfers
- [THM-4515 fair consecutive splits](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/01-canon/theorems/THM-4515-fair-consecutive-splits-of-cycle-necklaces-are-circulant.md): splitting a cyclic word into supported arcs requires keeping the physical seam. The two end runs here cannot be silently fused into one query.
- [S216 unequal-deletion paired rays](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S216.md): follow physical supports after a projection; the lower bound samples actual report transitions, not just the two target colors.
- [S665 address-coordinate derivative repair](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/07-reflections/address-coordinate-derivative-repair-s665.md): lift the scalar back to its correctly addressed derivative. Each paid interval then has a literal two-toggle variation limit.

Latent binary single-high observer only.
