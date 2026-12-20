# Block-size compression and a closed codimension-three face count

[Lagrange's partition-chain face recurrence](https://github.com/eliottcassidy2000/math/blob/a1a36a93b36bfeecf5a7e7b56515e44cdb7194d9/research/lagrange-permutation-ledger-all-f-vectors.md) and [Neményi's face criterion](https://github.com/eliottcassidy2000/math/blob/0c345fa53565f047a9088401b5c879a6be1e931a/research/nemenyi-permutation-fence-face-lattice-and-delzant-basis.md) give a compression and closed formulas near the facet end. In the compressed recurrence at ten names just **41 nonterminal size states** and **149,556 strict groupings** suffice to compute every face number as an integer. Selected outputs:

| Names | Vertices | Facets | Codimension 2 | Codimension 3 |
|---:|---:|---:|---:|---:|
| 7 | 12,101,040 | 896 | 34,167 | 557,592 |
| 8 | 1,321,205,760 | 4,166 | 266,035 | 6,671,784 |
| 9 | 192,849,310,080 | 21,181 | 2,272,977 | 84,264,819 |
| 10 | 36,288,000,000,000 | 116,018 | 21,419,332 | 1,141,867,350 |

These are abstract fence ledger faces, not numbers of prime starts.

## Compress states without quotienting the transitions

A current partition's continuation depends only on the sorted list of its block sizes, since the transition reliability factors depend only on the sizes inside each new block. For a size list s, still enumerate every set partition of the **named positions** of s. For each grouping, the next state is the list of sums in its groups; multiply by the connected-deletion factor of each group and the proper-partition factor as in the original recurrence. Two groups of equal size are indistinguishable as memo keys, not as potential labeled groupings. Summing every transition before forgetting the names retains the exact multiplicity. The root-component subtraction also memoizes the connected-deletion factors by sorted sizes. This is different from the independent [Cauchy descent recurrence](https://github.com/eliottcassidy2000/math/blob/464fd7e7075baf63a735a7472eac93ee5f6eb845/research/cauchy-permutation-fence-ledger-h-vector-and-ridge-count.md).

## Closed near-facet formulas

Put m=binom(n,2). Let B_n be the Bell number and W_j(n) the number of weak j-term chains of set partitions, including the endpoints as available terms. Thus W_1(n)=B_n and W_(j+1)(n)=Σ_k S(n,k)W_j(k), by starting with a partition into k blocks. Put
```
P2 = W_2(n)−3B_n+3,                     P3 = W_3(n)−4W_2(n)+6B_n−4.
```
They count strict chains of two or three **proper** partitions; remove endpoint occurrences by inclusion-exclusion and then consecutive equalities. The codimension-two count for n≥4 is
```
binom(m,2) + m(B_n−2−B_(n−2)) + P2.
```
The codimension-three count for n≥5 is
```
binom(m,3)
+ (B_n−2)binom(m,2) − m(m−1)B_(n−2)
+ 3binom(n,4)B_(n−4) − 3binom(n,3)B_(n−3)
+ m P2 − m [Σ_k S(n−2,k)(B_k+B_(k+1)) − 3B_(n−2)]
+ P3.
```

**Proof by how many proper partitions are selected.** With no proper partitions, deleting up to three edges keeps K_n connected for n≥5 (up to two for n≥4). With one proper partition P, the first-stage bridges are exactly the size-two blocks of P; the final contracted complete multigraph has no bridges or two-edge cuts in the stated ranges. Deleting two otherwise allowed edges can disconnect the first stage only inside a size-three block, where three pairs of deletions fail. Sum the size-two-block count over partitions as m B_(n−2), the number of unordered two size-two blocks as 3binom(n,4)B_(n−4), and the size-three-block count as binom(n,3)B_(n−3). This gives the second line for two zero facets and a proper partition.

With two proper partitions P<Q and one zero facet, a named edge is unusable precisely if it forms a size-two block at P or forms a new size-two block at Q. Fix its two labels. If the pair is a block at P, strip it to obtain a partition of n−2 labels into k blocks. There are B_(k+1)−2 strictly coarser Q that are not indiscrete. If the pair first appears at Q, its two labels are singletons at P. The remaining two partitions may be equal; there are W_2(n−2) such pairs before excluding B_(n−2) cases with P discrete. Adding the two disjoint counts gives the bracket. With three proper partitions there is no zero facet and only the chain count P3 remains.

## Exact compressed replay

```js
function faces(n){
 const add=(a,b,s=1n,k=0)=>{for(let i=0;i<b.length;i++)a[i+k]=(a[i+k]??0n)+s*b[i];return a};
 const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c};
 const pow=Array.from({length:n*(n-1)/2+1},(_,k)=>{let a=[1n];for(let i=1;i<=k;i++)a.push(a.at(-1)*BigInt(k-i+1)/BigInt(i));return a});
 const E=s=>{let b=0,r=0;for(let x of s){r+=x*b;b+=x;}return r};
 const sum=s=>s.reduce((a,b)=>a+b,0),sort=s=>s.slice().sort((a,b)=>a-b);
 let mc=new Map,mf=new Map,groups=0;
 function C(s){s=sort(s);const k=s.join();if(mc.has(k))return mc.get(k);let r=pow[E(s)].slice(),L=(1<<s.length)-1;
  for(let m=1;m<L;m+=2){let A=[],B=[];s.forEach((x,i)=>(m>>i&1?A:B).push(x));add(r,mul(C(A),pow[E(B)]),-1n,sum(A)*sum(B));}
  while(r.length>1&&r.at(-1)===0n)r.pop();mc.set(k,r);return r;
 }
 function F(s){s=sort(s);if(s.length===1)return [1n];const key=s.join();if(mf.has(key))return mf.get(key);
  let r=[],b=[];function grow(i){
   if(i===s.length){if(b.length===s.length)return;groups++;let q=[1n],u=[];for(let a of b){q=mul(q,C(a));u.push(sum(a));}add(r,mul(q,F(u)),1n,+(b.length>1));return;}
   for(let a of b){a.push(s[i]);grow(i+1);a.pop();}
   b.push([s[i]]);grow(i+1);b.pop();
  }grow(0);mf.set(key,r);return r;
 }
 const c=F(Array(n).fill(1)),f=c.slice().reverse();
 if(f[0]!==BigInt(n)**BigInt(n-2)*Array.from({length:n-1},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n))throw Error("vertices");
 if(f.length!==n*(n-1)/2||f.at(-1)!==1n)throw Error("dimension");
 return {n,states:mf.size,groups,f:f.map(String)};
}
for(let n=3;n<=10;n++){
 const row=faces(n),alt=row.f.reduce((s,x,i)=>s+(i&1?-BigInt(x):BigInt(x)),0n);
 if(alt!==1n)throw Error("Euler relation");
 console.log(JSON.stringify(row));
}
```

The [named gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates forgetting state labels only after accounting for their transitions. The [opposite quadratic-image wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/4664c0551ee51a099d11c0992721901506a63b79/abstract-concepts/opposite-quadratic-images-vanishing-shift-gate.md) gives another case where preserving two exceptional labels decides the boundary; here those small exceptions are the two- and three-blocks. The [forbidden-cell result](https://github.com/eliottcassidy2000/math/blob/fd48a69e7bfcb56a0f02357fa4b3c4f028ded009/research/weil-fence-forbidden-cell-breaks-rainbow-free-factorization.md) illustrates why this size compression is specific to the **full** chart.
