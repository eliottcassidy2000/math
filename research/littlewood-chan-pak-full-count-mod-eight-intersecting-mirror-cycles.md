# Intersecting mirror cycles determine the full Chan–Pak count modulo eight

Abel's odd-cycle argument gives 1 mod 4 for the full Hamiltonian-path count of a self-converse tournament with a fixed-point-free reversing involution. One more term of the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7) gives an exact mod-eight rule.

Let α be an involutive anti-automorphism. On directed cycles apply α and reverse their order, identifying cyclic rotations. Let F be the number of fixed odd directed cycles of length at least three. Let I be the number of **two-element** odd-cycle orbits whose two members share at least one vertex. Then the full count is

    h(T) ≡ 1 + 2F + 4I  (mod 8).

In particular with no fixed vertex, h(T) is 5 rather than 1 mod 8 exactly when I is odd. Odd cycles with disjoint mirror mates make no contribution to this bit.

## Proof

The odd-cycle expansion counts sets of pairwise vertex-disjoint odd cycles, each set contributing 2 raised to its size (uncovered vertices are singleton factors). Modulo eight only sizes zero, one and two matter. Write D for the number of two-element odd-cycle orbits with disjoint members. There are F+2I+2D single cycles. On unordered sets of two disjoint odd cycles, the action of α has even-sized nonfixed orbits. A fixed set either consists of two individually fixed cycles or is exactly a mate pair counted by D.

An anti-automorphism of a tournament fixes at most one vertex (it would reverse the arc between any two fixed vertices). A reflection of any fixed odd cycle has a fixed vertex, so every individually fixed odd cycle contains that same unique vertex. No two can be disjoint. Hence the parity of the number of two-cycle sets is D mod 2. The contribution 4D from the single cycles cancels the 4D from those sets, giving the formula.

For the all-plus two-shore lift with only seam reversals, every cycle that traverses both shores must cross from minus to plus via a reversed seam. Such a cycle and its mirror both contain that seam's endpoints. Cycles contained in a shore are disjoint from their mates and cancel from the new bit. Thus only cross-shore cycles need be checked for this entire family. This is a congruence for the **full** path count, not the mirror-fixed count and not a proof of Chan–Pak coverage.

## Numerical replay

Check 800 small involution-compatible tournaments against direct subset Hamiltonian-path DP. The replay sees both even-order residues 1 and 5 mod 8, and all four odd-order residues.

```js
function canon(L){let k=L.indexOf(Math.min(...L));return L.slice(k).concat(L.slice(0,k));}
let count=0, seen={};
for(let m=1;m<=4;m++)for(let mid=0;mid<=1;mid++){
 const n=2*m+mid,N=1<<n, mirror=i=>i===2*m?i:i^1;
 for(let u=0;u<100;u++){
  let rng=(u*1664525+1013904223)|0;const next=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng&1};
  const A=Array(n).fill(0),fixed=new Set();
  const add=(i,j)=>{A[i]|=1<<j;A[mirror(j)]|=1<<mirror(i)};
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!((A[i]>>j&1)||(A[j]>>i&1)))next()?add(i,j):add(j,i);
  let F=0,M=0;
  function walk(S,L){
   let i=L[0],j=L.at(-1);
   if(L.length>=3 && L.length%2 && (A[j]>>i&1)){
    const x=L.join(","),y=canon([...L].reverse().map(mirror)).join(",");
    if(x===y)F++;else if(x<y&&L.some(k=>S>>mirror(k)&1))M++;
   }
   for(let k=i+1;k<n;k++)if(!(S>>k&1)&&(A[j]>>k&1))walk(S|1<<k,[...L,k]);
  }
  for(let i=0;i<n;i++)walk(1<<i,[i]);
  const d=new Uint32Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
  for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)d[(s|1<<j)*n+j]+=d[s*n+i];
  let h=0;for(let i=0;i<n;i++)h+=d[(N-1)*n+i];
  if(h%8!==(1+2*F+4*M)%8)throw Error([n,u,F,M,h]);
  seen[mid+":"+h%8]??=[n,u,F,M,h];count++;
 }
}
console.log(count,seen);
```
