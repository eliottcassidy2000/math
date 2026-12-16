# Fine branch-blind Pell compression: a blown-up odd cycle

2026-12-16. Retain the full first unshifted raw address B mod 199^a. Compress the second unshifted raw address B mod 601^b to one fixed symbol, without seeing the first address. To recover the branch, exponent mod 25, and both local fine addresses, the exact second alphabet size is
```
n = 601^(b−1)
fixed alphabet = 2n + ceil(n/12).
```
The first precision a does not affect this formula. At b=1 it recovers [Neményi's three-symbol obstruction](https://github.com/eliottcassidy2000/math/blob/71da48626870ebb9898dd7c3dd52b38c6024b887/research/collatz-pell-one-bit-repair-of-two-reflected-37643-relays.md). At b=2 it takes **1253 symbols**. If the sender gets the first address before choosing how to encode the second, the exact size is instead **2n**, or 1202 at b=2. This is a noiseless alphabet count, not the [one-lie interactive read count](collatz-two-pell-prime-power-boards-one-lie-adaptive-five.md).

## Exact ambiguity graph

The [199/601 branch-blind board theorem](https://github.com/eliottcassidy2000/math/blob/a0da43f3f9654f248487dd25378d7e1cf18b4080/research/collatz-pell-two-blind-raw-boards-199-601-recover-branch.md) gives cross-branch reflections j→3−j and j→15−j modulo 25. Label a coarse second-board address by its even-branch digit j. The common first coarse address of even j and odd 3−j translates to the second-board addresses j and 15−(3−j)=j+12. Since gcd(12,25)=1 the coarse conflict graph is a 25-cycle.

Every coarse second address admits all n fine values on either branch, independently of every admissible first fine address, by the regular prime-power return and CRT. Thus within one second-board coarse class any two different fine values conflict (choose the same first address and branch). Across a cycle edge all pairs of fine values conflict (choose the two branches with common first address). No other pairs conflict. The resulting graph replaces each cycle vertex by an n-clique and each edge by a complete bipartite join. A fixed symbol is a proper color of this exact graph: any common first address must see different colors for its entire candidate set. If the sender knows the first address, that set is just two classes of n values and can be named with 2n symbols.

## Sharp coloring

In the blown-up cycle C_(2k+1), one color is usable at most k times, so the alphabet must have at least ceil((2k+1)n/k)=2n+ceil(n/k) colors. Write n=ak+r with 0≤r<k. For each full group of k labels per vertex take the 2k+1 translates of the independent set {0,2,…,2k−2} in the original cycle. Assign vertex i the palette of translates containing i; every vertex receives k colors and adjacent palettes are disjoint. Use disjoint palettes for the a groups.

For r>0, there is a homomorphism from C_(2k+1) to C_(2r+1): walk around the smaller cycle once and then backtrack k−r times, yielding a closed walk of length 2k+1. Pull back the same translate coloring with r colors per vertex and 2r+1 in total. The construction uses a(2k+1)+(2r+1) when r>0 and a(2k+1) otherwise, attaining the lower bound. Substitute k=12. Reversing the roles of the primes simply substitutes n=199^(a−1) in this formula.

This is the same path-versus-odd-cycle mechanism as the [fixed reflection repair](https://github.com/eliottcassidy2000/abstract-structures/blob/81f5e0a5d63d5b61dd44bd5d2f56e97ca3905a1b/abstract-concepts/two-reflections-compressed-repair-odd-cycle-obstruction.md), with an independent Cartesian fine address over each coarse label rather than a single critical fiber.

```js
function palettes(k,n){
 const N=2*k+1, a=Math.floor(n/k),r=n%k;
 function at(K,j){let M=2*K+1;return Array.from({length:K},(_,i)=>(j-2*i+M)%M);}
 return Array.from({length:N},(_,i)=>{
  let p=[];for(let t=0;t<a;t++)p.push(...at(k,i).map(c=>c+t*N));
  if(r>0){let M=2*r+1,j=i<M?i:(i-M)%2;p.push(...at(r,j).map(c=>c+a*N));}
  return p;
 });
}
for(let k=2;k<=18;k++)for(const n of [1,2,k,k+1,2*k-1,5*k+2,601]){
 const P=palettes(k,n);
 if(new Set(P.flat()).size!==2*n+Math.ceil(n/k))throw Error("size");
 for(let i=0;i<P.length;i++){
  if(new Set(P[i]).size!==n||P[(i+1)%P.length].some(x=>new Set(P[i]).has(x)))throw Error("palette");
 }
}
```
