# Ternary wreath tournament: rung eight is first centerless and the tower terminates

With the unmarked tournament group as rung zero, the eighth ordinary rung has order **16,891,673,640,376,656,199,680** and is **centerless but not complete**. Thus the first complete rung is at least nine, and exists by [Wielandt's finite centerless automorphism-tower theorem](https://doi.org/10.1007/BF01580283). This excludes endless growth for this seed; it does not identify the first complete rung.

## The centerless factor at seven is already complete

Use the [seventh rung](erdos-ternary-wreath-seventh-rung-three-split-bits.md), G7=C2³×J×K, where K is complete of order 432, its abelianization is C2², and
```
A=GL4(F2), B=GL3(F2), U=Mat4(F2)/⟨I⟩, N=F2^4⊗F2^3,
J=(U⊕N)⋊(A×B).
```
Here B is trivial on U; the two factors act on N naturally. The module is characteristic as O₂(J). The simple nonisomorphic quotient factors A and B must be preserved.

In the module, U is exactly the B-fixed space, and N is exactly the span of (b−1)m over b∈B. Therefore a quotient automorphism must separately match these two summands. An outer inverse-transpose of A cannot lift: even on N as an A-module it would turn three natural copies into three dual copies, which are nonisomorphic (also checked by the natural-module part of the seventh-rung intertwiner calculation). After removing the action on A by an inner automorphism, the map on N is 1⊗T: the commutant on the natural four-dimensional module is scalar. Consequently the action on B is conjugation by T and is inner too. Once that is removed, the equivariant action on N is scalar and hence trivial. On U the ordinary commutant has dimension one, verified below, leaving no additional unit.

There are no outer cocycles. For U the restriction to B is zero because B is perfect and acts trivially. The Cayley calculation below shows Z¹(A,U) has dimension 15, all principal since U^A=0. For N, use the already-proved vanishing of H¹(A,M) from rung seven and its direct natural summand. Subtract a principal cocycle to make the restriction to A zero. Its restriction to B then takes values in N^A=0, by comparing the two orders of multiplication of commuting elements. This proves J complete.

Also J_ab=C2, given by the trace on U. Invariant linear functionals on the full matrix space are multiples of the trace, by the trace pairing and scalar commutant of A on its natural module. The trace descends through ⟨I⟩ since 4=0 in F2. The natural summand has zero coinvariants, and A,B are both perfect.

## The eighth rung and noncompleteness

H=J×K is complete. For clarity, the complete direct factors cannot mix: K is solvable, and the image of any solvable normal subgroup in J is contained in its module. The projection of any image of K to J commutes with the projection of the corresponding image of J, which surjects onto J's quotient A×B. There are no invariant module vectors, so the image of K projects trivially to J. Once K is preserved, the other factor is its centralizer. Thus Aut(H)=H and H_ab=C2³.

The center C=C2³ of G7 is characteristic. Its automorphisms over H are exactly a basis change in C and a homomorphism H→C, giving
```
G8 = ( (F2^3)^3 ⋊ GL3(F2) ) × H.
```
This contributes the factor 2^9·168 to |H|. The new factor is centerless: GL3 acts faithfully and has zero fixed vectors on the natural registers. It is not complete: a basis swap on the three *copies* of the natural module is an automorphism, but no inner action can mix copies (the quotient acts diagonally, and base conjugations act trivially on the base). Extending by the identity on H keeps this automorphism outer. The previous rungs zero through seven have exhibited nontrivial centers, making rung eight the first centerless one.

## Replay of the only new module calculations

Load the seventh-rung functions I, gens, rho, mul, inv, trans, lin. Represent U by the first 15 matrix basis vectors, eliminating the last diagonal entry by subtracting I. The proof of the cocycle replay is the same repeated-Cayley-arrival argument as in the seventh-rung note.
```js

function derivFor(n,rep){
 const L=lin(2*n),id=Array(n).fill(0n),dict=new Map([[I,id]]),queue=[I];
 for(let k=0;k<queue.length;k++){
   const a=queue[k],c=dict.get(a),R=rep(a);
   const W=Array(n).fill(0n);
   for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(R[i]>>j&1)W[j]|=1n<<BigInt(i);
   for(let l=0;l<gens.length;l++){
     let b=mul(a,gens[l]),v=c.map((t,i)=>t^(W[i]<<BigInt(n*l)));
     if(dict.has(b)){let u=dict.get(b);for(let i=0;i<n;i++)L.add(v[i]^u[i])}
     else{dict.set(b,v);queue.push(b)}
   }
 }
 return [queue.length,L.rank(),2*n-L.rank()]
}
function U(a){return rho(a).slice(0,15).map(x=>(x^(x>>15?I:0))&32767)}
function endU(twist){
 let L=lin(225);
 for(let g of gens){let A=U(g),B=U(twist?trans(inv(g)):g);
  for(let i=0;i<15;i++)for(let j=0;j<15;j++){
    let v=0n;for(let k=0;k<15;k++){if(A[i]>>k&1)v^=1n<<BigInt(15*k+j);
      if(B[k]>>j&1)v^=1n<<BigInt(15*i+k);}
    L.add(v);
  }
 }return L.basis();
}

if(derivFor(15,U).join()!=="20160,15,15" || endU(false).length!==1)
  throw Error("unexpected U module invariants");
```
