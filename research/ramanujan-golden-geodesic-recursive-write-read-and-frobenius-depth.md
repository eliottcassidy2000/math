# Recursive gluing preserves a read while amplifying a write

Two precise recursion rules suggested by Griff Gurwell's *The Golden Geodesic as a Spherical Computer*, §§2–3 of the Dec. 11 revision (public [archive record](https://zenodo.org/records/25079272)). The spherical project uses a coarse Petersen ring register and a separate fine projective code. Here we iterate just the ring replacement as a mathematical control, and compare a distinct arithmetic recursion. We are not auditing hardware, calendar interpretations, or the fine code's claimed privacy.

## 1. Three-port expansion: exact write–read separation

Start with any finite connected simple graph G of maximum degree three. Replace every vertex by a cycle of length 3l with three possible ports equally spaced l edges apart; each existing incident edge is attached at a different port. Ports can be unoccupied. Let E_l(G) be the expanded graph. Work over F₂ with the cycle space, i.e. even degree at every vertex. Project by retaining the bridge edges and contracting the rings.

The projection is surjective. Any base cycle-space word x of weight w has w active vertices, since every selected vertex has degree two in the word. At an active ring the two selected ports can be joined in exactly two ways, of lengths l and 2l. At an inactive ring the choice is empty or the whole ring. These choices are independent. The conditional weight enumerator of all lifts is exactly
     
    z^w (z^l + z^(2l))^w (1 + z^(3l))^(|V(G)|−w).
     
In particular the minimum weight is (l+1)w and its lift is unique. Under recursive lengths l_1,…,l_t, the minimum weight above a fixed base word x is exactly w times the product of (l_j+1), still uniquely attained. The full unmarked code does not acquire that distance; the last level always contains its small local rings.

Now fix a marked linear functional L of the base cycle state and pull it back along each projection. Its minimum number of physical coordinate reads to evaluate the parity is **unchanged**, not multiplied. To see this, in any read mask computing the pullback, each new ring must receive an even number of read edges, since flipping that whole ring lies in the projection kernel. Along each of the three inter-port arcs the state is constant. Keep just the parity with which each arc is read: either no arc remains, or two remain. If two remain their XOR is the bridge bit at the common port, by evenness at that port (zero when the port is unoccupied). Thus every nonempty set of ring reads is replaced by at most one bridge read, never increasing support, and all cancellations can be done independently. Conversely a base mask reads the same bridge labels upstairs. This works again at every level. In a noiseless adaptive edge-read tree the worst case cannot be smaller: a leaf computing a nonconstant linear functional on a linear code must have that functional in the span of its queried coordinates, since their common kernel preserves the leaf value.

For the Petersen graph and l=2 this means a named bridge bit can be read with one coordinate at every depth, yet the smallest valid change to that bit weighs 5·3^t. Each Petersen edge lies on a pentagon, and no shorter cycle exists. This is why iterating a coarse gadget can make the state expensive to *change* without making it hard to *see*. It does not reproduce the paper's fine projective bit, where the observable and private refresh are different.

## 2. Arithmetic tensor recursion: finite depth can become unbounded

Use the [stationary maximal-order criterion](https://github.com/eliottcassidy2000/math/blob/c2933365474a29e30d8f8a669629d34bed4265fd/research/ramanujan-shtuka-stationary-overlap-maximal-order-gate.md). For a split multiplicity-one operator with distinct integral eigenvalues \(\lambda_i\), put \(O=\mathbf Z_p[T]\), \(M=\mathbf Z_p^n\). The least c with p^c M⊂O (identifying the space with its split algebra) is not just an upper bound on stationary triple defect exponents: some stationary triple actually has an element of order p^c.

Choose i for which p^c is the least power taking e_i into O. Set A=O, B=Oe_i+p^c M, C=O(1−e_i)+p^c M. All are full stable lattices. The marked vector 1 belongs to A∩(B+C). If p^t·1 has a decomposition through (A∩B)+(A∩C), then its B part is congruent to p^t e_i modulo p^c M by disjoint coordinate support. Hence p^t e_i∈O. Conversely this condition makes both coordinate pieces belong to O and gives the decomposition. Thus the marked class has the claimed order.

Take an ordinary split rank-two Frobenius with eigenvalue valuations 0 and 1, and write its eigenvalues as α,β. On the symmetric power of degree r≥1 the eigenvalues λ_i=α^(r−i)β^i are distinct and (v_p(λ_i−λ_j)=min(i,j)). In the normalized split order the ith idempotent is represented by the Lagrange polynomial \(\prod_{j\ne i}(X-\lambda_j)/(\lambda_i-\lambda_j)\). Its numerator is integral and monic, so the denominator valuation is exactly the least power needed, not just an upper estimate. Therefore the largest attainable stationary defect exponent on Sym^r is exactly
     
    max_i Σ_(j≠i) min(i,j) = r(r−1)/2.
     
On the full tensor square the αβ eigenspace has dimension two. There the operator is scalar, so the same two axes and diagonal give arbitrary defect depth (p^h) even with that fixed operator. For every tensor degree at least two there is such a repeated eigenspace. Thus ordinary rank-two stationary vanishing survives neither symmetric powers from degree two nor unrestricted tensor powers. This contrasts with [the unipotent tensor calculation](https://github.com/eliottcassidy2000/math/blob/b048c139a24fbc17470ff17bd009e47aedd28855/research/heraclitus-hypergraph-overlap-unipotent-tensor-smith.md), which studies transport around one seam, not the lattice-configuration maximum for a fixed semisimple operator.

## Exact finite checks

```js
const P=[];
for(let i=0;i<5;i++){P.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);}
const wt=x=>{let w=0;for(;x;x&=x-1)w++;return w};
const d=Array(15).fill(16);
for(let x=1;x<1<<15;x++){
 let b=0;for(let j=0;j<15;j++)if(x>>j&1)b^=(1<<P[j][0])|(1<<P[j][1]);
 if(!b)for(let j=0;j<15;j++)if(x>>j&1)d[j]=Math.min(d[j],wt(x));
}
if(d.some(x=>x!==5))throw Error("Petersen edge");
const v=(x,p)=>{let n=0;for(;x%p===0n;x/=p)n++;return n;};
for(const p of [2n,3n,5n,7n])for(let r=1;r<=20;r++){
 const L=Array.from({length:r+1},(_,i)=>(1n+p)**BigInt(r-i)*p**BigInt(i));
 const c=L.map((x,i)=>L.reduce((n,y,j)=>n+(i===j?0:v(x-y,p)),0));
 if(Math.max(...c)!==r*(r-1)/2)throw Error("conductor");
}
```
