# Up to 2p−1 directions, the extra offset digit is exactly a full pencil

In [Hadamard's integral direction gluing index theorem](https://github.com/eliottcassidy2000/math/commit/5ba4c951f47550c0ab59948ddd1bbd58dfd47d25), the one-digit bound is proved when a bank has at most p directions. Here is the exact extension through **2p−1** distinct projective directions over the prime field F_p, in any ambient dimension d≥2. It separates the saturation of the integral board from the shared-offset lattice.

Use his notation. M is the direct sum of the integral zero-sum marginal lattices, A the addition of their pullbacks, U its rational image, L the integer zero-sum functions on F_p^d, K=U∩L, and K'=U∩L*, where L* consists of zero-sum functions with pairwise integral differences. Write k for the number of directions, r=k(p−1), and r_A for rank(A mod p). Assume 1≤k≤2p−1. Let delta=1 if the bank contains all p+1 points of a dual projective line, and 0 otherwise. Then:

- K/A(M) is still killed by p, and its order is p^(r−r_A).
- The shared-offset quotient K'/K is cyclic of order p^(1+delta). No full pencil means one digit; a full pencil means exactly two.
- Consequently Hadamard's index formula gains just the correction −delta: v_p |G|=(d−3)r+k−1+2r_A−delta. The polynomial evaluation formula for r_A is unchanged.

## Pairing other directions saves differences

Fix a direction i. Partition the other k−1 directions into rays through i in dual projective space: directions j,k are in the same part iff i lies in their span. A pair in different parts can be killed by one translation difference while keeping the i-th marginal visible. Indeed choose the translation in ker(ell_j)∩ker(ell_k) but outside ker(ell_i), possible because ell_i is not in the span of the other two forms. A singleton can always be killed by one difference too.

If i lies on no full pencil of the bank, every part has size at most p−1. There are at most 2p−2 other directions. A complete multipartite graph with n vertices and largest part m has a matching of size min(floor(n/2),n−m): if one part is larger than half, pair all other vertices with that part; otherwise successively pair vertices from the two largest parts, retaining the bound that the largest part has at most half rounded up. Thus at most max(ceil((k−1)/2),m)≤p−1 groups of size one or two suffice. After these translation differences, only the i-th marginal remains. Each nonzero cyclic p-translation difference is a unit times zeta_p−1 on the p-adic zero-sum marginal, so p−1 differences cost at most one p-digit. If the original board is in K', its common fractional part is killed by the first difference; hence f_i∈p^(−1)M_i. The single-direction case is immediate from the common-offset condition and sum zero.

Even without the pairing improvement, k−1≤2p−2 singleton differences give f_i∈p^(−2)M_i for any element of K'. Thus the common fraction, which identifies K'/K with a subgroup of Q/Z, has denominator at most p². One always gets p via a zero-sum single marginal with common fractional part 1/p.

## A full pencil supplies the second offset, not a second saturation digit

Two distinct projective lines together contain at least 2p+1 points, so there is at most one full pencil in the stated range. If there is one, its span W is a two-dimensional quotient chart of the point board. The rational image of its p+1 marginals is the entire zero-sum space on the p²-point chart: the marginal spaces are orthogonal, and their dimensions sum to p²−1. In particular the pullback of the chart function delta_origin−1/p² lies in K', with common offset −1/p². This proves the exact order of K'/K.

Now let g∈K be an **integral** board. Split it as g_line+g_out by the line marginals and all other marginals. For every outside direction the pairing argument applied to i gives one denominator digit, since i lies on no full pencil. Thus p g_out and p g_line are integral. Modulo p, p g_out is a sum of pulled-back zero-sum marginals, so it is represented by a polynomial of degree at most p−2; a zero-sum function on F_p has no coefficient in degree p−1. Restrict to a linear section of the two-dimensional chart. There p g_line modulo p is the negative of this polynomial, again of degree at most p−2. Its sum on every affine line vanishes modulo p, since every polynomial in one variable of degree ≤p−2 sums to zero over F_p.

For a pencil direction, the normalized chart marginal of g_line is its level-set sum divided by p (on the chart, not by the ambient fiber size). The level-set sums of p g_line are divisible by p by the preceding paragraph. Hence its pencil marginals also lie in p^(−1)M_i. This proves that integral-board saturation still has only one digit everywhere through 2p−1, including banks with a full pencil.

Reduction of A modulo p now yields [K:A(M)]=p^(r−r_A). Hadamard's adjoint index identity gives [M:B(L)] = [K':K][K:A(M)]/p^k; inserting the exact shared-offset index proves the displayed correction. There are no other-prime contributions because B A=p^(d−1)Id and L*/L has p-power order. For the pencil alone this can also be checked without any index identities: projection onto chart-constant functions averages over fibers of size p^(d−2), producing exactly (Z/p^(d−2))^(p²−1).

This concerns integral direction gluing over prime fields. It does not claim a lift over extension fields, an ordinal palette for #592, or an absolute shtuka.

## The complete three-slot Smith formula still holds

[Euler's simultaneous three-slot theorem](https://github.com/eliottcassidy2000/math/commit/f98e8c550db229b612f973854d3d2979c160e8c3) covers k≤p. The range above keeps the same three slots, even when a full pencil is present. The effective dual quantity is A^(-1)(K') inside p^(-1)M*, not inside p^(-1)M.

When there is no full pencil the stronger bound into p^(-1)M already holds. Otherwise K'/K is generated by g0=delta_origin−1/p² on the pencil chart. Its normalized marginal is delta_0/p−1/p² in each pencil direction, and zero outside the pencil. Multiplication by p gives delta_0−1/p, in the dual of the zero-sum marginal lattice. Since the preimages of K are contained in p^(-1)M, this proves A^(-1)(K')⊂p^(-1)M* in both cases. Adjoint duality gives B(L)⊃pM.

Let C=A^(-1)(K). Then G≅B(L)/(p^(d−1)C). For d≥3,
    
    p^(d−1) B(L) ⊂ p^(d−1) C ⊂ p^(d−2) M ⊂ p^(d−3) B(L).
    
So every exponent is d−3, d−2 or d−1 (zero exponents are trivial factors). Let s=rank(AB mod p on L). The number of d−1 factors is s: G is also the image of AB(L) in L/p^(d−1)L, so exactly the nonzero mod-p directions reach the top exponent. Summing exponents with the exact order formula gives

    multiplicity(d−1) = s,
    multiplicity(d−2) = k−1+2r_A−delta−2s,
    multiplicity(d−3) = r−(k−1+2r_A−delta)+s.

For d=2 the exponent bound is p already and s counts the nontrivial factors. Thus throughout k≤2p−1, two ranks and the presence of a full pencil give the full answer, without a large point-board Smith calculation.

## Three old archive comparisons

- [June full signed tournament pencil](https://github.com/eliottcassidy2000/math/commit/1aeb87fe0beebf0d38eadd24acd4e34aed16014f): a pencil can leave a realization-dependent observable fixed. Here the full projective pencil creates a common offset instead; the old signed spectrum is a different invariant.
- [Summer two-coordinate root-mode isolation](https://github.com/eliottcassidy2000/math/commit/d98c812e89fca19055d2807de8bfe70514c62a59): isolate a named coordinate before marginalizing. Here one dual-annihilator translation can remove a pair, whereas the actual old root charts do not identify these linear forms.
- [Autumn odd-modulus corridor saturation](https://github.com/eliottcassidy2000/math/commit/26534ccd0d7a8f7358a0c676a387b0d9c74b49c2): modular coverage does not imply absolute integral coverage. The separation here is tighter: the offset quotient grows while the integral board saturation depth stays fixed.

## Check the two local combinatorial facts

For p=3 the following exhausts every nonempty bank of at most five directions in the projective plane. It confirms the paired-difference bound for each direction outside a full pencil. It also tests every polynomial monomial of total degree at most p−2 on every line in the affine charts for five primes.

```js
const mod=(a,p)=>(a%p+p)%p, ck=x=>{if(!x)throw Error('check');};
const pts=[];for(let y=0;y<3;y++)for(let z=0;z<3;z++)pts.push([1,y,z]);
for(let z=0;z<3;z++)pts.push([0,1,z]);pts.push([0,0,1]);
const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x].map(x=>mod(x,3));
const dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0),3);
const norm=v=>v.map(x=>mod(x*v.find(x=>x!==0),3)).join('');
const masks=[...Array(1<<13).keys()].slice(1);let checked=0;
for(const mask of masks){
 const D=pts.filter((_,i)=>mask>>i&1);
 if(D.length>5)continue;
 const pencils=pts.filter(line=>D.filter(x=>!dot(line,x)).length===4);
 ck(pencils.length<=1);
 for(const i of D){
  const bins=new Map;for(const j of D)if(j!==i){
   const key=norm(cross(i,j)); bins.set(key,(bins.get(key)??0)+1);
  }
  if(!pencils.some(h=>dot(h,i)===0))ck(Math.max(Math.ceil((D.length-1)/2),0,...bins.values())<=2);
 }
 checked++;
}
ck(checked===2379);
const pw=(x,n,p)=>{let y=1;for(let j=0;j<n;j++)y=y*x%p;return y;};
for(const p of [2,3,5,7,11])for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let i=0;i<p-1;i++)for(let j=0;j<p-1-i;j++){
 let s=0;for(let t=0;t<p;t++)s+=pw(t,i,p)*pw(mod(a*t+b,p),j,p);
 ck(s%p===0);
}
```
