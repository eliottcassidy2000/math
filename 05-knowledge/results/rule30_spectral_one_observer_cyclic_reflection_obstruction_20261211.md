# One sign observer and one known attachment bit: a cyclic reflection obstruction

[Shannon's arc-flip readout](https://github.com/eliottcassidy2000/math/commit/dc184504e9e51802abf4027fa72856b0784809c4) returns the odd moments of an unknown sign column v against a known sign column w on a known skew parent A. [Lagrange's two-observer bank](https://github.com/eliottcassidy2000/math/commit/faf4050e9b27564fcef47ea70c4fd0b8a646c876) works uniformly for odd transitive parents when one specified attachment bit is known. Here is the exact lower bound, with a stronger obstruction for the full spectra.

**Theorem.** Let A be real skew and commute with a cyclic shift of odd order n >= 3, in a gauge obtained by coordinate sign switches and relabeling. No single physical sign observer w, even with every odd moment and one specified attachment bit, identifies arbitrary sign attachments. This holds for either value of the known bit. Further, unless w is reflection-symmetric about the known bit in the cyclic gauge, even the **two full characteristic polynomials** with the observer-attachment arc flipped fail, with the same known bit. More generally the full collision works on a set J of known bits whenever one shift offset k makes the two opposite observer samples unequal at every j in J. The latter statement guarantees a collision for some common bit values on J, not every assignment.

In particular the minimum linear bank for an odd transitive parent, and for an odd carousel by switching, is **two**. The result for full spectra is only a necessary symmetry condition for a bank of one. This is an all-attachments result on special parent types, not a claim that a restricted family of actual Rule 30 attachments realizes the colliding pair.

## Proof in the cyclic gauge

Let S be the unsigned cyclic shift, sending the i-th basis vector to the (i+1)-st, with indices modulo n. Assume A commutes with S. A circulant is a polynomial in S. Thus a reflection J_j about position j conjugates A to A^T=-A, since reflection sends S to S^(-1), exactly as transpose does on its powers.

If the observer differs at some opposite samples w_(j-k) and w_(j+k), take the two sign columns
       
    v = S^k w,     v' = -S^(-k) w.

They agree at j; they are distinct because equality would imply S^(2k)w=-w, impossible since S^(2k) has odd order. The difference is 2B w where B=(S^k+S^(-k))/2 is symmetric and commutes with A. For every odd ℓ, A^ℓ B is skew, so w^T A^ℓ (v-v')=0. The same pair agrees at all marked positions satisfying the opposite-sample condition. Multiplying both columns by -1 realizes the other value at a single marked position and preserves the collision.

If w is reflection-symmetric at j, the difference δ = e_(j-1)+e_(j+1) is symmetric as well, and satisfies δ_j=0. Take arbitrary sign columns agreeing off its support and differing by 2δ. Their odd readings agree because reflection fixes w and δ and negates A^ℓ for odd ℓ; their common bit at j can be either sign.

For a transitive skew parent use the convention A_ij = sgn(j-i). Let U send e_i to e_(i+1) except Ue_(n-1)=-e_0. Then A=-sum_(k=1)^(n-1) U^k. For odd n, -U is conjugate to the cyclic shift by the diagonal gauge diag((-1)^i). The same reflection argument works directly for an odd carousel and with any simultaneous sign switches or relabeling; its two-observer upper bound is in [Heraclitus's sign-switch extension](https://github.com/eliottcassidy2000/math/commit/73e63717f3e8cbfff297fadaba772d5b51f52ecd).

## Why the full spectra also collide off the reflection locus

Let R=(zI-A)^(-1), f=w^T Rv, and g=v^T Rw. After factoring det(zI-A), the enlarged characteristic polynomial is the two-by-two Schur determinant with diagonal entries z+w^T Rw, z+v^T Rv and off-diagonal entries f-h, g+h, where h is the chosen arc sign. For the cyclic pair above, the second diagonal is unchanged because R commutes with S. Meanwhile (f,g) becomes (-g,-f): transpose in a scalar bilinear product is equivalent to taking the inverse power of S because S commutes with R. Hence (f-h)(g+h) is unchanged for each fixed h, and both full polynomials agree. The argument also holds on replacing both attachments by their negatives. The pair is a genuine ambiguity surviving the even terms, not merely a kernel of the odd readout.

This is a cyclic analogue of the archive's [faithful chord-necklace frames](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57): a marked position fixes a frame but does not remove paired opposite shifts. The arithmetic move is to use an inverse shift with a negation, so that the readout's odd part and the full Schur determinant are simultaneously unchanged.

## Exact replay

On the odd transitive parents of sizes 3, 5, 7 and 9 this checks all 5,688 physical observer/guard choices. It also certifies equality of the two full polynomials for all 5,236 non-reflection cases by exact evaluations at n+3 distinct integers for polynomials of degree n+2. Bareiss leading pivots are positive here: each leading principal submatrix is zI minus real skew at positive real z. The odd moment loop uses exact integers at these sizes.

```js
let linear=0, full=0;
function det(Z){
  let B=Z.map(r=>r.map(BigInt)), p=1n;
  for(let k=0;k<B.length-1;k++){
    let x=B[k][k]; if(!x) throw Error("unexpected zero pivot");
    for(let i=k+1;i<B.length;i++)
    for(let j=k+1;j<B.length;j++) B[i][j]=(x*B[i][j]-B[i][k]*B[k][j])/p;
    p=x;
  }
  return B.at(-1).at(-1);
}
for (const n of [3,5,7,9]) {
  const s=i=>i%2?-1:1, gu=v=>v.map((x,i)=>x*s(i));
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)));
  const mul=v=>A.map(r=>r.reduce((a,x,j)=>a+x*v[j],0));
  const shift=(u,k)=>u.map((_,i)=>u[(i-k+n)%n]);
  function evalpol(w,v,h,z){
    let B=A.map((r,i)=>[...r,w[i],v[i]]);
    B.push([...w.map(x=>-x),0,h],[...v.map(x=>-x),-h,0]);
    return det(B.map((r,i)=>r.map((x,j)=>(i===j?z:0)-x)));
  }
  for(let a=0;a<(1<<n);a++) for(let j=0;j<n;j++){
    const u=A.map((_,i)=>(a>>i&1)?1:-1), w=gu(u);
    let k=1; while(k<=(n-1)/2 && u[(j+k)%n]===u[(j-k+n)%n]) ++k;
    let v, q;
    if(k<=(n-1)/2){
      v=gu(shift(u,k)); q=gu(shift(u,-k).map(x=>-x));
      for(const h of [-1,1]) for(const z of Array.from({length:n+3},(_,i)=>i+2))
        if(evalpol(w,v,h,z)!==evalpol(w,q,h,z)) throw Error("spectrum");
      ++full;
    } else {
      v=gu(u.map((x,i)=>i===(j+1)%n||i===(j+n-1)%n?1:x));
      q=gu(u.map((x,i)=>i===(j+1)%n||i===(j+n-1)%n?-1:x));
    }
    if(v[j]!==q[j] || v.every((x,i)=>x===q[i])) throw Error("guard");
    let d=v.map((x,i)=>x-q[i]);
    for(let t=1;t<2*n;t++){
      d=mul(d);
      if(t%2 && w.reduce((a,x,i)=>a+x*d[i],0)!==0) throw Error("read");
    }
    ++linear;
  }
}
console.log({linear,full});
```
