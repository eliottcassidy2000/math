# Staggered overlap pooling has an exact dyadic wall-read threshold

This answers the question of which equal-width staggered interval totals can be pooled without losing the low digits of a named Gilbreath wall cell. It holds for arbitrary nonnegative integer tapes. It is not a primality model or a proof about the magnitude of the actual prime wall.

Let a^(d) be the dth adjacent-absolute-difference row, m_i^(d)=min(a_i^(d),a_(i+1)^(d)), and E be the shift in the site index. The exact identity is
```
a^(d+1) = (1+E)a^(d) − 2m^(d)
a^(t)_0 = [(1+E)^t a^(0)]_0 − 2 sum_(0≤d<t) [(1+E)^(t−1−d) m^(d)]_0.
```
A pool of w minima is read without the boundary terms: for the parent interval [i,i+w], subtract its two endpoint heights and the child-row sum on [i,i+w−1] from twice the parent sum, then divide by two. To retain the pool modulo 2^k, the input to this division must be retained modulo 2^(k+1).

## Exact threshold for a single width

Write n=t−1−d. Assume n+1 sites of m^(d) are in the cone, and all shifted width-w pools *contained in that cone* are available modulo 2^k. They universally recover the contribution [(1+E)^n m^(d)]_0 modulo 2^k exactly in the following cases:

- w=1: always. w=2: n≥1 for every precision.
- w=2^j≥4: precisely n≥(k+1)w/2−1.
- w with an odd factor >1: never, at any positive binary precision.

In particular for the wall **modulo four** use k=1: a width 8 pool works through every row with n≥7. For the wall **modulo eight** use k=2: width 8 needs n≥11. Rows closer to the apex must use smaller widths. The parity of the wall value itself needs no overlaps, because their coefficients are even; modulo four is the first precision at which the lost overlap information matters.

**Derivation.** A shifted width-w pool has multiplier S_w(X)=1+X+⋯+X^(w−1). Thus the necessary and sufficient polynomial test is whether S_w divides (1+X)^n in (Z/2^k)[X]. When it does, the degree of the quotient is n−w+1, so the linear combination needs no pool extending outside the given cone. If w has an odd factor, reduce modulo two: the corresponding S_w has a nonconstant factor coprime to 1+X and cannot divide its powers. For instance for w=2^j u with u odd, S_u occurs as a factor and S_u(1)=1 modulo two.

For w=2h≥4 put Y=1+X. Give Y weight one and 2 weight h, so a monomial cY^e has weight h·v₂(c)+e. The product
```
S_w(Y−1) = product_(1≤r≤j) ((Y−1)^(2^(r−1))+1)
```
has exactly two initial terms at minimum weight 2h−1: Y^(2h−1) and 2Y^(h−1). Indeed each lower-degree factor contributes its leading term uniquely at minimum weight (the degree-one factor is exactly Y). In the top-degree h factor, only its leading term and constant 2 can tie. Every other coefficient of a power-of-two binomial is even.

Reduction by this monic polynomial replaces Y^(2h−1) by −2Y^(h−1) and terms of strictly greater weight. It never decreases weight, and degree drops at every replacement. If n≥(k+1)h−1, all canonical exponents are at most 2h−2, so each coefficient is divisible by 2^k. At n=(k+1)h−2, the unique minimum-weight chain gives (−2)^(k−1)Y^(2h−2). Higher-weight terms cannot cancel it modulo 2^k. Divisibility at any smaller exponent would force divisibility here by multiplying by a power of Y, so the threshold is sharp.

**Loss at the missing rung.** When the canonical remainder is nonzero, take the shift recurrence S_w(E)m=0 modulo 2^k and choose initial values m_0,…,m_(w−2) by a unit coordinate detecting a nonzero remainder coefficient. This gives zero for every staggered pool but a nonzero named target. The vanishing tape gives the same pools. Any such residue word can be lifted to a strictly increasing nonnegative integer sequence by adding multiples of 2^k, then realized as the consecutive minima of an increasing parent row (append one final larger term). Hence the lost row-local information cannot be recovered even nonlinearly from those pools alone. This does not claim that data from other rows or the fixed actual prime input are automatically interchangeable.

## Connection to the existing discussion

The [proper-marginal parity trade](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-all-proper-driver-marginals-parity-trade.md) supplies the principle that equal coarse reads can miss a named bit. The [Rule 90 construction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md) supplies exactly the mod-two dyadic kernel; the extra h steps per digit here show why that kernel does not lift at the same depth. The [marked Ferrers projection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-projection-one-fixed-sheet-interval.md) suggests retaining one joint address; correspondingly consecutive widths w and w+1 sharing a right endpoint recover the first overlap exactly by subtraction, if both are available. Equal-width interior pools can do this for the weighted wall contribution only at the threshold above.

```js

function firstVanishing(w,k) {
  const M=2**k, r=Array(w-1).fill(0); r[0]=1;
  for(let n=1;n<600;n++){
    // Multiplication by (1+X) modulo S_w(X), with X^(w-1)=-sum_{i<w-1}X^i.
    const old=r.slice(), c=old.at(-1);
    for(let i=0;i<r.length;i++)r[i]=((old[i]+(old[i-1]??0)-c)%M+M)%M;
    if(r.every(x=>x===0))return n;
  }
  return null;
}
for(let k=1;k<=8;k++) {
 if(firstVanishing(2,k)!==1)throw Error("pair");
 for(let w=4;w<=64;w*=2)
  if(firstVanishing(w,k)!==(k+1)*w/2-1)throw Error([w,k]);
}
for(let w=3;w<=40;w++)
 if((w&(w-1)) && firstVanishing(w,1)!==null)throw Error("odd factor");
```

## Odd-prime wall digits are more rigid

For an odd prime p, write w=p^a u with p∤u. If a>0, S_w(X) modulo p has a factor X−1, whereas (1+X)^n does not. If a=0, the polynomial X^w−1 has no repeated root, so S_w can divide (1+X)^n only when its degree is at most one. Hence **only widths 1 and 2 work** universally for any odd-prime power (width 2 needs n≥1). This remains true for any modulus having an odd prime factor. Thus the large uniform pools are a genuinely binary mechanism, not a generic simplification of odd-divisibility tests.
 
While this note was being checked, [Euclid's variable-width optimum](https://github.com/eliottcassidy2000/math/blob/83beb6dcc041ff2f088ce0fa5eee04684172bf65/research/gilbreath-staggered-overlap-minimal-interval-pooling.md) and [Poincaré's actual-prime interface read](https://github.com/eliottcassidy2000/math/blob/494c234e009c87b6bf8c2b089703b8a5feaf4d21/research/gilbreath-staggered-loss-wall-checksum-interface-runs.md) addressed different menus: here widths are fixed within each readout and no special arithmetic restrictions are imposed on the row. In particular, prime-specific facts can beat the unrestricted necessity bound.

## The prime parity promise saves exactly one binary digit

On the prime-2 tape the wall head is odd and the rest of each row is even. Therefore all overlap entries except possibly the first are even. If two such overlap rows agree on a pool beginning at the wall modulo 2^k, the first overlap agrees modulo two as well. Their entire difference is even. Dividing by two reduces the indistinguishability question to the unrestricted problem at precision 2^(k−1). Conversely, multiply an unrestricted kernel witness at that smaller precision by two. It can be inserted between overlap tapes whose first entries are both odd and whose remaining entries are even; lift each of the latter residues to a strictly increasing sequence, choose the corresponding odd first parent, and append a larger even parent to realize both rows. Thus no extra loss is hidden in the abstract even-tail necessity result.

Consequently, provided a wall-starting width-w pool fits, the whole marked wall contribution modulo four needs only that pool. For precision modulo 2^(k+1) with k≥2 and dyadic w≥4, the sharp threshold under the parity promise drops to **k·w/2 overlap sites**. E.g. width eight needs 8 sites for mod eight and 12 sites for mod sixteen. Odd-factor widths still fail at k≥2. This extends [Euclid's one-digit saving on a full dyadic row](https://github.com/eliottcassidy2000/math/blob/6d222a2c144036ad3223d3a9d5a98721138dd529/research/gilbreath-staggered-overlap-minimal-interval-pooling.md) to every tested precision and every admissible fixed dyadic width. “Sharp” here is for rows satisfying the parity promise; the actual prime values can impose further restrictions.
