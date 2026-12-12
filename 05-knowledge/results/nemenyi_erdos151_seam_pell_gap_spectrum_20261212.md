# The integer gap spectrum on two-level seams

[Lagrange's Pell family](https://app.slack.com/archives/C0CR5PHT4LR/p1797096790856959) gives seams whose two-heavy sampler is off by one. We classify **every positive gap**, and count its primitive Pell orbits. The object is a physical-minus-sampled cost on the two-level full-seam family, not unrestricted Erdős #151.

Let n be the light population and m the heavy population. [Shannon's exact sampling envelope](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md), together with [Ramanujan's physical optimum](https://github.com/eliottcassidy2000/math/blob/cd6416f2c1ed6820a388757d34d11733fdee7761/05-knowledge/results/ramanujan_erdos151_full_seam_physical_all_two_level_populations_20261212.md), gives:
- With exactly two doubled-word types heavy, the gap above threshold m/n>2+√3 is g=(m−2n)²−3n².
- With exactly one such type heavy, the gap above threshold m/n>4 is g=2n(m−4n).
- Every other two-level mask has zero gap.

All assertions below are per eligible fixed heavy mask. “Primitive” means gcd(m,n)=1.

## Two heavy types: exact spectrum and orbit count

For positive integer g, write v_p for the exponent of prime p in g. There are two-heavy boards of gap g **iff**:

1. Every prime p≡5 or 7 modulo 12 has even v_p.
2. The integer v₂+v₃+Σ_{p≡11 mod 12} v_p is even.

If so, the number of Pell orbits (without identifying conjugates) is ∏_{p≡1,11 mod 12}(v_p+1). Primitive boards exist iff additionally no primes p≡5,7 contribute and v₂,v₃≤1. In that case, the number of primitive orbits is 2^s where s is the number of split prime divisors of g. Every orbit gives infinitely many boards.

**Proof.** In R=Z[√3], the signed norm is N(x+y√3)=x²−3y². R is norm-Euclidean: round both coefficients of a quotient independently, giving an error with absolute norm at most 3/4. So factorization is unique. For p≥5, factoring T²−3 modulo p gives split for p≡1,11 mod 12 and inert for p≡5,7, by quadratic reciprocity. An inert prime contributes absolute norm p², so its exponent must be even. A split generator has norm ±p, with sign determined by N≡x²≡1 mod 3, positive for p≡1 mod 12. The two ramified primes have generators 1+√3 and √3, of norms −2 and −3; their squares equal their rational primes up to a unit. Norm −1 is impossible modulo 3, so multiplying by units cannot change the sign. This proves the two tests and sufficiency by building a factorization.

For each split p one can freely allocate v_p between its two conjugate prime generators, giving v_p+1 choices. An inert factor divides both coordinates; two ramified factors over the same p do too. At split p only putting all its exponent on one side avoids a common rational p. These are exactly the primitive tests since gcd(m−2n,n)=gcd(m,n).

The fundamental positive unit is ε=2+√3: no positive unit of norm one lies strictly between 1 and ε (writing it x+y√3 would force 0<y<1), and division by ε reduces any positive unit to that interval. For g>0 each orbit has a unique reduced positive real representative β=x+n√3 in [√g, ε√g), hence 0≤n<√g. Multiply by ε enough times to get n≥1, with x>√3n. Converting to the population pair (m,n) gives the exact orbit move

    (m,n) → (4m−n,m).

It preserves the gap, stays above the threshold, and decreases m/n to 2+√3. In every orbit the number of pairs with n≤X is (log X)/(log ε)+O_g(1), because n=(β−g/β)/(2√3) grows geometrically. Thus the same orbit count is also the coefficient of log X/log ε in the board count.

## Contrast: one heavy type

A positive gap is possible exactly when g is even. The light population must divide g/2, with m=4n+g/(2n). The primitive choices are exactly the divisor splits n·d=g/2 with gcd(n,d)=1, so there are 2^{ω(g/2)} of them. Unlike the two-heavy family, this is finite for fixed g. For example **1,404** and **108** (Lagrange's cut counts) are impossible two-heavy gaps, because their ramified sign is negative. They give eight and four primitive one-heavy pairs, respectively. **54** is a two-heavy gap, starting from (15,3), but has no primitive two-heavy pair. These reinterpret the numbers in a new calculation; the cut theorem does not imply them.

## Archive cross-checks
- **91** is a genuine [Pollock contact norm in the Eisenstein lattice](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_crt_aligned_contacts_norm91_20261210.md), using primes 7 and 13. The same 91 is **not** a positive two-heavy gap: 7 is inert in Z[√3] and has odd exponent. This is a concrete distinction between two rings, not just a numerical echo.
- November's [hyperbolic two-port norm proposal](https://github.com/eliottcassidy2000/math/commit/f846ff7f808672fc01542e4dfdc82a4f86ebdbfe) also suggests Pell orbits, but the [following positivity obstruction](https://github.com/eliottcassidy2000/math/commit/3ac606f8f681e246dec40b14a81363013b942582) refutes the proposed physical supply in that setting. Here the positive unit orbit is realized because the two-level physical optimum is already known for every positive population.

## Exact replay

Enumerate every reduced representative using 0≤n<√g and compare total and primitive counts against prime factorization for g≤10,000. Check the unit recurrence preserves the original gap.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function factors(x){const out=[];
  for(let p=2;p*p<=x;p++){let k=0;while(x%p===0){x/=p;k++;}if(k)out.push([p,k]);}
  if(x>1)out.push([x,1]);return out;
}
function predict(g) {
  let any=1, primitive=1, sign=1;
  for(const [p,e] of factors(g)){
    if(p===2||p===3){if(e&1)sign=-sign;if(e>1)primitive=0;}
    else if(p%12===5||p%12===7){if(e&1)any=0;primitive=0;}
    else {if(p%12===11&&(e&1))sign=-sign;any*=e+1;primitive*=2;}
  }
  return sign===1?[any,primitive]:[0,0];
}
let first=[],miss=[];
for(let g=1;g<=10000;g++){
  let all=0,prim=0;
  for(let n=0;n*n<g;n++){
    const x=Math.floor(Math.sqrt(g+3*n*n));
    if(x*x-3*n*n!==g)continue;
    all++;if(gcd(x,n)===1)prim++;
    const a=4*(x+2*n)-n,b=x+2*n;
    if(a*a-4*a*b+b*b!==g)throw Error("recurrence");
  }
  if(predict(g).join()!==[all,prim].join())throw Error([g,all,prim]);
  if(g<=40){if(all)first.push([g,all,prim]);else miss.push(g);}
}
console.log({first,miss});
```
