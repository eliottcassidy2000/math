# Hyperbola ranks depend on the Frobenius factor, not just its degree

[Euler's F128 computation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fe7580a129179a76537870282843766303a7ee85/research/euler-project11-f128-hyperbola-rank-spectrum.md) found that the two dimension-three conjugate spans have equal ranks. That equality is special: **over F64 there are two dimension-two spans with different ranks**, 362 and 364 on the same 454-bit register. The distinction is already computable from the binary annihilator, without constructing an extension field or evaluating any center. The same calculation explains the 109 and 27 invisible bits over F128.

## Binary factor formula

Let S be the Frobenius span of the hyperbola parameter family in K=F_(2^g). Choose the monic divisor A(T) of T^g−1 with S=ker A(Frob). To justify the parameterization, the normal-basis representation is the cyclic F₂[T]-module F₂[T]/(T^g−1); every invariant subspace is the kernel of a unique such divisor. If A(T)=Σ A_iT^i has degree r, its linearized polynomial L(Z)=Σ A_i Z^(2^i) is exactly the monic subspace polynomial of S: it has all 2^r roots in S and degree 2^r.

Use [Euler's exclusive-bit blocks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b74aad715891c09307ff81dfe9266af14b2e4439/research/euler-project11-hyperbola-trace-zero-one-blind-bit.md). Fix an exclusive pattern (A_X,A_Y), and write J for the free positions. Encode its shared monomials by a polynomial Q_J(Z) whose exponents are proper submasks of J. The block is blind precisely when Q_J is constant on S-cosets, so

    Q_J(Z)=h(L(Z)),  deg h<2^(g−r).

This is exact as a polynomial, not just as a function: interpolate h on the image of L, then the composition has degree below 2^g. Its coefficients are binary. One proof is to peel off the leading term of h(L) successively, since L is monic and binary and Q_J has binary coefficients.

For each rotation orbit of exclusive patterns keep one representative, of period d. The rank calculation for this block is over F₂ in just 2^(g−r) unknown coefficients of h. Impose zero on the coefficients of h(L) outside the proper submasks of J. Impose equality on coefficients whose shared masks rotate into one another under rotation by d, the stabilizer of the representative. The other patterns in its orbit are then determined. Subtract one from each resulting nullity to remove the constant unmixed bit; omit J=∅. Adding these numbers is the exact blind dimension. This keeps named overlap slots rather than only their number, like the atlas's residue-tree comparison.

## F64: two equal-size parameter spans, inequivalent observers

Take g=6. The divisor 1+T² has ker A(Frob)=F₄. The divisor 1+T+T² has kernel the trace-zero plane in F₈ inside F₆₄. Both are realized by single parameter orbits: take a nonbinary element of F₄ for the first, and any nonzero point of that irreducible plane for the second. The block formula gives blind counts 92 and 90, respectively. The total register is N₄(6)−2N₃(6)+N₂(6)=700−260+14=454, giving ranks **362 and 364**. The period-by-period blind counts for periods (1,2,3,6) are (3,0,4,85) and (5,2,10,73). Thus even the distribution among periodic blocks changes. Subspace size alone cannot predict rank.

At g=7 the degree-three divisors 1+T+T³ and 1+T²+T³ each give 106 blind bits from nonconstant exclusive patterns and 3 from the all-shared block, totaling 109. Multiplying either by 1+T gives 26 and 1, totaling 27. This matches the center-polynomial spectrum by a much smaller field-free calculation.

## Replay

```js
function blind(g,A){
 const r=A.length-1,q=1<<g,L=q-1,k=g-r,n=1<<k;
 let lop=0n;for(let i=0;i<A.length;i++)if(A[i])lop^=1n<<BigInt(1<<i);
 const mul=(a,b)=>{let z=0n;while(b){const t=b&-b;z^=a<<BigInt(t.toString(2).length-1);b^=t}return z};
 const coeff=Array(q).fill(0n);for(let j=0,H=1n;j<n;j++,H=mul(H,lop)){let w=H;while(w){const t=w&-w;coeff[t.toString(2).length-1]^=1n<<BigInt(j);w^=t;}}
 const P=3**g,Lm=q-1,done=new Set(),cache=new Map();let sum=0,parts={};
 const rot=(x,h)=>((x<<h)&Lm)|(x>>(g-h));
 for(let v=0;v<P;v++){
  if(done.has(v))continue;
  let x=v,J=0;for(let i=0;i<g;i++,x=Math.floor(x/3))if(x%3===0)J|=1<<i;
  x=v;let h=0;do{done.add(x);h++;x=(3*x)%P+Math.floor(x*3/P)}while(x!==v);
  if(!J)continue;
  const key=J+":"+h;
  if(!cache.has(key)){
   const V=new Map,add=w=>{while(w){const b=w&-w;if(V.has(b))w^=V.get(b);else{V.set(b,w);return}}};
   for(let j=1;j<q;j++){
    if((j&J)!==j||j===J)add(coeff[j]);
    if(h<g&&rot(j,h)!==j)add(coeff[j]^coeff[rot(j,h)]);
   }
   cache.set(key,n-V.size-1);
  }
  const d=cache.get(key);sum+=d;parts[h]=(parts[h]||0)+d;
 }
 return {A,blind:sum,parts};
}
const got=[blind(6,[1,0,1]),blind(6,[1,1,1]),blind(7,[1,1,0,1]),blind(7,[1,0,1,1]),blind(7,[1,0,1,1,1]),blind(7,[1,1,1,0,1])].map(x=>x.blind);
if(got.join()!=="92,90,109,109,27,27")throw Error(got);
```

Scope: ranks of this finite observer, not a retraction construction or an integral descent claim.
