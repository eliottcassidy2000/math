# One Pascal refund can require arbitrarily high tensor rank

[Gauss's three-mask fixture](https://github.com/eliottcassidy2000/math/blob/2c12b6b10ae5374285602f08ee7b31edb03142eb/research/gauss-gilbreath-collar-mixed-tensor-refunds.md) shows that a refund can require a sum of two simple tensors. There is no universal cap at two, nor any fixed cap: an exact projected Pascal bank can have a one-dimensional refund space whose sole nonzero element has tensor rank P−2. The address list can use positive origins and obey the physical coarse slope inequality.

## Abstract circuit

Take L=F₂^r with named basis e₀,…,e_(r−1). Give r+1 endpoints the same nonzero high line ⟨h⟩. Allow only the low line spanned by e_i at each of the first r endpoints, and the line spanned by e₀+…+e_(r−1) at the last. The high dependency space K is the even-weight subspace of F₂^(r+1). Write f_i for its basis with a one at endpoint i and at the last endpoint.

The marked sum has rank r, so the refund space has dimension one. Its nonzero tensor is exactly Σ_i f_i⊗e_i. As a map L*→K it is an isomorphism. Thus its tensor rank is r, the largest possible in either factor. In particular even a test of **all** dependencies of tensor rank below r would report no refund. This is the marked simplex relation between a basis and its total sum, not an extra high direction in the endpoint sum.

## Exact projected endpoints at arbitrary scale

Fix P≥4 a power of two and r=P−2. Retain columns v=0,…,P−3 and H≥1 high rows t=0,…,H−1. Choose s=2^j−1≥H and projection offset K₀≥0. Set

    (D_i,c_i) = (2PK₀+2P(H−1)+i, 2Ps)     for 0≤i<P−2,
    (D_*,c_*) = (2PK₀+2PH+P−1, 2Ps+P−1).

In the even selector the entries are binom(c,D−2P(K₀+t)−v) mod 2. At an ordinary endpoint, the low bits of c are all zero, so only v=i works: distinct retained values of i,v differ by less than P. At the final endpoint all P-low digits are available and P−1−v lies between zero and P−1, with no borrow. The P digit is zero in both cases. The high binomial is binom(s,H−1−t) or binom(s,H−t); both are one by the binary digits of s. Hence the even masks are exactly h⊗e_i and h⊗Σe_i with h the all-ones high column.

The mixed selector subtracts P from the lower entry. For the only surviving low residues this turns the P digit to one, forbidden by the zero P digit of both origins. The mixed bank therefore vanishes and the odd bank matches the even bank. The same single maximally mixed refund is visible in each nonzero bank. The final origin increment is P−1 and the final depth increment is 2P+2; the earlier origin increments are zero. Thus interpolation with integer increments (1,0),(1,1) is possible in the depth-origin plane. This says nothing about prime turns attaining these phases or these high crops.

The construction uses the same named-bit convention as the [common low-slice card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-high-circuit-common-low-slice.md). The one-circuit criterion remains correct when the **high kernel** is one-dimensional; here only the **marked refund** is one-dimensional. Compare the [fixed-origin no-wrap classification](https://github.com/eliottcassidy2000/math/blob/149e8f7527880a1c12746d170ec135a5e26474e4/research/ramanujan-gilbreath-pascal-cover-sharp-sparsity-budget.md): changing the origin just once changes what kind of cancellation the cover can miss.

## Replay

Check the two physical selector formulas at H=3, s=3, K₀=0, and six widths, up to a unique refund of tensor rank 126.

```js
const bit=(n,k)=>k>=0&&(BigInt(n)&BigInt(k))===BigInt(k)?1:0;
for(const P of [4,8,16,32,64,128]){
 let r=P-2, E=Array.from({length:r},(_,u)=>[4*P+u,6*P]);
 E.push([7*P-1,7*P-1]);
 for(let i=0;i<E.length;i++){
  let [D,c]=E[i];if(i&&!(0<=c-E[i-1][1]&&c-E[i-1][1]<=D-E[i-1][0]))throw Error('order');
  for(let t=0;t<3;t++)for(let u=0;u<r;u++){
   let a=bit(c,D-2*P*t-u),b=bit(c,D-2*P*t-u-P);
   if(a!==Number(i===r||i===u)||b!==0)throw Error('mask');
  }
 }
}
```
