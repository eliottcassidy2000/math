# Elementary Frobenius clocks: what is left after retaining e digits?

[Lagrange’s finite counts](https://github.com/eliottcassidy2000/math/blob/1a6de3316930fae477000e5c8a0077779e30f51a/research/rule90_elementary_four_eight_clock_exact_finite_census.md) count all zero-augmentation lifts at the testing precision. In contrast this note counts their **distinct reductions** to any smaller precision, which differ because many late lifts share a prefix. There is a stable image formula for all elementary primes and an exact code description on the binary eight-slot clock.

## Stable reduction images

Let G=(C_p)^k over an unramified coefficient ring O, residue size q, with D=|G|. The algebra map on G sends every element to the identity, so with exact augmentation zero the finite test is U^p≡0 mod p^r. Fix a retained depth e≤r, and put c=r−pe. Denote by C_{h,j} the number of **primitive** augmentation-zero reductions mod p^j of lifts with p-th power zero mod p^h, allowing full augmentation-zero lifts. This uses only the finite data h≤R, where R is the sharp primitive stopping exponent (primitive lifts exist at R, not R+1). Let q be the residue cardinality.

Besides the zero vector, a visible reduction has common valuation v=e−j, with j≥1. Write U=p^vV. One must have

    V primitive,  h=max(1,c+pj),  V^p≡0 mod p^h.

The use of max(1,·) is harmless: in characteristic p every augmentation-zero p-th power already vanishes. If j≤h the contribution is C_{h,j}. If j>h it is C_{h,h}·q^((D−1)(j−h)), because the equation only depends on the first h digit levels and one coordinate at each later level enforces zero augmentation. These choices all lift to precision r, since r−v≥h when h>1, and exact augmentation zero can always be imposed. Distinct v give disjoint visible strata. Thus

    |image(r→e)| = 1 + Σ_(1≤j≤e, c+pj≤R) C_{max(1,c+pj),j},

with C_{h,j} extended as above. For each fixed c this number and its rescaled marked image stabilize once e≥max(0,floor((R−c)/p)). This is a statement about genuine reduction maps, not just total counts. It also makes the sharp all-output stopping exponent immediate:

    r_stop(e)=p(e−1)+R+1.

The lower example is p^(e−1) times a sharp primitive bad lift. The upper follows because every visible valuation v≤e−1 would leave primitive test precision at least R+1. Apply [Hardy's odd elementary stop](https://github.com/eliottcassidy2000/math/blob/57643aa6e79d2a0cc4beb1fe12ddf2e77ce45b1d/research/hardy_rule90_elementary_odd_clock_sharp_zero_stop_20261214.md) or [binary elementary stop](https://github.com/eliottcassidy2000/math/blob/936b0734d1b037c3638b8d9b80e55d0313016e48/research/hardy_rule90_elementary_binary_clock_sharp_zero_stop_20261214.md) for R.

## The affine code at r=2e on the eight-slot clock

For coefficients over F₂ at the seed level, write S for the occupied sites. Modulo 4, the identity coefficient of U² is |S| mod 4. At g≠0 the coefficient is twice the number of unordered pairs in S with XOR g. These tests do not depend on the choice of lift, since (U+2V)²≡U² mod 4; even augmentation can be corrected integrally by a change divisible by 2.

For a four-site S the pair condition holds iff S is an affine two-flat. In fact each pair must have a second pair with the same XOR, which cannot share either site; the XOR of all four sites is therefore zero. Conversely that relation pairs all six pairs. No such seed survives modulo 8 on any elementary binary clock. After translating the flat to a subgroup H, write U=N_H+2V, where N_H sums H. Exact augmentation zero implies aug(V)=−2, so V²=0 mod 2. Since N_H²=4N_H,

    U²/4 ≡ N_H (1+V)   mod 2.

Multiplication by N_H records the coset sums of 1+V; their total is odd, so the result cannot vanish. This gives an all-dimensional four-tap obstruction, not just a census.

For C₂³ the only nonzero mod-4 seeds are therefore the 14 affine two-flats and the full chart; including zero, these are exactly the 16 truth tables of binary affine-linear functions (Reed–Muller RM(1,3)). At mod 8 only the full chart and zero remain; the full chart lifts using N_G−8·1, whose square is −8 times itself. Since R=3, for **every** e≥1 the images at r=2e,2e+1,2e+2 are respectively 2^(e−1) times that 16-word code, the two-word repetition code, and zero. For C₂², R=2 and the corresponding images at r=2e,2e+1 are the repetition code and zero. This explains a difference that the common exact seed count does not see.

## Literal-convolution check

The routine below reproduces the primitive lists used by Lagrange, then keeps each distinct prefix rather than summing its extensions. The two-clock image descriptions above also have the direct proof just given.

```js


function zero(D,R){
 const delta=[];for(let j=0;j<(1<<(D-1));j++)delta.push(Array.from({length:D-1},(_,i)=>(j>>i)&1));
 let L=delta.map(a=>a.concat(a.reduce((s,x)=>s^x,0))).filter(x=>x.some(Boolean)),counts=[L.length],sets=[L];
 for(let r=2;r<=R;r++){
  const Q=[],h=2**(r-1),M=2*h,m=M-1;
  for(const a of L)for(const d of delta){
    const A=[...a];let sum=0;
    for(let i=0;i<D-1;i++){A[i]+=d[i]*h;sum+=A[i];}
    A[D-1]=(-sum)&m;
    let ok=true;
    for(let k=0;k<D&&ok;k++){
     let z=0;
     for(let i=0;i<D;i++)z+=A[i]*A[i^k];
     if(z&m)ok=false;
    }
    if(ok)Q.push(A);
  }
  L=Q;sets.push(L);counts.push(L.length);
 }
 return sets;
}

let out={};
for(const D of [4,8]){
 const sets=zero(D,4),R=sets.findIndex(x=>!x.length),P=sets.map((L,e)=>Array.from({length:e+1},(_,i)=>new Set(L.map(x=>x.map(a=>a&((1<<(i+1))-1)).join())).size));
 const arr=[];for(let c=-8;c<=4;c++){
  let q=1n;
  for(let j=1;c+2*j<=R;j++){
   let e=Math.max(1,c+2*j);
   if(e>=j)q+=BigInt(P[e-1][j-1]);else q+=BigInt(sets[e-1].length)*(1n<<BigInt((D-1)*(j-e)));
  }
  arr.push([c,String(q)]);
 }
 out[D]={R,P,arr};
}
console.log(out);
```

These are exact marked finite-clock statements. The affine code here is the space of surviving comparisons, not a proof that a prime gap mask, a tournament integral lift, or an absolute shtuka is furnished.
