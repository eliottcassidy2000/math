# Compile dyadic blocks, not individual bits, in Chan–Pak's tournament register

[Euler's backedge-cone bit compiler](https://github.com/eliottcassidy2000/math/blob/67eb9dd69d99dae9c446c49ab43b2b822af998fc/research/euler-chan-pak-backedge-cone-dyadic-bit-compiler.md) reaches every odd Hamilton-path residue modulo 2^t with O(t²) vertices. Here the same cone plus ordered joins gives **O(t²/log t)** vertices. The construction works in blocks of about log₂ t bits. It uses a vacancy value at three to tune a whole dyadic block; no search over tournaments is needed. The true Hamilton-path count is not controlled above bit t.

Use [Kaczynski's cone formula](https://github.com/eliottcassidy2000/math/blob/463f18a5c9346960362fe8d484624eee8b7bb0d8/research/chan-pak-vacancy-polynomial-module-congruence-backedge-cone.md): adding a source and sink and reversing their mutual arc sends H to H+2V(2). Universal sources multiply V(k) by k each. Ordered joins multiply H because every Hamilton path traverses the two blocks in their prescribed order.

## 1. A block gadget from two cones

Let T_m be transitive, so V(k)=k^(m−1). Its cone U_m has
```
H(U_m)=1+2^m,      V_{U_m}(2)=2^(m+1)−1+3^m.
```
Insert j−2 successive universal sources outside U_m, then cone again, for any j≥2. The new Hamilton count is exactly
```
1+2^m+2^j [2^m + (3^m−1)/2].
```
For m≥j+b, this becomes 1+2^j u modulo 2^(j+b), with u=(3^m−1)/2 mod 2^b.

For b≥2, the odd powers of 3 modulo 2^(b+1) run through precisely the residues 3 mod 8, and the even powers through precisely the residues 1 mod 8. Indeed consecutive squaring gives v₂(3^(2^k)−1)=k+2 for k≥1, and the cosets have the resulting cardinalities. Thus **any u≡0 or 1 mod4** can be built with m lying in an interval of length 2^(b−1) immediately after j+b. The gadget costs at most 2j+b+2^(b−1)+O(1) vertices. For a one-bit terminal block the needed residue can just be lifted to 0 or 1 mod4.

## 2. At most two gadgets write a digit

Suppose the current H agrees with the target z below bit j. Write
```
d = [(z−H)/2^j] H^(-1) mod 2^b.
```
We need a multiplier 1+2^j d mod 2^(j+b). With j≥b products of such multipliers add their digits without a cross term. Choose:
- d≡0 or1 mod4: one j-gadget, or no move for d=0.
- d≡2 mod4: two j-gadgets, with digits 1 and d−1.
- d≡3 mod4: a (j+1)-gadget of digit 1 and a j-gadget of digit d−2.

The last case is the useful shifted lane: it writes 2 at the current block without a third gadget. In each case all requested individual digits are 0 or 1 mod4. Appending these gadgets by ordered join implements the desired multiplier and leaves all earlier bits untouched.

Initialize the low b bits using ordinary single cones on transitive j-vertex blocks, whose H is 1+2^j; append a block only when bit j needs a flip. This costs O(b²). Now process blocks j=b,2b,...; in the last block use its actual remaining width. Taking b=floor(log₂ t) gives O(t²/log t). More sharply, take b=floor(log₂ t−2log₂ log₂ t) for large t. Then b∼log₂ t and 2^b=o(t); summing the per-block cost of at most 4j+2b+2^b+O(1) gives an upper bound (2+o(1))t²/log₂ t. No improvement to this asymptotic constant is asserted to be sharp.

## Strong tournaments at every sufficiently large prescribed order

Given an output tournament of order N₀, append s universal sources and cone once more. Its order is N₀+s+2, and its Hamilton count changes by 2^(s+1)V(2). For every s≥t−1 this preserves the residue modulo 2^t. The cone is strongly connected for every nonempty carrier because s→carrier→t→s connects all vertices through the two marked endpoints. Thus the same bound with O(t) padding applies to **strong tournaments at every sufficiently large prescribed order**. This refines the dyadic-only vertex order of the [mixed-moduli theorem](https://github.com/eliottcassidy2000/math/blob/48389544262b11fcda4767d650c631f889a9c5ee/05-knowledge/results/cauchy_chan_pak_exact_vertex_order_mixed_moduli_20261210.md); it does not improve the mixed odd factor in that theorem.

## Reproducible residue replay

The following checks all 4094 odd residues at precisions 2 through 12 directly against the algebraic transfers. Operations specify ordinary tournaments: universal sources, the two-vertex backedge cone, and ordered joins.
```js
function pow(a,n,mod){let b=1n;for(;n;n>>=1n,a=a*a%mod)if(n&1n)b=b*a%mod;return b}
function compile(t,z,b){
 const modulus=1n<<BigInt(t), mod=(x,m)=>((x%m)+m)%m;
 let h=1n,order=1;
 const add=(s,m)=>{
  const h1=1n+pow(2n,BigInt(m),modulus);
  const v2=pow(2n,BigInt(m+1),modulus)-1n+pow(3n,BigInt(m),modulus);
  h=mod(h*(h1+pow(2n,BigInt(s+1),modulus)*v2),modulus);
  order+=s+m+4;
 };
 for(let j=1;j<b;j++)if(((h^z)>>BigInt(j))&1n){h=h*(1n+(1n<<BigInt(j)))%modulus;order+=j+2}
 for(let j=b;j<t;j+=b){
  const q=Math.min(b,t-j),D=1n<<BigInt(q),D2=2n*D;
  const low=1n<<BigInt(j),d=mod((z-h)/low, D)*invOdd(h,D)%D;
  function gadget(s,u){
   const m0=j+b+1;
   let m=m0;while(pow(3n,BigInt(m),D2)!==1n+2n*mod(u,D))m++;
   add(s-2,m);
  }
  if(d){
   if(d%4n===0n||d%4n===1n)gadget(j,d);
   else if(d%4n===2n){gadget(j,1n);gadget(j,d-1n)}
   else {gadget(j+1,1n);gadget(j,d-2n)}
  }
  if(mod(h-z,low*D)!==0n)throw Error("digit");
 }
 if(h!==mod(z,modulus))throw Error("wrong output");
 return order;
}
function invOdd(h,M){
 let a=h%M,b=M,s=1n,t=0n;
 while(b){let q=a/b;[a,b]=[b,a%b];[s,t]=[t,s-q*t]}
 return (s%M+M)%M;
}
let checked=0;for(let t=2;t<=12;t++)for(let z=1n;z<(1n<<BigInt(t));z+=2n){compile(t,z,Math.min(t,3));checked++}
if(checked!==4094)throw Error("coverage");
```

The automorphism-tower analogy is operational: carry a larger auxiliary register than the current output, and use its hidden part to change a whole next block while protecting all previous blocks. The proof gives modular coverage only; neither exact Chan–Pak coverage nor a tower equivalence follows.
