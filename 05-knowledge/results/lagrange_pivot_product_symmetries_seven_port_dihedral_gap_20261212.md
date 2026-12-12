# The product-bank symmetries, and the seven-port reflection gap

[Heraclitus's cyclic bank](https://github.com/eliottcassidy2000/math/commit/e19ba5cc9a921ebcdf0987e786741125c4896200) raises the question of which symmetries an optimal repair can keep for free. The field-product bank has an exact semilinear symmetry group, but more general optimal banks need not share its limits. At seven ports rotation costs no extra bit, while reflection costs exactly one.

## Symmetries of the field-product bank

Let K=F_(2^(n−1)); use the n port labels u_i forming a basis and its sum. The edge read has label u_i u_j. Every permutation σ of the labels extends uniquely to a binary linear map S on K, as the only dependence is their total sum. If it transports the parity bank, some linear invertible L satisfies L(u_i u_j)=S(u_i)S(u_j) for distinct i,j. Summing over j≠i supplies the same equality for i=j. By bilinearity, L(xy)=S(x)S(y) on all of K. Set a=S(1). Then L(x)=aS(x), and S(x)/a is a binary linear field automorphism. Conversely any S(x)=a·x^(2^j) that permutes the simplex induces L(x)=a²·x^(2^j). Thus the symmetry group is exactly the set-stabilizer of the port labels in the one-dimensional semilinear group. This applies to linear transport of differences; an orientation convention can additionally introduce an affine offset on individual boards.

If this product bank keeps an n-cycle (n≥2), its S has order n because the labels span. Its image in the cyclic field automorphism group of order n−1 is therefore trivial. It is multiplication by a scalar a of order n; its orbit spans K only if a generates the field, equivalently ord_n(2)=n−1. This requires n to be an odd prime. Conversely at every such prime all n-th roots make a simplex: the nontrivial roots have irreducible degree n−1, and their geometric sum is zero. The semilinear criterion then keeps the entire affine group on the cyclic ports, not just rotations or reflections: the scalars give all translations and powers of 2 give every multiplier. No other permutation of ports preserves this bank.

## Seven ports: six bits for rotations, seven for the dihedral group

The product criterion excludes a 7-cycle since ord_7(2)=3. It is not a lower bound for other banks. Here the exact results are six bits for rotations and seven for rotations plus reflection, by a finite exhaustive certificate with small Fourier coordinates.

Write F₈=F₂[t]/(t³+t+1). Index the seven ports cyclically. Each edge is uniquely {j,j+ℓ} for ℓ∈{1,2,3} and j mod 7. Its two Fourier labels are (v_ℓ t^j, w_ℓ t^(3j)). They transport the rotation by (x,y)↦(tx,t³y). For v=(1,7,7), w=(1,7,6), using polynomial-basis binary integers, all 966 unordered erased rectangles are detected. The star bound proves six is optimal.

To see why reflection costs more, any dimension-six bank is surjective after discarding unused outputs, again by the star bound. The rotation action on the binary edge space has three copies of its regular module. The polynomial X⁷+1 factors as (X+1)(X³+X+1)(X³+X²+1) over F₂, so its irreducible factors have dimensions 1,3,3; inversion exchanges the two cubic types. Any dihedral-equivariant quotient of dimension six must have one of each cubic type: an all-trivial quotient has dimension at most three, and reflecting forces the two cubic multiplicities equal. Thus the two Fourier labels above exhaust possibilities. Independent nonzero rescalings of the cubic coordinates normalize each coefficient triple to first nonzero coefficient 1. The reflection j↦−j sends the edge label indexed by (j,ℓ) to the label indexed by (−j−ℓ,ℓ). It transports the bank precisely if v_ℓ t^(−ℓ)=f·w_ℓ² for one fixed f∈F₈^×. This is the first-coordinate condition: the intertwiner of the two actions must be a scalar times squaring because (t³)²=t⁻¹. The second coordinate condition follows by squaring the reflection map to the identity, using the inverse of the first-coordinate intertwiner.

The exact enumeration checks 73 choices per cubic coefficient triple. Of the 5,329 ordered normalized pairs, 402 detect all rectangles, and none of those preserves reflection. For a seven-bit dihedral bank, take v=(1,6,2), w=(1,7,3) with f=5, and add one ordinary invariant parity on the ℓ=1 edges. Every rectangle is detected. This obtains sharp cost without assuming that all equivariant banks come from a field product.

## Exact replay

```js
const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&8)a^=11;}return z;};
const pow=[1];for(let j=1;j<7;j++)pow.push(mul(pow.at(-1),2));
let sig=[];
for(let A=1;A<127;A++)for(let B=127^A;B;B=(B-1)&(127^A))if(A<B){
 let x=[0,0,0],y=[0,0,0];
 for(let l=1;l<=3;l++)for(let j=0;j<7;j++){const k=(j+l)%7;
 if(((A>>j&1)&&(B>>k&1))||((B>>j&1)&&(A>>k&1))){
 x[l-1]^=pow[j];y[l-1]^=pow[3*j%7];}}
 sig.push({A,B,x,y});}
const rows=[];
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++){
  const v=[a,b,c]; if(v.find(x=>x)!==1)continue;
  const ls=k=>sig.reduce((m,s,i)=>v.reduce((q,w,j)=>q^mul(w,s[k][j]),0)?m:m|(1n<<BigInt(i)),0n);
  rows.push([v,ls("x"),ls("y")]);}
let cyclic=0,dihedral=0,examples=[];
for(const [v,x] of rows)for(const [w,,y] of rows)if(!(x&y)){
 cyclic++;
 for(const f of pow)if(v.every((a,j)=>mul(a,pow[6-j])===mul(f,mul(w[j],w[j])))){
  dihedral++;examples.push([v,w,f]);
 }}

const cv=rows.find(z=>z[0].join()==="1,7,7"), cw=rows.find(z=>z[0].join()==="1,7,6");
if(!cv||!cw||(cv[1]&cw[2]))throw Error("cyclic fixture");
const dv=rows.find(z=>z[0].join()==="1,6,2"), dw=rows.find(z=>z[0].join()==="1,7,3");
const f=pow.find(f=>dv[0].every((a,j)=>mul(a,pow[6-j])===mul(f,mul(dw[0][j],dw[0][j]))));
const extra=sig.reduce((z,{A,B},i)=>{
 let d=0;for(let j=0;j<7;j++){const k=(j+1)%7;d^=((A>>j&1)&&(B>>k&1))||((B>>j&1)&&(A>>k&1));}
 return d?z:z|(1n<<BigInt(i));
},0n);
if(!f||((dv[1]&dw[2])&extra)||cyclic!==402||dihedral!==0)throw Error("dihedral fixture/count");
console.log({rectangles:sig.length,cyclic,dihedral,f});
```
