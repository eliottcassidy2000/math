# The mixed order-seven symmetry is also impossible for the rank-six seven-probe bank

[Lagrange's proper cyclic symmetry obstruction](https://github.com/eliottcassidy2000/math/blob/a8d947ddef44846c932537c0ee1956ddef73e298/research/lagrange-tower-rank-six-probes-proper-cyclic-symmetry-obstruction.md) leaves only the mixed-isotypic order-seven case among nontrivial groups acting freely on nonzero parameters. This case is also excluded, by a finite exact tensor census of **two 15-bit lists**, followed by early-exit rank checks on just nine parameter orbits. Together these results exclude any nontrivial fixed-point-free cyclic symmetry. They do not exclude order-seven actions with fixed points or an asymmetric bank.

## Normalize the border pairings

Use the [corank-one border reduction](https://github.com/eliottcassidy2000/math/blob/5b0fca36fae003f3fa276eed159ad485f872716b/research/lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md). The two averaged scalar borders remain 1 on every nonzero named null vector, because each term in an odd-order average is itself 1 on the corresponding transported null vector. The averages are perfect pairings (any nonzero parameter in a radical would fail its receipt); hence the input representation is dual to the parameter and the output is isomorphic to the parameter.

Let K=F₈, with ω a nonidentity generator of K*, and use parameter coordinates (x,y) with action (ωx,ω⁻¹y). These are the two mixed irreducible types since the two nontrivial Frobenius orbits are {1,2,4} and its negative. Independently choose dual input coordinates (a,b) with actions (ω⁻¹a,ωb) making the right border Tr(xa+yb). Choose output coordinates with action (ω,ω⁻¹) making the left border column (x,y), since the trace identifies the output dual pairing. These independent choices do not further restrict the tensor.

Each K-valued component of a binary bilinear map is uniquely a sum of monomials with Frobenius exponents 1,2,4 in each variable. For parameter type s, input type u and output type o, a term survives iff the weight sum is the output weight modulo seven. Each of the two parameter types leaves five monomials, with a three-bit coefficient each. Thus the full search is exactly the product of two 2^15 lists, not an ansatz with at most two monomials.

## Count at the nine orbit representatives

The nonzero parameter vectors have representatives (1,0), (0,1), and (1,y) for y∈K*. The pure representatives only depend on their own lists. A rank check with tracked dependency tests that the corner has exactly one right null direction and that the right border is nonzero there; a final reduction of the left border column tests that it is outside the image. This is exactly the two-border criterion, without guessing the bottom-right scalar.

Each pure screen leaves **3,920** tensors in its half. Joining them and testing y in the binary-field order 1,2,…,7 leaves
```
2,302,464; 315,616; 38,880; 3,384; 204; 0; 0.
```
In particular even the sixth mixed orbit test exhausts every surviving pair. The replay uses exact binary arithmetic and enumeration by Gray flips (the stored sequence indices are not needed as tensor labels). A list of representatives suffices because both the corner and the averaged pairings are equivariant.

The earlier [three-cycle obstruction](https://github.com/eliottcassidy2000/math/blob/fd74c40db460044baa1fb3f0e315548abe2a31d1/research/hadamard-rank-six-probes-no-three-cycle-covariant-pencil.md) kills the other possible prime divisor of a free group order. The [mixed-clock eigensectors](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md) are an independent example of why equal dimensions do not permit merging character types. The [low-span noisy compression](https://github.com/eliottcassidy2000/math/blob/d388205471ba6bef53a05edb15dc04abfe076e07/research/weil-tower-eleven-noisy-probe-low-rank-compression.md) is a separate finite filter on observation banks. This census proves no claim about automorphism tower recurrence.

```js

const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&8)x^=11;}return z;};
const pow=(x,i)=>{let y=x;while(i--)y=mul(y,y);return y;};
const tr=x=>x^pow(x,1)^pow(x,2);
const cm=(x,y)=>{let c=0;for(let i=0;i<3;i++){c|=tr(mul(x,1<<i))<<i;c|=tr(mul(y,1<<i))<<(i+3);}return c;};
const E=[0,1,2,3,4,5,6,7];
const b0=new Uint8Array(6),d0=new Uint8Array(6),p0=new Uint8Array(64);
for(let i=1;i<64;i++)p0[i]=p0[i>>1]^(i&1);
function good(a,b,c,d,e,f,ev,right){
 b0.fill(0);let rank=0,kernel=0;
 for(let i=0;i<6;i++){
  let x=i===0?a:i===1?b:i===2?c:i===3?d:i===4?e:f,h=1<<i;
  while(x){const j=31-Math.clz32(x);if(!b0[j]){b0[j]=x;d0[j]=h;rank++;break;}x^=b0[j];h^=d0[j];}
  if(!x){if(kernel)return false;kernel=h;if(!p0[kernel&ev])return false;}
 }
 if(rank!==5)return false;
 while(right){const j=31-Math.clz32(right);if(!b0[j])return true;right^=b0[j];}
 return false;
}
function parts(s){
 const basis=[];const sg=[1,-1],tg=[-1,1];
 for(let o=0;o<2;o++)for(let u=0;u<2;u++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  if((sg[s]*(1<<i)+tg[u]*(1<<j)-sg[o]+14)%7)continue;
  for(let f=0;f<3;f++){
   const A=new Uint8Array(48);
   for(let x=1;x<8;x++)for(let k=0;k<3;k++)A[6*x+3*u+k]=mul(1<<f,mul(pow(x,i),pow(1<<k,j)))<<(o*3);
   basis.push(A);
  }
 }
 if(basis.length!==15)throw Error(basis.length);
 const C=[],v=new Uint8Array(48);
 for(let k=0;k<1<<15;k++){
   if(k){let i=31-Math.clz32(k&-k),a=basis[i];for(let j=0;j<48;j++)v[j]^=a[j];}
   if(good(...v.subarray(6,12),s===0?cm(1,0):cm(0,1),s===0?1:8))C.push([k,v.slice()]);
 }
 return C;
}
const P=parts(0),Q=parts(1),counts=Array(8).fill(0),win=[];
const masks=E.map(x=>cm(1,x));
for(const [i,Pv] of P)for(const [j,Qv] of Q){
 let z=1;
 for(;z<8;z++){let k=z*6;
   if(!good(Pv[6]^Qv[k],Pv[7]^Qv[k+1],Pv[8]^Qv[k+2],Pv[9]^Qv[k+3],Pv[10]^Qv[k+4],Pv[11]^Qv[k+5],masks[z],1+(z<<3)))break;
   counts[z]++;
 }
 if(z===8)win.push([i,j]);
}
if(P.length!==3920||Q.length!==3920||counts.join()!=="0,2302464,315616,38880,3384,204,0,0"||win.length)throw Error("census");

```
