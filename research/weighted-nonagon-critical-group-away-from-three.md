# The weighted nonagon critical group, at every prime except three

Give the 54 switch edges weight t (a positive integer, interpreted as conductance) and every rook edge weight 1 in the [108-state nonagon exchange graph](https://github.com/eliottcassidy2000/math/commit/07cf209aedc2948f792c57adda049ae548216329). Starting from the [weighted Fourier blocks](https://github.com/eliottcassidy2000/math/commit/bec7677a445c8013fe5a8be4b9e8a9f897ef5aeb), this determines the **elementary divisors**, not just the spanning-tree order, for every prime other than 3.

For an odd prime p>3, at most one row below contributes: take the valuation of the indicated factor and use that many digits on each of the listed cyclic summands.

| Factor | Number of equal p-primary summands if divisible by p |
|---|---:|
| t | 11 |
| t+3 | 3 |
| 2t+3 | 8 |
| 23t²+102t+108 | 16 |

At 2 there are two laws. Repeated entries are additive if the exponents coincide.
- For odd t, put k=v₂(t+3). There are ten factors of 2, one of order 2^(k+2), and two of order 2^(k+4).
- For even t, put k=v₂(t). There are 48 factors of 2, nine of order 2^k, and two of order 2^(k+2).

For example t=1 gives ten 2s, one 16 and two 64s, as in the unweighted direct calculation. At t=37048 the quadratic has valuation two at 233, yielding sixteen factors of 233².

## The odd-prime blocks

Over an unramified p-adic extension with a primitive third root, Fourier transformation in the affine point is invertible for p≠3. Elementary divisor valuations are unchanged by that extension. At the trivial character the Laplacian on ordered direction pairs is `(6+t)I−tS−2UUᵀ`, with reversal S and first-direction incidence U. Split off constants and the two sets of zero-sum direction triples (z_{de}=a_d+b_e), here a and b having four entries. This split uses denominators that are powers of two, since the row/column-sum map on the two sets has matrix with diagonal 3 and off-diagonal −1 on the zero-sum spaces. On that six-space the matrix is three copies of
```
[ t   2−t ]
[ −t  t+6 ],
```
with determinant 8t and a unit pivot whenever p divides t. The row-and-column-zero space splits into a two-dimensional symmetric part at eigenvalue 6 and a three-dimensional alternating part at 2(t+3); division by two is allowed here.

For each of the eight nontrivial characters the [weighted 3+1+4+4 blocks](https://github.com/eliottcassidy2000/math/commit/bec7677a445c8013fe5a8be4b9e8a9f897ef5aeb) split integrally at p>3. The constants, cyclic alternating function, and row-plus-column zero-sum subspaces are independent over this ring: their separations use 2 and 3 only. The 3-block determinant is 18t and its lower-right minor 5t+18 is a unit when p divides t. The 1-block is 2t+3. In the 4-block, two 3-minors (up to sign) are t(t−3) and t(7t+15). If the quadratic vanishes modulo p, t is a unit, and the two minors cannot both vanish because 7·3+15=36. Each 4-block therefore gives one cyclic factor carrying the entire quadratic valuation. Finally the three linear roots are pairwise disjoint at p>3, and evaluating the quadratic at 0, −3 and −3/2 gives 108, 9 and 27/4, respectively. This proves the table over all prime powers.

## The binary blocks without division by two

On a nontrivial character, project onto invariants of the cyclic rotation of the three nonkernel directions by dividing by 3. This rank-four block has coordinates for the two directed incidences with the kernel and for the two cyclic orientations among the three directions. It is
```
[ t    −t    0      0  ]
[−t   t+4    1      1  ]
[ 0     1   t+4    1−t ]
[ 0     1   1−t    t+4 ].
```
Its determinant is 18t(2t+3). For odd t this gives one binary digit. For even t it has two unit pivots; if v₂(t)=1 the remaining valuations must both be one. If 4 divides t, the lower-right 3-minor (2t+3)(5t+18) has valuation one, so the remaining valuations are 1 and v₂(t). The complementary eight-space splits into two copies of the same weighted 4-block as above, without dividing by two: on off-diagonal entries of the three directions write (r_i+s_j) with both triples summing to zero. This parametrization is injective modulo 2 (if it vanishes, all r are equal and all s are their negatives, and 3 is a unit), hence gives the full rank-four off-diagonal contribution. The determinant 3(23t²+102t+108) is odd when t is odd. For even t it has valuation exactly two, and its reduction has rank two, giving two factors of 2 per copy.

The trivial binary block still needs a local calculation. At t₀=0 it has rank eight and eight valuation-one pivots. At t₀=−3 it has rank eight, six unit and two valuation-one pivots. The ranks follow from the rational split, and mod 8 checks the pivots. For t=t₀+h use fixed invertible integral row and column changes over the 2-adics putting the center in Smith form. The top 8×8 block A(h) then has inverse with 2A(h)⁻¹ integral for v₂(h)≥2. The off-diagonal blocks are hB and hC, and the lower block is hD. Clear the off-diagonals integrally: the remaining block is
```
h(D − h C A(h)⁻¹ B).
```
For v₂(h)≥6 the bracket is fixed modulo 32. Testing h=64 at each center gives its three finite valuations as (0,2,2) at t₀=0 and (2,4,4) at t₀=−3; all are below five. The fourth elementary divisor is zero because the graph is connected for positive t and the trivial-character sector has exactly one rational kernel. Thus the deep valuations persist after adding v₂(h). For v₂(h)≤5 all claimed nonzero valuations are less than ten, so the exhaustive mod-1024 test in the replay suffices. Combining this trivial block and the eight nontrivial blocks gives the binary law above. No claim is made here at the remaining prime 3, where Fourier is not an integral split.

## Archive connections

- [Square-ring critical groups](https://github.com/eliottcassidy2000/math/commit/97348ec36e0d1c11c669168333f2c587c9e29995) suggested splitting the binary lattice without dividing by two. Here a cyclic order-three projection replaces a sign projection.
- [The three-cube tiling critical group](https://github.com/eliottcassidy2000/math/commit/f787aa932174bc534e17f228731232599e89553b) suggested isolating the rare odd factor in a small block. Here a pair of minors isolates the whole quadratic valuation over every higher digit.
- [Smith-jet barcodes](https://github.com/eliottcassidy2000/math/commit/e108d0011586d7f3c92898547bc273a1c4e38bb6) suggested checking the residual digit scales after fixing the low-order pivots. Here the Schur bracket is constant modulo 32, which certifies the entire higher binary tail.

## Standalone replay

```js
function snf(B,p,e){
 const n=B.length;let m=p**e,r=0;
 const A=B.map(v=>Int32Array.from(v,x=>(x%m+m)%m));
 function inv(a,m){let b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1)throw Error("inv");return (x%m+m)%m;}
 const count=[];
 for(let e0=0;e0<e&&r<n;e0++){
  const init=r;
  for(let k=0;k<n;k++){
   let i=r;while(i<n&&A[i][k]%p===0)i++;
   if(i===n)continue;
   [A[i],A[r]]=[A[r],A[i]];
   const w=A[r],z=inv(w[k],m);
   for(let j=0;j<n;j++)if(w[j])w[j]=(w[j]*z)%m;
   for(let t=r+1;t<n;t++){
    const v=A[t],z=v[k];if(z)for(let j=0;j<n;j++)if(w[j]){
     const u=v[j]-(z*w[j]%m);v[j]=u<0?u+m:u;
    }
   }
   r++;
  }
  if(r>init)count.push([e0,r-init]);m/=p;
  for(let i=r;i<n;i++)for(let j=0;j<n;j++){if(A[i][j]%p)throw Error("elimination");A[i][j]/=p;}
 }
 return [count,r];
}
const pairs=[0,1,2,3].flatMap(d=>[0,1,2,3].filter(e=>e!==d).map(e=>[d,e]));
const B=(t,w=[2,2,2,2])=>pairs.map(([d,e],i)=>pairs.map(([f,g],j)=>(i===j?4+t:0)-(d===g&&e===f?t:0)-(d===f&&e!==g?w[d]:0)));

const nu=(t,p)=>{let k=0;while(t%p===0){t/=p;k++;}return k;};
const seq=(...a)=>a.flat().sort((a,b)=>a-b);
const pos=([v])=>v.flatMap(([k,n])=>k?Array(n).fill(k):[]);
const demand=t=>t%2?[1,1,nu(t+3,2)+2,nu(t+3,2)+4,nu(t+3,2)+4]:
 [...Array(8).fill(1),nu(t,2),nu(t,2)+2,nu(t,2)+2];
for(const r of [0,-3]){
 const z=snf(B(r),2,3);
 if(String(z[0])!==(r===0?"1,8":"0,6,1,2")||z[1]!==8)throw Error("center");
}
let count=0;
for(let t=1;t<1024;t++)if(nu(t%2?t+3:t,2)<=5||[61,64].includes(t)){
 const v=snf(B(t),2,12), c=snf(B(t,[2,-1,-1,-1]),2,12);
 const n=t%2?[1]:[1,1,1,1,1,nu(t,2)];
 if(v[1]!==11||c[1]!==12||String(pos(v))!==String(seq(demand(t)))||String(pos(c))!==String(seq(n)))throw Error("binary");
 count++;
}
function full(t){
 const points=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]), dirs=[[1,0],[0,1],[1,1],[1,2]];
 const A=Array.from({length:108},()=>new Int32Array(108));
 for(let p=0;p<9;p++)for(const [i,[d,e]] of pairs.entries()){
  const r=12*p+i;A[r][r]=4+t;
  A[r][12*p+pairs.findIndex(([f,g])=>f===e&&g===d)]=-t;
  const [x,y]=points[p],[u,v]=dirs[d];
  for(let z=1;z<=2;z++){
   const j=12*(3*((x+z*u)%3)+(y+z*v)%3);
   for(let f=0;f<4;f++)if(f!==d&&f!==e)A[r][j+pairs.findIndex(([a,b])=>a===d&&b===f)]=-1;
  }
 }return A;
}
const Q=t=>23*t*t+102*t+108;
let lift=1;while(Q(lift)%(233*233))lift+=233;
const tests=[[1,5],[1,233],[25,5],[22,5],[11,5],[4,13],[lift,233],[1,2],[2,2],[61,2],[64,2]];
for(const [t,p] of tests){
 let E=[];
 if(p>3)for(const [h,m] of [[t,11],[t+3,3],[2*t+3,8],[Q(t),16]]){const k=nu(h,p);if(k)E.push(...Array(m).fill(k));}
 else if(t%2){const k=nu(t+3,2);E=[...Array(10).fill(1),k+2,k+4,k+4];}
 else {const k=nu(t,2);E=[...Array(48).fill(1),...Array(9).fill(k),k+2,k+2];}
 const z=snf(full(t),p,p===2?12:3);
 if(z[1]!==107||String(pos(z))!==String(seq(E)))throw Error(["whole graph",t,p]);
}
console.log(count,tests.length,lift);

```
