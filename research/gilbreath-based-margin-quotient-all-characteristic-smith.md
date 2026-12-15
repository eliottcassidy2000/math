# The wheel's width 45 is characteristic-free in the proper-margin quotient

The [full-wheel curried rank](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md) and [raw centered Smith calculation](https://github.com/eliottcassidy2000/math/blob/0483a669ef220c9d5f58e07cc803c271f0ec0faa/research/gilbreath-width45-integral-smith-and-marked-sign-contrast.md) can be reconciled integrally. The proper-margin **quotient tensor** has all unit nonzero Smith factors at every nonexceptional cut. At the exceptional cut {5,7,11}|{13,17}, after ignoring the one-dimensional factor 3, its 135×165 flattening has **133 ones, one 2, and one null row**. Therefore the optimal width 45, all 96 optimal orders, and the separated-product lower bound 135 hold over every field. The binary torsion changes a bad cut by one rank but does not touch the optimal width.

## Quotient versus raw lattice

An axis of length m=p−1 is quotiented by constant functions. Its integral coordinates can be chosen as differences from the last entry: D(x)_i=x_i−x_m on i<m. Tensoring these maps kills precisely the sum of proper-margin submodules, over any field or over the integers, because each constant line splits integrally. Thus this is the appropriate reduction at primes dividing centering denominators, where average subtraction is not defined.

In contrast, if one first applies the raw clearing operator mI−J on the full m-axis and then retains the first m−1 entries, the resulting map is
```
                (m I_(m−1)−J_(m−1)) D.
```
The square multiplier has determinant m^(m−2), acting by one on its all-ones line. At a divisor of m it reduces to rank one; elsewhere it is invertible. Multiplying on each side of the {7,11} cut explains why the centered raw ranks are bounded by 1,9,5 at 2,3,5, respectively, and the cited exact centered replay attains these. No such factors survive on that based quotient cut. These are different integral maps, not contradictory answers about the same lattice. The centered lattice's bad primes are 2,3,5, also Ogg primes; this is not an Ogg-prime characterization. The [Petersen reflection-sector obstruction](https://github.com/eliottcassidy2000/math/blob/f1713bac477c7dad13cd60f792d4a5b023b74958/research/gilbreath-wheel-width45-sign-sectors-petersen-control.md) independently shows why matching a dimension or raw prime list does not intertwine the marked actions.

## Smith certificate and optimal orders

Use the arc 1_{[u−5141]_W≥127627} on CRT units. Flatten the based tensor, with axis sizes (1,3,5,9,11,15) in prime order (3,5,7,11,13,17). The 3-axis is one-dimensional; moving it only moves a trivial factor. Masks below put prime 17 on the opposite side and use the six bit positions in the displayed prime order. The trivial split is included as mask 1. For the 15 nonexceptional representatives the row counts are the full rational ranks; for mask 14 the rational rank 134 is already certified in the full-conductor source (its null left vector supplies the upper bound).

The replay prints mask, size of the two sides, selected exact-minor dimension, binary rank, and gcd of the selected exact minors. A gcd one suffices for saturation. Gcd two in a full-row cut combined with full rank mod two also implies saturation. In mask 14 gcd two and binary rank 133 force exactly one Smith invariant 2. The gcd need not be over *all* minors since it upper-bounds their determinantal divisor, and the binary rank supplies the complementary lower implication.

Among the five nontrivial axes, an ordering's width is the maximum of its two end-pair flattening ranks and its one-axis ranks. Below 45 the two end pairs would both need the dimension-three axis, impossible. At 45 they are forced to be {5,9} (dimensions) and either {3,11} or {3,15}. Two choices, two end assignments, two orders per pair, six insertion slots for prime 3 give 96 orders. The largest flattening rank is 135 in every field, so any expression as a sum of completely separated products requires at least 135 terms. This is a lower bound, not an assertion that 135 terms suffice. For an exact integral ordered representation choose saturated prefix lattices; inclusion in the preceding saturated prefix tensored by the next free axis follows over Q and then over Z by primitivity. Writing inclusions in free bases gives the rank-optimal width over Z. Moreover no optimal order uses the exceptional Smith cut, so its based raw prefix images are already primitive.

## Executable certificate

```js
const replay=()=> {
const W=255255, ps=[3,5,7,11,13,17], N=92160, F=65521;
const a=new Int16Array(N);
for(let u=0;u<W;u++){let k=0;for(const p of ps){const r=u%p;if(!r){k=-1;break}k=k*(p-1)+r-1}if(k>=0)a[k]=+((u-5141+W)%W>=127627)}
let step=N;
for(const p of ps){const m=p-1;step/=m;for(let b=0;b<N;b+=m*step)for(let j=0;j<step;j++){const v=a[b+(m-1)*step+j];for(let i=0;i<m;i++)a[b+i*step+j]-=v}}
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
function matrix(mask){
 let R=1,C=1;ps.forEach((p,i)=>{if(mask>>i&1)R*=p-2;else C*=p-2});
 const A=Array.from({length:R},()=>Array(C).fill(0));
 for(let k=0;k<N;k++){let t=k,r=0,c=0,dr=1,dc=1,ok=true;
  for(let i=5;i>=0;i--){const m=ps[i]-1,x=t%m;t=(t-x)/m;if(x>=m-1){ok=false;break}
   if(mask>>i&1){r+=dr*x;dr*=m-1}else{c+=dc*x;dc*=m-1}
  } if(ok)A[r][c]=a[k];
 } return R<=C?A:tr(A)
}
function cols(A,s,P=F){function inv(x){let y=1,k=P-2;while(k){if(k&1)y=y*x%P;x=x*x%P;k>>=1}return y}
 let c=A[0].length,l=A.map(r=>r.map(x=>(x%P+P)%P)),o=Array.from({length:c},(_,j)=>j);
 for(let i=c-1;i>0;i--){s=(s*1664525+1013904223)>>>0;let j=s%(i+1);[o[i],o[j]]=[o[j],o[i]]}
 let a=[],r=0;for(let j of o){let i=r;while(i<l.length&&!l[i][j])i++;if(i===l.length)continue;
  [l[i],l[r]]=[l[r],l[i]];let u=inv(l[r][j]);
  for(i=r+1;i<l.length;i++)if(l[i][j]){let w=l[i][j]*u%P;for(let k=0;k<c;k++)l[i][k]=(l[i][k]-w*l[r][k]%P+P)%P}
  a.push(j);if(++r===l.length)break;
 }return a
}
function det(D){let n=D.length,p=1n;for(let k=0;k<n-1;k++){let j=k;
 while(j<n&&!D[j][k])j++;if(j===n)return 0n;[D[j],D[k]]=[D[k],D[j]];
 const v=D[k][k];for(let i=k+1;i<n;i++)for(let h=k+1;h<n;h++)D[i][h]=(v*D[i][h]-D[i][k]*D[k][h])/p;p=v;
 }return D[n-1][n-1]}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
const masks=[1,2,4,8,16,30,6,10,18,28,12,20,26,24,22,14];
const out=[];
for(const mask of masks){
 let A=matrix(mask), rows=A.length, binary=cols(A,1,2).length,
 target=mask===14?2n:1n, g=0n;
 if(mask===14){const j=cols(tr(A),1);A=j.map(i=>A[i]);if(j.length!==134)throw Error("bad selected rank");}
 for(let s=1;s<=8;s++){let j=cols(A,s);if(j.length!==A.length)throw Error("short");g=gcd(g,det(A.map(r=>j.map(k=>BigInt(r[k])))));if(g===target)break;}
 out.push([mask,rows,A[0].length,A.length,binary,String(g)]);
} return out;
};
console.log(replay());
```
Exact output, retaining the nontrivial gcds:
```
1 1 22275 1 1 1
2 3 7425 3 3 1
4 5 4455 5 5 2
8 9 2475 9 9 1
16 11 2025 11 11 1
30 15 1485 15 15 1
6 15 1485 15 15 1
10 27 825 27 27 1
18 33 675 33 33 1
28 45 495 45 45 1
12 45 495 45 45 1
20 55 405 55 55 1
26 75 297 75 75 2
24 99 225 99 99 1
22 135 165 135 135 1
14 135 165 134 133 2
```

Archive triangles: [the dyadic Smith transition](https://github.com/eliottcassidy2000/math/commit/4da992b5686131aa4a1d7244b0f06dda2679c167) likewise keeps lattice reduction distinct from named rational comparison; [the 45-edge Baer carrier](https://github.com/eliottcassidy2000/math/commit/ee1a6fd333995aaef8549d557e786a814d116545) supplies the actual Petersen-side identification and its orientation failure; [the all-odd-adic Gram tariff](https://github.com/eliottcassidy2000/math/commit/514285354e3a1799a0263b5833a766f01ebb2930) is a separate example where rational dimension alone is insufficient. None of these finite rank computations supplies a consecutive-prime estimate.
