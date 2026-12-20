# The folded center-blind ballot roof is jointly sharp

[Euclid's folded roof](https://github.com/eliottcassidy2000/math/blob/6a043403fcc5dd08d15d20e50e351db4821ce9db/research/euclid-gilbreath-center-blind-ballot-bounds.md) works from the first folded row b of a raw nonnegative tape of length 2m+1. It uses E_j=|b_j−b_(2m−1−j)| for j<m−1 and E_(m−1)=|a_(m−1)−a_(m+1)|. The weights are binom(2m−2,j)−binom(2m−2,j−1). These are distinct measurements from [Hadamard's sharp raw-entry roof](https://github.com/eliottcassidy2000/math/blob/71ff3dbd4c555b07562807f7aa2bb67ec7d08629/research/hadamard-gilbreath-all-depth-sharp-reflection-roof.md), which uses raw mismatches at both ends of every folded cell.

[Lagrange independently proved simultaneous sharpness](https://github.com/eliottcassidy2000/math/blob/8db74af3d1d186b4fabd4cc359160dec0285286d/research/lagrange-gilbreath-center-blind-ballot-weights-simultaneously-sharp.md); the prime-window census below gives a separate application.

## Sharpness for every folded mismatch vector

Choose a symmetric baseline for b of descending geometric entries on its left half, reflected on its right. Choose the common scale and geometric ratio much larger than 2^(2m) times the largest prescribed mismatch. Add (−1)^j E_j to the left entries and leave the right unchanged. In every strict left comparison the leftmost geometric entry dominates: its input cone does not include its reflected copy, and every other entry in either compared cone is smaller by at least the geometric ratio. More explicitly, an endpoint input alone gives its own value at the cone output, and all other perturbations have absolute effects bounded by their binomial-weighted sum (by repeated reverse triangle inequality). The comparison producing the mirror cell has the opposite unreflected orientation. Consequently the signed mirror differences update exactly by u_j−u_(j+1), with zero at the center when there is a center cell. The alternating mismatch signs persist, so every ballot addition attains equality, not just one chosen weight.

Realize b as a first folded row by setting the raw center to zero and integrating b outwards independently on both sides. Both neighbors are nonnegative, and their difference in absolute value is precisely |b_(m−1)−b_m|, so the center-independent input E_(m−1) is attained too. This constructs nonnegative integer raw tapes for all prescribed integer E at once. For instance at depth 8 the vector (1,2,3,4) attains 58.

## An exact prime window through 59

The consecutive-prime window from 7 to 59 has normalized half-gaps

    2,1,2,1,2,3,1,3,2,1,2,3,3.

Replace the central 1 by any nonnegative integer. All folded reflection inputs vanish except the outside pair, where the difference is one. The folded roof is therefore 1; parity is always odd, because index 6 is not a submask of 12. Thus the depth-12 apex is exactly 1 without reading the center; the raw mismatch roof is 21. In a sieve through 200,000 this is the only depth-12 window where the folded roof certifies at most 1 but the raw roof does not. The finite scan finds no such window at even depths 14 through 64. This is an ordered local certificate, not a bound at the prime-2 wall.

```js
const abs=x=>x<0n?-x:x;
const bin=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function witness(E){
 const m=E.length,N=2*m,M=E.reduce((a,b)=>a>b?a:b,0n),R=1n<<BigInt(N+2),K=R*(M+1n),B=[];
 for(let j=0;j<m;j++)B[j]=B[N-1-j]=K*R**BigInt(m-1-j);
 for(let j=0;j<m;j++)B[j]+=j%2?-E[j]:E[j];
 const a=Array(N+1).fill(0n);
 for(let j=m-1;j>=0;j--)a[j]=a[j+1]+B[j];
 for(let j=m;j<N;j++)a[j+1]=a[j]+B[j];
 let b=a.slice();for(let t=N;t;t--)b=b.slice(1).map((x,i)=>abs(x-b[i]));
 const s=E.reduce((z,e,j)=>z+e*(bin(N-2,j)-bin(N-2,j-1)),0n);
 if(b[0]!==s)throw Error("sharpness");
 return s;
}
for(let m=1;m<=16;m++)for(let w=0;w<129;w++)witness(Array.from({length:m},(_,i)=>BigInt((w*w+19*(i+1)*w+373*i*i)%149)));
if(witness([1n,2n,3n,4n])!==58n)throw Error("depth eight");

```

```js
const N=200000,F=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!F[i]){if(i>2)p.push(i);for(let j=i*i;j<=N;j+=i)F[j]=1;}
const h=p.slice(1).map((x,i)=>(x-p[i])/2),bin=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n+1-i)/BigInt(i);return x;};
// Only values up to 21 are needed for the named depth-12 witness; saturation preserves every <=1 test.
const cap=t=>Number(t>1000000n?1000000n:t);
const data=[];
for(let m=2;m<=32;m++){
 const E=Array.from({length:m},(_,j)=>cap(bin(2*m-2,j)-bin(2*m-2,j-1))), D=Array.from({length:m},(_,j)=>cap(bin(2*m-2,j)-bin(2*m-2,j-2)));
 let n0=0,n1=0,w=null;
 for(let i=0;i+2*m<h.length;i++){
  let v=0,u=0;
  for(let j=0;j<m;j++){
   u+=D[j]*Math.abs(h[i+j]-h[i+2*m-j]);
   const e=j===m-1?Math.abs(h[i+m-1]-h[i+m+1]):Math.abs(Math.abs(h[i+j]-h[i+j+1])-Math.abs(h[i+2*m-j]-h[i+2*m-j-1]));
   v+=E[j]*e;if(v>1)break;
  }
  if(v<=1&&u>1){if(v===0)n0++;else{n1++;let k=0;for(let j=0;j<=2*m;j++)if((j&(2*m))===j)k^=h[i+j]&1;if(k===1&&!w)w=[p[i],p[i+2*m+1],h.slice(i,i+2*m+1),u];}}
 }
 if(n0||n1)data.push([2*m,n0,n1,w]);
}
if(JSON.stringify(data.map(q=>q.slice(0,3)))!==JSON.stringify([[4,83,521],[6,14,48],[8,5,2],[10,2,3],[12,0,1]]))throw Error("census");
if(data.at(-1)[3].join()!=="7,59,2,1,2,1,2,3,1,3,2,1,2,3,3,21")throw Error("prime seam");
```
