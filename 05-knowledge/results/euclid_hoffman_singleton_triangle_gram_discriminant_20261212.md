# Discriminant and Gram-index torsion of the three Hoffman–Singleton charts

Let C be the 525 by 1750 unsigned triangle incidence (one row per state in each parity half of 175, and one per physical edge). [Ramanujan's saturation result](https://github.com/eliottcassidy2000/math/commit/098ded0614cc21b0f5c521e443a0639fe8444e33) says that its rank-502 image L is primitive. This does **not** mean L has trivial Euclidean discriminant, nor that the Gram matrix G=CC^T has saturated image. Here are the two finite groups, by elementary divisors.

| Prime | L^*/L | L / im(G) |
|---|---|---|
| 2 | Z/2 + (Z/4)^20 | (Z/2)^85 + (Z/4)^20 + Z/8 + (Z/16)^104 |
| 3 | (Z/3)^22 | (Z/3)^21 |
| 5 | (Z/5)^19 + (Z/25)^2 | (Z/5)^25 + (Z/25)^38 + Z/125 |
| 7 | (Z/7)^2 | (Z/7)^248 |

No other primes occur. The exponent of the discriminant is 2100, which is also the least denominator of the rational orthogonal projector onto the triangle span. The Gram index is 2^544 * 3^21 * 5^104 * 7^248. The free part of the Gram cokernel has rank 23.

## A projector from 50 physical coordinates

Let H be the 50 by 50 physical adjacency, E_- its (-3)-eigenspace, and F the 525 by 50 map with the endpoint indicator in a state row and -5 times the endpoint indicator in a physical edge row. [Euler's null-mode description](https://app.slack.com/archives/C0CR5PHT4LR/p1797068668419639) identifies F(E_-) as 21 of the 23 kernel directions; the other two are chart-constant vectors of total chart value zero.

Every physical vertex occurs in 140 of the 350 matching states, every adjacent vertex pair in 20, every nonadjacent pair in 60, and every vertex in 70 states on each parity side (exact replay below). The state part of F^TF is 80I-40H+60J. The edge part is 25(7I+H) by the ordinary signless edge incidence. Thus F^TF=255I-15H+60J, which is 300 on E_-. Moreover F(E_-) is orthogonal to each chart constant. The projector of the physical eigenspace is (20I-10H+J)/50: it is 1 on the -3 modes and zero on +2 and the all-ones 7 mode.

Let K=ker(C^T) intersect Z^525, and write delta=1 when two row indices belong to the same chart and 0 otherwise. The exact kernel projector P has denominator dividing 105000:
```
105000 P = 7 F(20I-10H+J)F^T + 200(3delta-1).
```
This uses no normalization of a 525-dimensional eigenbasis. The replay independently checks that every column of the numerator is annihilated by C^T.

## Integral readout

For primitive K in a standard integral Euclidean lattice, P(Z^525)=K^*: every integer functional on K extends to the ambient lattice. Consequently the image of the numerator matrix modulo 105000 is K^*/K, by identifying a rational vector modulo the ambient integer lattice. For L, the complementary primitive lattice, the discriminant group is the same: projecting the same ambient integer vectors to L and K identifies the two quotients (the kernel on each side is L+K). This also explains the minimal-denominator statement.

The local reductions below successively remove unit pivots, divide the remaining block by p, and repeat. An entry of Smith valuation s in the numerator modulo p^e contributes a cyclic factor p^(e-s) when s<e. For G itself the valuation s>0 contributes directly p^s to the torsion of the cokernel. All primes and all depths for G are certified by the exact identity
```
G(G-30I)(G-15I)(G-16I)(G-7I)(G-10I)=0.
```
On L over Q, cancel G and isolate the constant term of the remaining polynomial to see that 30*15*16*7*10 annihilates L/im(G). The displayed formula is checked by sparse integer multiplication; it also avoids relying on a floating-point spectrum. The largest absolute intermediate entries are bounded by the product of the corresponding l-infinity operator norms (each factor at most 60), well below 2^53.

As a check, using the multiplicities of the nonzero Gram eigenvalues, its pseudodeterminant is 2^585 * 3^43 * 5^127 * 7^250. Dividing by the discriminant order 2^41 * 3^22 * 5^23 * 7^2 gives the Gram index above; G maps the ambient lattice by first projecting onto L^* and then applying its invertible restriction to L.

## Replay

Induced matching enumeration adapted from [Lagrange's exact switch chart](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d). Output [p, modulus exponent, counts by increasing valuation], first for the projector numerator, then for G:
```
[[2,3,[0,20,1]],[3,1,[22]],[5,4,[0,0,2,19]],[7,1,[2]]]
[[2,7,[292,85,20,1,104,0,0]],[3,3,[481,21,0]],[5,4,[438,25,38,1]],[7,2,[254,248]]]
```
```js

const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a);}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
 for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5);
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];
function walk(P,Q){if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const em=S.map(R=>R.reduce((s,i)=>s|bits[i],0n)),Y=S.map(R=>R.flatMap(i=>E[i]));
const vm=Y.map(R=>R.reduce((s,i)=>s|(1n<<BigInt(i)),0n));
const C=[],par=Array(350).fill(-1),Q=[0];par[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 if(i<j)C.push([i,j,350+I.get(em[i]&em[j])]);
 if(par[j]<0){par[j]=1-par[i];Q.push(j);}
 if(par[i]===par[j])throw Error('parity');
}
if(S.length!==350||C.length!==1750||Q.length!==350)throw Error('chart size');
const M=[...Y,...E],c=M.map((_,i)=>i<350?1:-5),part=[...par,...E.map(()=>2)];
for(let p=0;p<3;p++)for(let i=0;i<50;i++){
 let v=0;for(let j=0;j<M.length;j++)if(part[j]===p&&M[j].includes(i))v+=c[j];
 if(v!==[70,70,-35][p])throw Error('chart sums');
}
for(let i=0;i<50;i++)for(let j=0;j<50;j++){
 let v=0;for(let k=0;k<350;k++)if(Y[k].includes(i)&&Y[k].includes(j))v++;
 if(v!==(i===j?140:H[i].includes(j)?20:60))throw Error('endpoint Gram');
}
const adj=H.map(R=>Array.from({length:50},(_,i)=>+(R.includes(i))));
const PP=M.map((R,i)=>Array.from({length:50},(_,j)=>c[i]*R.reduce((v,k)=>v+20*+(j===k)-10*adj[j][k]+1,0)));
const N=PP.map((R,i)=>M.map((Q,j)=>7*c[j]*Q.reduce((s,k)=>s+R[k],0)+200*(3*+(part[i]===part[j])-1)));
for(const [i,j,k] of C)for(let z=0;z<525;z++)if(N[i][z]+N[j][z]+N[k][z])throw Error('not in kernel');
function profile(p,e,B=N){
 let q=p**e,n=B.length,k=0;const a=B.map(R=>Int32Array.from(R,x=>(x%q+q)%q)),ans=[];
 for(let d=0;d<e;d++){
  let j0=k;
  while(k<n){
   let ri=-1,ci=-1;
   lookup:for(let i=k;i<n;i++)for(let j=k;j<n;j++)if(a[i][j]%p){ri=i;ci=j;break lookup;}
   if(ri<0)break;
   [a[k],a[ri]]=[a[ri],a[k]];
   for(let i=k;i<n;i++) [a[i][k],a[i][ci]]=[a[i][ci],a[i][k]];
   let inv=1;while(inv*a[k][k]%q!==1)inv++;
   for(let i=k+1;i<n;i++)if(a[i][k]){
    let f=a[i][k]*inv%q;a[i][k]=0;
    for(let j=k+1;j<n;j++)a[i][j]=(a[i][j]-f*a[k][j]%q+q)%q;
   }
   k++;
  }
  ans.push(k-j0);
  for(let i=k;i<n;i++)for(let j=k;j<n;j++)a[i][j]/=p;
  q/=p;
 }
 return [p,e,ans];
}
console.log([[2,3],[3,1],[5,4],[7,1]].map(([p,e])=>profile(p,e)));

const G=Array.from({length:525},()=>Array(525).fill(0));
for(const col of C)for(const i of col)for(const j of col)G[i][j]++;
console.log([[2,7],[3,3],[5,4],[7,2]].map(([p,e])=>profile(p,e,G)));

const nbr=G.map(R=>R.flatMap((a,i)=>a?[[i,a]]:[]));
let W=G.map(R=>Float64Array.from(R));
for(const ell of [30,15,16,7,10]){
 W=nbr.map((Z,i)=>{
 const R=Float64Array.from(W[i],x=>-ell*x);
 for(const [j,m] of Z)for(let k=0;k<525;k++)R[k]+=m*W[j][k];
 return R;
 });
}
if(W.some(R=>R.some(Boolean)))throw Error("spectral annihilator");

```
