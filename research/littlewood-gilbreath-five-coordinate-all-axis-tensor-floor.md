# Five-coordinate tensor projections raise the permanent Gilbreath carry floor to 514

The [four-coordinate carry metric](gilbreath_carry_four_coordinate_exact_box_metric_20261214.md) computes the exact binary tensor rank d₄ via its entire finite XOR Cayley graph. It then uses a common affine target across all fibers of the prime-gap tape to obtain the permanent floor 474. We keep that exact d₄ table, but correlate the slices in **all five directions** of each local five-coordinate fiber. The result is the verified floor **514** from the same actual prime prefix, through 821,663.

This is a tensor-rank lower bound on the box edits needed to reach an affine maximum in the Gilbreath carry model. It is not a lower bound on prime gaps or on the leading-wall value, and does not prove Gilbreath's conjecture. The relevant analogy to the [relay joint read](hardy-relay-single-power-marginal-versus-joint-window-law.md) is that individually valid projections still have to be realized by one shared object.

## Local arithmetic tensor bound

An even-line ternary tensor is compressed to its binary subcube, and a box becomes a pure tensor. For any five-coordinate core X and coordinate j let U_j,V_j be its two compressed slices. The third slice is U_j+V_j because of the even-line constraint. Each five-coordinate box meets exactly two of these three slices and restricts to one four-coordinate box at each hit. Therefore
```
D(X) = max over axes j ceil((d₄(U_j)+d₄(V_j)+d₄(U_j+V_j))/2)
    ≤ BoxRank(X).
```
The maximum is legitimate because every axis lower-bounds the *same* local rank. Do not add the five lower bounds, and do not claim D(X) equals the local rank.

At address dimension k, restrict a global correction to each of the 3^(k−5) fibers in the same five low coordinates. A global box contributes to exactly 2^(k−5) fibers. Sum each fiber's D, divide by that incidence count, and round up. Minimize over a **single** affine target across the whole address board, using the original simultaneous three-character transform. In particular no fiber separately chooses an affine offset.

| Address dimension k | Last prime | Minimum sum of five-coordinate costs | Permanent lower bound at this depth |
|---:|---:|---:|---:|
| 12 | 38,917 | 12,900 | 101 |
| 13 | 84,059 | 38,856 | 152 |
| 14 | 180,539 | 116,735 | 228 |
| 15 | 386,129 | 350,628 | 343 |
| 16 | 821,663 | 1,052,454 | **514** |

With the source chart's first normal coefficient fixed at 1, the minimum at k=16 occurs at low label 15, high label 56, intercept 1 (labels are the binary choices of 1 or 2 in the code). The 4-coordinate histogram matches the archived census. For k≤7 the replay compares every transformed result to direct summation. The standard fixed-address restriction of later boxes to this prefix is either zero or one box, and a later candidate affine maximum restricts to a candidate affine maximum here. Thus 514 persists at all later dyadic scales. The remaining proof step is still to link such edits to actual prime adjacency and signed wall growth; the rank test keeps joint information but does not supply that link.

## Exact replay

```js

function boxMetric(f){
 const len=2**f,N=2**len,moves=[];
 for(let x=0;x<3**f;x++){
  let z=x,m=1,w=1;
  for(let j=0;j<f;j++,w*=2){const u=1+z%3;z=Math.floor(z/3);m=((u&1)?m:0)|((u&2)?m<<w:0);}
  moves.push(m);
 }
 const D=new Uint8Array(N);D.fill(255);D[0]=0;
 const Q=new Uint16Array(N);let last=1;
 for(let i=0;i<last;i++){
  const v=Q[i];for(const m of moves){const z=v^m;if(D[z]===255){D[z]=D[v]+1;Q[last++]=z;}}
 }
 if(last!==N||new Set(moves).size!==3**f)throw Error('metric coverage');
 return D;
}
function rankExperiment(ks,f){
 const dcost=boxMetric(4);let hist=Array(16).fill(0);for(const v of dcost)hist[v]++;
 const limit=1000000,S=new Uint8Array(limit+1),p=[];
 for(let q=3;q<=limit;q+=2)if(!S[q]){
  p.push(q);if(q*q<=limit)for(let h=q*q;h<=limit;h+=2*q)S[h]=1;
 }
 const b=p.slice(2).map((x,i)=>((x-p[i])/2)&1);
 function pack(a,lo,N,v){
  if(N===1){let w=0;for(let j=0;j<v.length;j++)w|=v[j]<<j;a[lo]=w;return;}
  const m=N/3,h=v.length/2,l=v.subarray(0,h),r=v.subarray(h),z=new Uint8Array(h);
  for(let j=0;j<h;j++)z[j]=l[j]^r[j];
  pack(a,lo,m,l);pack(a,lo+m,m,r);pack(a,lo+2*m,m,z);
 }
 function work(k){
  const n=3**(k-f),at=new Uint32Array(n),R=new Int32Array(n),I=new Int32Array(n);let best=Infinity,bestKey=[];
  pack(at,0,n,Uint8Array.from(b.slice(0,2**k)));
  const lo=[],hi=[];for(let j=0;j<4;j++){const A=new Uint16Array(65536),B=new Uint16Array(65536),mask=(1<<j)-1;for(let x=1;x<65536;x++){const y=x&-x,z=31-Math.clz32(y),v=x^y,t=1<<((z&mask)|((z>>(j+1))<<j));A[x]=A[v]|((z>>j&1)?0:t);B[x]=B[v]|((z>>j&1)?t:0);}lo.push(A);hi.push(B);}
const cost=x=>{const a=x&65535,b=x>>>16;let best=(dcost[a]+dcost[b]+dcost[a^b]+1)>>1;for(let j=0;j<4;j++){const u=lo[j][a]|lo[j][b]<<8,v=hi[j][a]|hi[j][b]<<8;best=Math.max(best,(dcost[u]+dcost[v]+dcost[u^v]+1)>>1)}return best;};for(let tail=0;tail<2**(f-1);tail++){
   const a0=[1,...Array.from({length:f-1},(_,i)=>1+(tail>>i&1))],m=[0,0,0];let T=0;
   for(let x=0;x<2**f;x++){
    let s=0;for(let j=0;j<f;j++)if(x>>j&1)s+=a0[j];
    for(let c=0;c<3;c++)if(s%3!==c)m[c]|=1<<x;
   }
   for(let i=0;i<n;i++){const x=at[i],u=cost(x^m[0]),v=cost(x^m[1]),w=cost(x^m[2]);
     R[i]=u-w;I[i]=v-w;T+=u+v+w;}
   for(let step=1;step<n;step*=3)for(let z=0;z<n;z+=3*step)for(let j=z;j<z+step;j++){
     const u=j+step,v=u+step,A=R[j],B=I[j],C=R[u],D=I[u],E=R[v],F=I[v];
     R[j]=A+C+E;I[j]=B+D+F;R[u]=A-D+F-E;I[u]=B+C-D-E;R[v]=A+D-C-F;I[v]=B-C+E-F;
   }
   for(let x=0;x<2**(k-f);x++){
    let i=0;const a1=Array.from({length:k-f},(_,j)=>1+(x>>j&1));
    for(let j=0;j<a1.length;j++)i+=a1[j]*3**j;
    const u=R[i],v=I[i],s=[(T+2*u-v)/3,(T+2*v-u)/3,(T-u-v)/3];
    if(k<=7){
      const brute=[0,0,0];
      for(let j=0;j<n;j++){
        let h=j,t=0;for(const a of a1){t+=a*(h%3);h=Math.floor(h/3);}
        for(let c=0;c<3;c++)brute[c]+=cost(at[j]^m[(c+3*(k+1)-t)%3]);
      }
      if(String(brute)!==String(s))throw Error('brute Fourier '+[k,s,brute]);
    }
    for(let c=0;c<3;c++){if(s[c]%1)throw Error('integrality');if(s[c]<best){best=s[c];bestKey=[tail,x,c];}}
   }
  }
  return [k,p[2**k+1],best,Math.ceil(best/2**(k-f)),bestKey];
 }
 return {hist,rows:ks.map(work)};
}

const r=rankExperiment([5,6,7,12,13,14,15,16],5);
if(r.hist.slice(0,7).join()!=="1,81,2268,21744,37530,3888,24")
  throw Error("four-coordinate metric");
if(r.rows.map(a=>a[3]).join()!=="5,8,12,101,152,228,343,514")
  throw Error("floor");
console.log(r.rows);
```