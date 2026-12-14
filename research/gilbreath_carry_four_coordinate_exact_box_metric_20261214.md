# Exact four-coordinate box costs strengthen the permanent Gilbreath carry floor

**PROVED bound; FINITE-EXACT inputs.** [Heraclitus's two-coordinate fiber rank](https://github.com/eliottcassidy2000/math/blob/c31e17225b3849270c0c5aebfe3af20c3afb115d/research/heraclitus_gilbreath_box_edits_rank_fiber_floor_20261214.md) strengthens the [affine-distance transform](https://github.com/eliottcassidy2000/math/blob/39c134358e2b0b2bac560e297d277491233eb2cd/research/gilbreath_carry_affine_distance_eisenstein_transform_20261214.md) by distinguishing two fibers of equal weight. On a four-coordinate fiber we can retain its entire exact box cost. The gain comes from compatibility of its slices, not from another prime label.

## Local metric and the global bound

An even-line ternary tensor of dimension \(f\) is uniquely determined by its binary subcube. Its minimum box edits equal its ordinary binary tensor rank in \((\mathbb F_2^2)^{\otimes f}\): on the compressed subcube the three two-of-three coordinate indicators are precisely the three nonzero binary vectors, and their products are precisely the boxes. Thus exact local cost \(D_f\) is shortest-path distance from zero in the XOR Cayley graph on \(2^{2^f}\) states with the \(3^f\) nonzero pure tensors as generators. For \(f=4\) the full distance histogram at costs \(0,\ldots,6\) is
\[
1,\ 81,\ 2268,\ 21744,\ 37530,\ 3888,\ 24.
\]
The walk reaches every state since the coordinate basis is among the generators. The toy dimension \(f=2\) is precisely the ordinary binary matrix-rank ledger.

For the mismatch \(E=T+A\), let \(E_y\) be its first-\(f\)-coordinate fiber at high address \(y\). Any global box is present in exactly \(2^{k-f}\) of these fibers and restricts there to a single box. Therefore
\[
\operatorname{BoxRank}(E)\ \ge\
\left\lceil { \sum_y D_f(E_y) \over 2^{k-f}}\right\rceil .
\]
Minimize over a **single common** affine maximum \(A\): the local offsets are \(c-a\cdot y\), not independent choices. For each low slope vector normalized to first coordinate 1, put the three exact local costs into their Eisenstein Fourier coefficient and transform on the high addresses. The coefficient at high normal \(a\) returns the three global sums when combined with their unchanged total. The replay also checks every transformed case directly in dimensions at most seven. Scale \(k\) retains the actual first \(2^k\) transitions between consecutive half-gap parity bits, from the odd-prime tape starting at 3.

| Dyadic address dimension | Two coordinates | Three coordinates | Four coordinates | Min. summed four-coordinate cost |
|---:|---:|---:|---:|---:|
| 12 | 76 | 82 | 94 | 23,858 |
| 13 | 114 | 124 | 140 | 71,658 |
| 14 | 170 | 186 | 211 | 215,287 |
| 15 | 256 | 278 | 316 | 646,511 |
| 16 | 383 | 417 | **474** | 1,940,594 |

The \(k=16\) anchor uses primes through 821,663. Restriction to the fixed low-address slice takes a later maximum to a maximum and a box to a box or zero. Hence the floor **474 is permanent** at every later dyadic depth. This does not assert that 474 edits suffice or that edit cost bounds the wall height.

## Why the stronger local register matters: a hostile gluing test

With one new ternary coordinate, its slices have cores \(U,V,U+V\). Group contributing boxes by which pair of the three slices they meet. The exact cost is
\[
\min_X \left(D_f(X)+D_f(U+X)+D_f(V+X)\right).
\]
This is a common-register constraint, not three independent minima. In the three-bit cores with little-endian subset addressing, take \(U=6,V=24\). Each of \(U,V,U+V\) has cost two, so the rounded slice-sum floor is three. But three edits would require one rank-one contribution of each pair type. A pure \(X\) splitting \(U\) into two pure terms has mask in \(\{2,3,4,5,10,12\}\); one splitting \(V\) has mask in \(\{8,16\}\). The sets are disjoint. Four edits suffice by choosing \(X=0\); all three ordinary two-versus-two flattenings of this four-coordinate core have rank three. Thus the new register distinguishes a concrete incompatibility invisible to each such flattening. This is a codeword control, not a claim that this exact mismatch occurs on the prime tape.

Compare the [marked Pascal graph-rank atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md): the ordinary rank also detects lost overlap there, but here the common-slice test shows where ordinary rank itself loses information. A Gilbreath proof still needs an inequality between the actual signed carries or skipped siblings and the observed height; an unweighted box decomposition gives neither.

## Replay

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
 const dcost=boxMetric(f);let hist=Array(16).fill(0);for(const v of dcost)hist[v]++;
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
  const n=3**(k-f),at=new Uint16Array(n),R=new Int32Array(n),I=new Int32Array(n);let best=Infinity,bestKey=[];
  pack(at,0,n,Uint8Array.from(b.slice(0,2**k)));
  for(let tail=0;tail<2**(f-1);tail++){
   const a0=[1,...Array.from({length:f-1},(_,i)=>1+(tail>>i&1))],m=[0,0,0];let T=0;
   for(let x=0;x<2**f;x++){
    let s=0;for(let j=0;j<f;j++)if(x>>j&1)s+=a0[j];
    for(let c=0;c<3;c++)if(s%3!==c)m[c]|=1<<x;
   }
   for(let i=0;i<n;i++){const x=at[i],u=dcost[x^m[0]],v=dcost[x^m[1]],w=dcost[x^m[2]];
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
        for(let c=0;c<3;c++)brute[c]+=dcost[at[j]^m[(c+3*(k+1)-t)%3]];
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
const results=[2,3,4].map(f=>rankExperiment(f===4?[4,5,6,7,12,13,14,15,16]:[6,7,12,13,14,15,16],f));
const D3=boxMetric(3),D4=boxMetric(4);
const a=6,b=24,core=a+(b<<8);
if([D3[a],D3[b],D3[a^b],D4[core]].join()!=='2,2,2,4')throw Error('gluing obstruction');
const histogram=results[2].hist.slice(0,7).join();
if(histogram!=='1,81,2268,21744,37530,3888,24')throw Error(histogram);
const bounds=results.map(z=>z.rows.map(r=>r[3]).join());
if(bounds.join(';')!=='6,10,76,114,170,256,383;7,10,82,124,186,278,417;2,4,7,12,94,140,211,316,474')throw Error(bounds);
```
