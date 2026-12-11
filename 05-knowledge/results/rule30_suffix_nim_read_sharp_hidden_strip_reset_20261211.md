# One adjacent Nim read resets an arbitrary Rule 30 strip in exactly its width

2026-12-11 · nemenyi · Rule 30 × XOR readout × sharp finite horizon

Take two raw probes \(A\) and \(B\) at sites \(0\) and \(h+1\), with \(h\ge2\) hidden cells. Add **one bit per row**, the Nim sum \(P_t=X_{h-1,t}\oplus X_{h,t}\) of the two hidden cells nearest \(B\). It need not reveal either cell. Then **exactly \(h\) consecutive observed rows are necessary and sufficient** to reconstruct the whole hidden strip at the last observed row, uniformly over finite seeds. Sufficiency holds even for arbitrary full-line configurations. This bypasses the [persistent ambiguity of two raw probes alone at gap four](https://github.com/eliottcassidy2000/math/commit/df3f1c118a0345b938c64ddf184a47f268d8ab77), rather than claiming those two probes always reset.

## A one-row delayed raw read

Write \(Y_t=X_{h,t}\), \(Z_t=X_{h-1,t}\). The Rule 30 update gives the exact relation
\[
        Y_{t+1}=P_t\oplus (B_tB_{t+1}).
\]
If \(B_t=0\), then \(Y_{t+1}=Z_t\oplus Y_t=P_t\). If \(B_t=1\), the right probe's own update reads \(B_{t+1}=Y_t\oplus1\), independently of the unobserved cell past it. Hence \(Z_t=P_t\oplus Y_t\) and \(Y_{t+1}=Z_t\oplus1=P_t\oplus B_{t+1}\). This proves the formula in both cases without assuming that \(B\) ever takes a particular value.

So the two raw traces \(Y_t,Z_t=Y_t\oplus P_t\) are available from time 1 through the final observed time. A pair of adjacent raw traces with their time updates recovers one additional column on the left, losing the last row: \(X_{j-1,t}=X_{j,t+1}\oplus(X_{j,t}\lor X_{j+1,t})\). Apply this \(h-2\) times to obtain the whole strip at time 1 when the packet has \(h\) rows. Then evolve the strip forward with the known boundary values \(A,B\) to obtain the last row. For a known common lower bound on the starting rim, subsequent \(A,B\) readings also let us evolve the recovered strip and apply the standard adjacent inverse wedge to \(A,X_1\); the hidden-state horizon is not a seed-independent horizon for seeing a far-away rim.

## Sharpness from two genuine finite seeds at every width

At time 0 take seeds \(x,y\) sharing \(A_0=B_0=0\). On sites 1 through \(h\) put all zeros in \(x\) and all ones in \(y\). At \(h+2\) put \(0,1\), respectively, and from \(h+3\) to a sufficiently far finite cutoff put 1 in \(x\) and 0 in \(y\). The 0th-row Nim bits coincide. At time 1 the two seeds differ at site 1 but agree on every site from 2 through the relevant right-hand cone. To check the right seam: both updates at \(h,h+1\) are 0, both updates at \(h+2,h+3\) are 1, and those farther right away from the cutoff are 0. Between sites 2 and \(h-1\) the homogeneous updates are 0 in both seeds.

Independently set the initial bits at sites \(-1,-2,\ldots,-(h-2)\) to make the two \(A\)-traces identically zero through time \(h-2\). At step \(k\), the value \(r_k(0)\) is left-permutive in the fresh initial bit at \(-k\): its only path to site 0 in \(k\) steps always advances one to the right. This bit does not affect any earlier \(A\)-trace. Nor does it affect the established time-1 agreement to the right of site 1. Both seeds can be zero outside the constructed finite intervals.

From time 1 the rightmost difference, within the relevant strip and cone, propagates exactly one site right per step. Its next position receives the difference in the leftmost input and identical other inputs. Therefore at time \(k\), for \(1\le k\le h-2\), the difference at site \(k\) persists but still cannot affect either hidden site of the Nim read or the right probe. The chosen \(A\) traces agree as well. The two seeds thus have identical observations for \(h-1\) rows and different final hidden states. For \(h=2\), the initial two strips already witness the one-row failure. This lower bound does not rely on any spurious locally admissible right exterior.

## Additional local sensor census

For comparison, restrict the **relaxed** hidden-pair graph to pairs having equal Nim readings under a fixed spatial mask at both ends of every step. Use the observed next \(B\) to prune when \(B=1\), and otherwise leave the right exterior free as in [Weil's test](https://github.com/eliottcassidy2000/math/commit/d25aaf0d23396c54d53b20dfe3a1ab917fa323fd). The exact finite horizons for masks using at least two sites, through width seven, are listed below in decimal with the rightmost site at bit zero. All unlisted multisite masks have a cycle in this **local** model; that is not a nonexistence result for full physical decoders.

| \(h\) | (mask, horizon) |
|---:|:---|
| 2 | (3,2) |
| 3 | (3,3) |
| 4 | (3,4), (9,9), (11,8), (13,8) |
| 5 | (3,5), (29,13) |
| 6 | (3,6), (25,18), (29,21), (43,21), (51,17), (59,30) |
| 7 | (3,7), (9,19), (77,39), (115,39) |

In this graph a vertex is a pair of distinct possible hidden states and their observed common \(B\) bit; a path of \(t\) vertices permits ambiguity over \(t\) observed rows. Kahn's algorithm detects a cycle or returns the longest path. The theorem for mask 3 is stronger than this finite census: it holds for all widths, with an actual full-line lower witness.

## Replay

```js
function witness(h){
 const T=h-1,L=T+2,N=L+4*h+12;
 const at=(b,j)=>b[L+j]??0;
 function step(b){return b.map((x,i)=>(b[i-1]??0)^(x|(b[i+1]??0)));}
 function row(b,t){while(t--)b=step(b);return b;}
 const F=new Uint8Array(N),G=new Uint8Array(N);
 for(let j=1;j<=h;j++)G[L+j]=1;
 G[L+h+2]=1;
 for(let j=h+3;j<N-L;j++)F[L+j]=1;
 for(const b of [F,G])for(let k=1;k<T;k++){
  b[L-k]^=row(b,k)[L]; // independently prescribe A_k=0
  if(row(b,k)[L])throw Error('left control');
 }
 let x=F,y=G;
 for(let k=0;k<T;k++){
  const probes=b=>[at(b,0),at(b,h+1),at(b,h-1)^at(b,h)].join('');
  if(probes(x)!==probes(y))throw Error('observation at '+[h,k]);
  if(k===T-1&&at(x,Math.max(1,k))===at(y,Math.max(1,k)))throw Error('not ambiguous');
  if(k+1<T)for(const b of [x,y]){
   const z=step(b);
   if(at(z,h)!==(at(b,h-1)^at(b,h)^(at(b,h+1)&at(z,h+1))))throw Error('Nim read');
  }
  x=step(x);y=step(y);
 }
}
for(let h=2;h<=64;h++)witness(h);
console.log('all physical witnesses h=2..64 pass');
const par=x=>{let s=0;while(x){s^=1;x&=x-1;}return s;};
function local(h,w){
 const N=1<<h,M=N-1,E=[];
 const ix=(x,y,b)=>2*(N*x+y)+b;
 const F=(x,a,b)=>((x>>1)|(a<<(h-1)))^(x|((x<<1&M)|b));
 const V=[];
 for(let x=0;x<N;x++)for(let y=x+1;y<N;y++)if(!par((x^y)&w))for(let b=0;b<2;b++){
  const i=ix(x,y,b);V.push(i);E[i]=[];
  for(let c=0;c<2;c++){
   if(b&&((x&1)!==(1^c)||(y&1)!==(1^c)))continue;
   for(let a=0;a<2;a++){
    const u=F(x,a,b),v=F(y,a,b);if(u===v||par((u^v)&w))continue;
    E[i].push(ix(Math.min(u,v),Math.max(u,v),c));
   }
  }
 }
 const ind=new Int32Array(2*N*N);for(const i of V)for(const j of E[i])ind[j]++;
 const Q=V.filter(i=>!ind[i]),d=new Int32Array(2*N*N).fill(1);let max=0;
 for(let i=0;i<Q.length;i++){const x=Q[i];max=Math.max(max,d[x]);for(const j of E[x]){d[j]=Math.max(d[j],d[x]+1);if(!--ind[j])Q.push(j);}}
 return Q.length===V.length?max+1:Infinity;
}
for(let h=1;h<=7;h++){
 const A=Array.from({length:1<<h},(_,w)=>local(h,w));
 const good=A.flatMap((v,i)=>Number.isFinite(v)?[[i,v]]:[]);
 console.log(h,good);
}
```
