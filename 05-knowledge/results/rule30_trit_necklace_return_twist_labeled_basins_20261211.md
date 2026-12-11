# Return twists separate necklace basins from labeled trit basins

The [weighted rotation quotient](https://github.com/eliottcassidy2000/math/commit/0ac92a33d32afe91bbae0cca8bde3a59aa40dae2) keeps the exact mass of a labeled phase. One more datum, the return rotation, separates *which labeled temporal cycle* receives that mass. At width 16 the dominant quotient basin of 37,101,840 states splits into **16 temporal cycles of period 325**, each with basin 2,318,865. The quotient's second-largest basin instead gives **one period-2032 cycle** of size 5,236,112, the largest individual labeled basin. The stabilized phase maximum remains the earlier 15,518. Thus largest basin, largest quotient basin, and largest phase are genuinely different statistics.

## Lift formula

On a quotient cycle of length p, each necklace has the same spatial period q. Pick any labeled word x on its first necklace and let S be the one-slot rotation; calculate T^p x=S^k x for k taken modulo q. The equivariance T S=S T means that the return acts on the fiber as addition by k modulo q. It follows that
```text
g = gcd(q,k) labeled cycles, each of period p q/g.
```
The return rotation does not depend on the chosen labeled representative or starting quotient phase. In computing it one must iterate the actual labeled word until the quotient returns; iterating a canonical rotation at each step loses the mark unless the omitted rotations are accumulated.

Rotation permutes the g labeled cycles transitively and maps their entire basins bijectively. The total weighted quotient basin therefore splits equally among them. In particular for k=0 the labeled periods do **not** multiply by the orbit size; all q possible lifts recur separately.

The same proof works for a finite group G. With stabilizer H of x, equivariance and equal orbit sizes on the quotient cycle imply that the return T^p x=a x with a in the normalizer of H. On the orbit G/H the return is right multiplication by aH; its orbits have the common length ord(aH) in N_G(H)/H. The number of lifts is [G:H]/ord(aH). Left G action permutes them transitively and supplies equal basin masses. For a cyclic group this recovers the greatest-common-divisor formula.

## Width 16, full labeled cycle inventory

All listed shifts use one left rotation of the printed trit word.

| Quotient period | Spatial period | Shift | Labeled cycles | Temporal period | Basin per cycle |
|---:|---:|---:|---:|---:|---:|
| 325 | 16 | 0 | 16 | 325 | 2,318,865 |
| 127 | 16 | 13 | 1 | 2,032 | 5,236,112 |
| 27 | 16 | 10 | 2 | 216 | 240,192 |
| 7 | 4 | 0 | 4 | 7 | 37,114 |
| 10 | 8 | 1 | 1 | 80 | 29,984 |
| 6 | 16 | 1 | 1 | 96 | 25,712 |
| 11 | 16 | 2 | 2 | 88 | 10,688 |
| 2 | 1 | 0 | 1 | 2 | 2,728 |
| 1 | 8 | 2 | 2 | 4 | 64 |
| 1 | 1 | 0 | 1 | 1 | 1 |

The lifted census accounts for 8,055 recurrent states. The same read on width 15 gives shift 7 over 143 quotient steps for the 2,145-cycle, but shift zero over the 64-step quotient cycle, which splits into 15 labeled cycles of basin 135,028 each. The [small-period atlas](https://github.com/eliottcassidy2000/math/commit/54159c82822df2193c8b84e5d6cb8923d1700383) independently predicts the small labeled periods in the table without knowing basin sizes. The archival [Burnside marks](https://github.com/eliottcassidy2000/math/commit/6ad7c3276a6e6541d99d49aec485c24826e386ee) is the useful crossover: keep the symmetry of the return, not only the invariant counts.

## Replay

The necklace constructor and weighted phase peeling are adapted from [Hadamard's quotient replay](https://github.com/eliottcassidy2000/math/commit/c189a83586741861e5d99c4a5ee378641678698e). The additional marked iterate reads the twist, and an independent direct labeled peeling computation checks the full cycle/basin list at width nine. Width 16 takes only its 2,690,844 necklace states.

```js
function necklace(n){
 const P=Array.from({length:n},(_,i)=>3**i),C=[],r=[],A=new Int8Array(n+1),idx=new Map();
 function gen(t,p){
  if(t>n){if(n%p===0){let x=0;for(let i=1;i<=n;i++)x=3*x+A[i];idx.set(x,C.length);C.push(x);r.push(p);}return;}
  A[t]=A[t-p];gen(t+1,p);
  for(let j=A[t-p]+1;j<3;j++){A[t]=j;gen(t+1,t);}
 }
 gen(1,1);
 const N=C.length,F=new Int32Array(N),D=new Int32Array(N),W=Uint32Array.from(r),Q=new Int32Array(N);
 const forward=b=>{let z=0,x=b,t=x%3;const a=t===2;for(let i=0;i<n;i++){
   x=Math.floor(x/3);const q=i===n-1?a:x%3===2;z+=((t!==0)^q?2:+(t===2))*P[i];t=x%3;
 }return z;};
 const rot=v=>3*(v%P[n-1])+Math.floor(v/P[n-1]);
 for(let i=0;i<N;i++){
   let y=forward(C[i]),b=y,z=rot(y);
   while(z!==y){b=Math.min(b,z);z=rot(z);}
   const j=idx.get(b);if(j===undefined||r[i]%r[j])throw Error('quotient edge');
   F[i]=j;D[j]++;
 }
 let L=0;for(let i=0;i<N;i++)if(!D[i])Q[L++]=i;
 let dep=0;
 const H=new Uint32Array(N); // longest feeder depth
 for(let k=0;k<L;k++){const i=Q[k],j=F[i];H[j]=Math.max(H[j],H[i]+1); if(--D[j]===0)Q[L++]=j;}
 // After reaching a cycle, backshift by the distance to keep one fixed clock frame.
 const rep=new Int32Array(N),prev=new Int32Array(N);
 const cycles=[];
 for(let i=0;i<N;i++)if(D[i]&&!rep[i]){
  let j=i,l=0;do{const nxt=F[j];prev[nxt]=j;rep[j]=j+1;dep=Math.max(dep,H[j]);l++;j=nxt;}while(j!==i);
  cycles.push([i,l]);
 }
 for(let k=L-1;k>=0;k--){const i=Q[k],j=prev[rep[F[i]]-1];rep[i]=j+1;W[j]+=r[i];}
 let M=0, label, mass=0,survivors=0,rows=[];
 for(const [i,l] of cycles){
  let j=i,k=0,sum=0,min=Infinity,max=0,word,types=new Set();
  do{if(W[j]%r[j])throw Error('orbit mass');const z=W[j]/r[j];sum+=W[j];k++;survivors+=r[j];
   min=Math.min(min,z);types.add(z);if(z>max){max=z;word=C[j].toString(3).padStart(n,'0');}
   j=F[j];
  }while(j!==i);
  if(k!==l)throw Error('cycle length');
  mass+=sum;if(max>M){M=max;label=word;}
  let x=C[i];for(let a=0;a<l;a++)x=forward(x);let k0=0,y=C[i];while(y!==x&&k0<r[i]){k0++;y=rot(y);}if(y!==x)throw Error("twist");const gg=(a,b)=>b?gg(b,a%b):a;const g=gg(k0,r[i]);
   rows.push({quotient:l,orbitSize:r[i],sum,min,max,distinct:types.size,word,twist:k0,lifts:g,temporal:l*r[i]/g});
 }
 if(mass!==3**n)throw Error('mass');
 return {n,N,dep,survivors,M,label,rows:rows.sort((a,b)=>b.sum-a.sum)};
}

const sort=x=>x.sort((a,b)=>a[0]-b[0]||a[1]-b[1]).map(a=>a.join(":")).join(",");
function raw(n){
 const N=3**n,P=Array.from({length:n},(_,i)=>3**i),f=new Int32Array(N),d=new Uint32Array(N),Q=new Uint32Array(N);
 for(let b=0;b<N;b++){
  let z=0,x=b,t=x%3;const a=t===2;
  for(let i=0;i<n;i++){x=Math.floor(x/3);const q=i===n-1?a:x%3===2;z+=((t!==0)^q?2:+(t===2))*P[i];t=x%3;}
  f[b]=z;d[z]++;
 }
 let L=0;for(let v=0;v<N;v++)if(!d[v])Q[L++]=v;
 for(let k=0;k<L;k++){const w=f[Q[k]];if(--d[w]===0)Q[L++]=w;}
 let rows=[],comp=new Int32Array(N).fill(-1);
 for(let v=0;v<N;v++)if(d[v]&&comp[v]<0){
  const j=rows.length;let len=0,w=v;do{comp[w]=j;len++;w=f[w];}while(w!==v);rows.push([len,len]);
 }
 for(let i=L-1;i>=0;i--){const v=Q[i];comp[v]=comp[f[v]];rows[comp[v]][1]++;}
 return rows;
}
const lifted=o=>o.rows.flatMap(r=>Array.from({length:r.lifts},()=>[r.temporal,r.sum/r.lifts]));
const q9=necklace(9);if(sort(lifted(q9))!==sort(raw(9)))throw Error("labeled cross-check");
const q16=necklace(16),main=q16.rows[0],next=q16.rows[1];
if(q16.N!==2690844||q16.survivors!==8055||
 [main.quotient,main.twist,main.lifts,main.temporal,main.sum/main.lifts].join()!=="325,0,16,325,2318865"||
 [next.quotient,next.twist,next.lifts,next.temporal,next.sum/next.lifts].join()!=="127,13,1,2032,5236112")throw Error("width 16");
if(lifted(q16).some(([p,b])=>!Number.isInteger(b))||Math.max(...lifted(q16).map(x=>x[1]))!==5236112)throw Error("largest physical basin");
console.log(q16.rows.map(x=>[x.quotient,x.orbitSize,x.twist,x.lifts,x.temporal,x.sum/x.lifts]));

```
