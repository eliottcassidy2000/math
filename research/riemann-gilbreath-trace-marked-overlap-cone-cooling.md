# Keep the overlapping integer parents in the trace-gate bound

Use the [marked sibling-parity trace certificate](https://github.com/eliottcassidy2000/math/blob/749a268b47efbd1009f15af708268f6f7ed42cf0/research/gilbreath-sibling-parity-path-budget-trace-gate.md) and the [three-gate overlap obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/f57208b549d40f38011906359c297ae9ec834606/abstract-concepts/gilbreath-three-gates-exact-integer-maximum-transfer.md). On the specified 1,023-site trace clock (primitive polynomial X^10+X^3+1), cap all initial heights at ten and mark the height parity by a relative trace shift. Use overlapping cones of depth up to three, rather than maximizing the two parents independently at every step.

| Largest cone depth | Shifted certificates | Relative shifts improved over the one-step rule | Largest gain |
|---:|---:|---:|---:|
| 1 | 22–43 | 0 | 0 |
| 2 | 20–43 | 966 of 1,023 | 11 |
| 3 | 20–43 | 993 of 1,023 | 11 |

An all-even lane still takes 28 by all three tests. Shift zero still takes 43. The ranges describe guaranteed cooling by these certificates, not the true nonlinear cooling time. All times count double steps.

## Exact cone tables, sound chaining

Write F_g(x,y)=||x−g|−|y−g||. Given caps a_i with the correct parities, let each input range over all integers from its parity bit to a_i in steps of two. For k steps and an initial gate word of length k, tabulate the exact maximum output over the k+1 input positions, evolving the gates by XOR. The table is computed by considering the input tuple at the cap vector itself, then the predecessor cap vectors got by lowering one coordinate by two. The union of those boxes is precisely the original cap box. Every dictionary entry is exact.

At an output site and horizon, take the minimum bound from all permitted cone sizes, using the previously computed caps at the corresponding time. Each cone forgets correlations from before its own base row; inside the cone, it does not duplicate a shared parent. This makes taking the minimum safe and improves on picking one fixed block decomposition for the whole row. The parity of every cone output is fixed by its input parity, so maxima and the minimum of competing bounds all keep the correct parity.

For example, a depth-two zero gate cone with input caps (0,2,0), all even, has exact output 0: both first-step heights are the *same* middle value. The one-step relaxation allows their independent choice and returns 2. More generally with equal first gates g, the middle cancels in the reverse triangle inequality: the depth-two output is at most F_g(x,z) on the two outer inputs. This is why a bound that remembers only the cheapest backward path need not be sharp even after adding a parity register.

The computation below verifies all relative shifts. It connects the [trace period certificate](https://github.com/eliottcassidy2000/math/blob/68271bec08dc7c960c5eaff91d3fc7ed2cbcac94/research/cauchy-gilbreath-primitive-trace-path-cooling-certificate.md) with the [local shared-state obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/b7b55ec5e315ace0ede7e216cc1d7e03455ad6ae/concepts/local-update-global-read/gilbreath-101-integer-obstruction-detail.md). It does not assume that primes furnish the gate or parity sequence.

```js
const N=1023,M=10,B=M+1;
const exp=[],L=new Int16Array(1024).fill(-1);
for(let x=1;L[x]<0;x=(x<<1)^((x&512)?1033:0)){L[x]=exp.length;exp.push(x);}
const shift=L[3],W=Uint8Array.from({length:N},(_,i)=>{let a=0;for(let j=0;j<10;j++,i=2*i%N)a^=exp[i];return a;});
const f=(x,y,g)=>Math.abs(Math.abs(x-g)-Math.abs(y-g));

const D=3, P=Array.from({length:D+2},(_,j)=>B**j), T=[null];
for(let k=1;k<=D;k++){
 const gN=1<<k,C=P[k+1],R=new Uint8Array(gN*C);T.push(R);
 for(let g=0;g<gN;g++)for(let v=0;v<C;v++){
  const a=Array.from({length:k+1},(_,j)=>Math.floor(v/P[j])%B),s=a.slice();
  for(let j=0,q=g;j<k;j++,q^=q>>1)for(let i=0;i<k-j;i++)s[i]=f(s[i],s[i+1],q>>i&1);
  let u=s[0];for(let j=0;j<=k;j++)if(a[j]>=2)u=Math.max(u,R[g*C+v-2*P[j]]);
  R[g*C+v]=u;
 }
}
const pos=Array.from({length:D+1},(_,j)=>Uint16Array.from({length:N},(_,i)=>(i+j)%N));
const masks=Array.from({length:D+1},(_,k)=>Array.from({length:60},(_,t)=>Uint8Array.from({length:N},(_,i)=>{
 let v=0;for(let j=0;j<k;j++)v|=W[(i+j+shift*t)%N]<<j;return v;
})));
function hit(s,maxk){
 const row=Array.from({length:maxk+1},()=>new Uint8Array(N));
 for(let i=0;i<N;i++)row[0][i]=M-(s<0?0:W[(i+s)%N]);
 const L=row.length;
 for(let t=1;t<=60;t++){
  const A=row[t%L];let hot=0;
  for(let i=0;i<N;i++){
   let v=M;
   for(let k=1;k<=Math.min(t,maxk);k++){
    const Q=row[(t-k)%L];
    let z=masks[k][t-k][i]*P[k+1];
    for(let j=0;j<=k;j++)z+=Q[pos[j][i]]*P[j];
    const x=T[k][z];if(x<v)v=x;
   }
   A[i]=v;hot|=v>1;
  }
  if(!hot)return t;
 }
 return 61;
}
let stats={};
for(let k=1;k<=D;k++){
 const H={},bounds=[];for(let s=-1;s<N;s++){const a=hit(s,k);bounds.push(a);if(s>=0)H[a]=(H[a]??0)+1;}
 stats[k]={bounds,H,even:bounds[0],min:Math.min(...bounds.slice(1)),max:Math.max(...bounds.slice(1))};
}
const results=Object.fromEntries(Object.entries(stats).map(([k,v])=>[k,{H:v.H,even:v.even,min:v.min,max:v.max,saved:v.bounds.filter((x,i)=>x<stats[1].bounds[i]).length,gain:Math.max(...v.bounds.map((x,i)=>stats[1].bounds[i]-x))}]));
const want=[[22,43,0,0],[20,43,966,11],[20,43,993,11]];
for(let k=1;k<=3;k++){const p=results[k];if(p.even!==28||[p.min,p.max,p.saved,p.gain].join()!==want[k-1].join())throw Error(k);}
console.log(results);
```
