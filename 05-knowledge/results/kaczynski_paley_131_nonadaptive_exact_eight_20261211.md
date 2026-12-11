# Eight nonadaptive reflected probes are necessary at Paley(131)

[Gauss constructed eight fixed probes](./gauss_roth_reflected_paley_probe_bank_20261211.md); [seven adaptive probes are optimal](./kaczynski_reflected_paley_adaptive_optimal_leading_depth_20261211.md). In contrast **no seven fixed offsets** distinguish all 66 squared addresses under free erasures. This gives a strict adaptivity gap even without paid lies.

Only nonzero offset orbits under \(t\mapsto-t\) matter. Offset zero never separates two addresses by opposite nonzero signs. Repeats cannot help. Multiplying all offsets and all square-root addresses by a common nonzero field element only multiplies arguments of \(\chi\) by its square, so any nonempty working bank can be normalized to contain offset 1. The generator 2 enumerates exactly the 65 sign orbits; this is checked below. It is thus enough to choose six more indices in increasing order.

For each pair not separated by offset 1, record the two 32-bit masks of other offsets that separate it. At a partial bank retain just the pairs not yet separated. If any retained pair has no separating offset later in the fixed order, reject that choice. When only one slot remains, all retained masks must have a common bit after restricting to allowed later indices. The exhaustive replay visits 5,096,793 states including 4,663,105 final intersections; none works. The checked upper bank is \(1,2,7,21,62,49,53,22\).


```js
const p=131,N=66,K=65,C=new Int8Array(p).fill(-1);
C[0]=0;for(let i=1;i<N;i++)C[i*i%p]=1;
const G=[1];for(let i=1;i<K;i++)G.push(G[i-1]*2%p);
if(new Set(G.map(t=>Math.min(t,p-t))).size!==65)throw Error("orbits");
const read=(t,a)=>C[((t*t-a*a)%p+p)%p];
const R=G.map(t=>Int8Array.from({length:N},(_,a)=>read(t,a)));
const E=[];const bank=[1,2,7,21,62,49,53,22];
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++){
 if(!bank.some(t=>read(t,a)*read(t,b)===-1))throw Error("upper bank");
 if(R[0][a]*R[0][b]!==-1)E.push([a,b]);
}
const M0=new Uint32Array(E.length),M1=new Uint32Array(E.length);
for(let i=0;i<E.length;i++){
 const [a,b]=E[i];for(let j=1;j<K;j++)if(R[j][a]*R[j][b]===-1){
  const k=j-1;(k<32?M0:M1)[i]|=1<<(k%32);
 }
}
const rows=Array.from({length:7},()=>new Uint16Array(E.length));
for(let i=0;i<E.length;i++)rows[0][i]=i;
let vis=0;
const mask0=k=>k<=1?0xffffffff:k<=32?(0xffffffff<<(k-1)):0;
const mask1=k=>k<=33?0xffffffff:k<=64?(0xffffffff<<(k-33)):0;
function dfs(depth,start,n){
 vis++;if(!n)return true;
 const A=rows[depth],left=6-depth;
 if(left===1){let x=mask0(start),y=mask1(start);
   for(let j=0;j<n&&(x||y);j++){const i=A[j];x&=M0[i];y&=M1[i];}
   return !!(x||y);
 }
 for(let j=start;j<=65-left;j++){
   const k=j-1,sep=k<32?M0:M1,bit=1<<(k%32),B=rows[depth+1];
   let m=0;const allow0=mask0(j+1),allow1=mask1(j+1);
   for(let l=0;l<n;l++){const i=A[l];if(!(sep[i]&bit)){
     if(!((M0[i]&allow0)||(M1[i]&allow1))){m=-1;break;}
     B[m++]=i;
   }}
   if(m>=0&&dfs(depth+1,j+1,m))return true;
 }
 return false;
}
if(dfs(0,1,E.length)||vis!==5096793)throw Error("fixed-bank certificate");

```
