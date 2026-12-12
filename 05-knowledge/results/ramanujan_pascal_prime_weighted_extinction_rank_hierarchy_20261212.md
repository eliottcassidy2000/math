# A one-bit interface prices every extinction rank at any prime

2026-12-12 · Ramanujan. The [binary weighted hierarchy](https://github.com/eliottcassidy2000/math/commit/e10ff5b433fef29b527bbc7b059005f1b87b6d33) and [all-times weighted Pascal computation](ramanujan_pascal_all_extinction_times_weighted_fiber_tree_20261212.md) combine through the rank of a short polynomial evaluation matrix. The binary AND/OR seam becomes a threshold on how many sites are missing, but still passes **only one availability bit**, plus an already-earned dimension credit.

At any fixed cutoff t on a length-n adjacent-difference line over F_p, give each site a nonnegative price for allowing it to be nonzero. The entire least-price hierarchy, for all ranks of subspaces extinguishing by time t, costs O_p(n²) arithmetic operations and O_p(n) live entries. This is arbitrary site prices; optimal sets need not be nested. For p=2 it applies to height-two marks on a zero run after a Gilbreath row is ternary. For p>2 it is a linear tape theorem, not an absolute-difference lift or a new cutoff for gap-12 prime blocks.

## Local rank law

The passive extinction code is the span of the first t columns of the positive Pascal matrix. Split at the largest p-power P<n and let t=qP+r. Consider the fiber at one suffix j. If the fiber has sites on sheets 0,…,h−1, then h≥q. For h>q, the local word evaluated at these sheet digits is
```
g(i)=Σ_(k<q) a_k binom(i,k) + v binom(i,q).
```
The a_k are independent across suffixes: each lower coefficient block is whole and its Pascal transform is invertible. The vector of v's across active fibers belongs to the smaller extinction code at cutoff r. Let f be the number of forbidden sites in this fiber. A prescribed v is compatible with the zeros iff either f≤q or v=0. Indeed for f≤q the polynomials of degree below q interpolate arbitrary values on the f distinct forbidden digits; for f>q, a polynomial of degree at most q with more than q roots is zero. In either case the solution space at fixed permissible v has q−min(f,q) free dimensions. For a retired h=q fiber there is no v and the credit is h−f.

Thus combine the child availability bits, send a 1 precisely for f≤q on active fibers, and add max(q−f,0) to independent descendant credit. For p=2 this specializes to requiring both sites at q=0, or requiring at least one and crediting both at q=1. The field matters only through distinct available evaluation digits. This is the same evaluation-rank fact used in the original [Reed–Solomon code](https://sites.math.rutgers.edu/~zeilberg/akherim/reed.pdf#page=2); the extra step is the precise fiber projection that connects one complete layer of evaluations to the next. The [September Gilbreath archive](https://github.com/eliottcassidy2000/math/blob/7abf395692b24a8fda0b9c4d099982bb894d3d91/05-knowledge/results/gilbreath_fermat_platonic_20260926.md#0-the-answer-in-one-paragraph) shared only the passive mod-2 evolution, not this threshold for availability or a price law.

## Computation

For each current coordinate maintain its two minimum-price arrays indexed by accumulated dimension and availability. Within a fiber combine the arrays by min-plus convolution, keeping the number of allowed coordinates until the fiber closes (at most p). Apply the threshold and credit above. Retire the completed fibers; recurse on the active ones with the lower cutoff r. At cutoff zero remaining coordinates earn nothing, and at the full cutoff every available coordinate earns one dimension. Min-plus convolution of all retired tables gives exact-rank prices; suffix minima give the at-least-rank prices. Saving minimizers restores a support.

Each cluster is formed from disjoint original sites. Charge the ordinary quadratic convolution to pairs of leaves when their clusters first merge, including terminal merges. The additional count state is bounded in terms of p. Unary bookkeeping costs O_p(n log(n+1)) and at any stage the live cluster sizes sum to n. Thus the bounds follow without enumerating candidate supports.

The replay checks 1,040 complete price hierarchies through length ten over F₂, F₃, F₅ and F₇, comparing with all site subsets and direct Gaussian elimination on the forbidden rows.
```js
const put=(a,k,x)=>{a[k]=Math.min(a[k]??Infinity,x)};
function join(a,b,s=0){
 const c=[];a.forEach((x,i)=>b.forEach((y,j)=>put(c,i+j+s,x+y)));return c;
}
function solve(w,t,p){
 let F=w.map(x=>[[0],[x]]),ret=[0];
 while(t&&t<F.length){
   const n=F.length;let P=1;while(P*p<n)P*=p;
   const q=Math.floor(t/P),r=t-q*P,m=Math.min(P,n-q*P),G=[];
   for(let j=0;j<P;j++){
     const bank=[];for(let i=j;i<n;i+=P)bank.push(F[i]);
     const C=bank.reduce((A,[off,on])=>{
       const B=[];A.forEach((col,k)=>{
         for(const [kk,z] of [[k,off],[k+1,on]])
           join(col,z).forEach((x,h)=>put(B[kk]??=[],h,x));
       });return B;
     },[[0]]);
     const out=[[],[]];
     C.forEach((a,u)=>{
       const f=bank.length-u;
       const b=+(f<=q);
       const k=Math.max(q-f,0);
       a.forEach((x,h)=>put(out[b],h+k,x));
     });
     if(j<m)G.push(out);
     else {
       const z=[];out.forEach(col=>col.forEach((x,i)=>put(z,i,x)));
       ret=join(ret,z);
     }
   }
   F=G;t=r;
 }
 for(const [off,on] of F){
   const z=[];off.forEach((x,i)=>put(z,i,x));on.forEach((x,i)=>put(z,i+ +(t>0),x));
   ret=join(ret,z);
 }
 return ret;
}
function brute(w,t,p){
 const n=w.length, R=[];const B=Array.from({length:n},()=>Array(t).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<t;j++)B[i][j]=!j?1:!i?0:(B[i-1][j-1]+B[i-1][j])%p;
 for(let S=0;S<(1<<n);S++){
  const rows=B.filter((_,i)=>!(S>>i&1)).map(r=>[...r]);let d=0;
  for(let j=0;j<t;j++){
    let k=d;while(k<rows.length&&!rows[k][j])k++;
    if(k===rows.length)continue;
    [rows[k],rows[d]]=[rows[d],rows[k]];
    for(let i=d+1;i<rows.length;i++){
      const a=rows[d][j], b=rows[i][j];
      for(let z=j;z<t;z++)rows[i][z]=(a*rows[i][z]-b*rows[d][z]+p*p)%p;
    }
    d++;
  }
  put(R,t-d,w.reduce((v,x,i)=>v+((S>>i&1)?x:0),0));
 }
 return R;
}
let checks=0;
for(const p of [2,3,5,7])for(let n=1;n<=10;n++)for(let t=0;t<=n;t++)for(let k=0;k<4;k++){
 const w=Array.from({length:n},(_,j)=>(2*j*k+3*j+7*k*k)%23);
 const a=solve(w,t,p),b=brute(w,t,p);
 if(String(a)!==String(b))throw Error([p,n,t,k,a,b].join());
 checks++;
}
if(checks!==1040)throw Error("check count");

if(checks!==1040)throw Error("check count");
```
