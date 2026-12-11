# Exact time coding of Rule 30 ambiguity strips

2026-12-11. Extends [Hadamard's strip transfer](https://github.com/eliottcassidy2000/math/commit/e541769c579315bc5ce7db7589aa3df94a357391), the [lag 14/16 spectra](https://github.com/eliottcassidy2000/math/commit/886abdb1872b95b721152524e8fe47230ceea8ea), and the concurrent backward pulse proofs. The advantage is an exact coding of *all* recurrent trajectories, rather than forbidding only one pulse. It does not estimate the single-seed center.

## Conjugacy, not just a necessary observation

For even lag s=2j write m=j−1. Index the interior strip low to high by i=0 through 2m, with a_(−1)=0 on the left and an outgoing zero on the right. The driver writes a_0(t+1)=a_0(t) XOR d(t); all other inside columns satisfy a_i(t+1)=a_(i−2)(t) XOR (a_(i−1)(t) OR a_i(t)). Survival is equivalent to a_(2m)(t)=a_(2m−1)(t) at every relevant t (for m=0 compare to the external zero).

Define retimed pairs U_i(n)=a_(2i)(n+i), V_i(n)=a_(2i−1)(n+i) for i=0,...,m. Then U_m=V_m=y, the observed time sequence. The exact backwards rule is
```
U_(i−1)(n) = U_i(n) XOR (V_i(n−1) OR U_i(n−1))
V_(i−1)(n) = V_i(n) XOR (U_(i−1)(n) OR V_i(n−1)).
```
It follows directly by solving the two update equations for the immediately lower pair, with the indicated delay. Iterating m times from (y,y) gives V_0(n) as a Boolean function of the j-letter block y(n−m),...,y(n). Require this function to be zero for every block.

This requirement is **sufficient as well as necessary on bi-infinite trajectories**. Given any such y, apply the rule on the entire time line, set the left driver to U_0(n+1) XOR U_0(n), and unshift the pair times. All interior recurrences then hold, the external left column V_0 is zero by the local tests, and the right boundary is zero because its neighboring top pair agrees. This inverse is unique and commutes with time translation. The temporal word y and the genuine surviving strip path are therefore conjugate finite-state processes in the sense of bi-infinite shift spaces. This does not claim that their finite transient counts are identical.

The allowed j-words give a de Bruijn presentation with **2^(j−1) states**, rather than 2^(2j−1). Its periodic point counts agree exactly with those of the driven strip, including marked time origin. Equivalently all traces of positive adjacency powers agree, so det(I−zA) and hence all nonzero eigenvalues including multiplicity agree. Computing either a rational growth root or a periodic orbit now takes only the half-width word table.

## Exact new exponential lags

The even lags through 44 with exponential joint survival are exactly 8, 14, 16, 32, 44. (Odd lags have exact independence.) Each listed lag has only one branching recurrent component. The determinant polynomials below are for those components in the reduced presentation, and the growth rate rho is the reciprocal of the smallest positive zero.

| Lag | Reduced states in branching component | det(I−zA) | rho approximately |
|---:|---:|---|---:|
| 8 | 4 | 1−z²−z³ | 1.324718 |
| 14 | 8 | 1−z⁴−z⁵ | 1.167304 |
| 16 | 19 | 1−z⁵−z⁶−z⁷ | 1.203216 |
| 32 | 73 | 1−2z⁵+z¹⁰−z¹⁶+z²¹−z²⁴ | 1.108462 |
| 44 | 65 | 1−z¹⁹−z⁵⁶ | 1.020535 |

At lag 44 the unique branching word is decimal 424712 (oldest bit low). Its two internal paths have lengths 19 and 56 back to itself, with no intervening branch. That gives rho^56=rho^37+1 directly. At lag 16 the original strip has an equally transparent return set: the three marked interior states 32699,1799,5819 each have one first return of each length 5,6,7, landing at 1799,5819,32699 respectively. In all five cases the underlying Hadamard joint-event formula gives Theta(rho^w 4^(−w)) for that fixed lag.

The reduced test also gives many more forbidden words than the single pulse. For example at j=10 it forbids 505 of 1024 temporal words, and at j=16 it forbids 31829 of 65536. For any fixed initial strip state the top time column is iid fair from time j onward under unrestricted fair drive: each successive top bit is permutive in the one newest reachable driver bit, at a delay of j−1 from a_0. Thus prescribing the first j controlled a_0 values to give any forbidden top word already ensures death by time 2j, regardless of the later choices. The bound on survival over 2j transitions is at most one minus the forbidden fraction, uniformly in the initial state. A positive lower bound on that fraction uniformly in j would be interesting; the enumerations do not establish it. The pulse alone gives a universal 2^(−j) killing probability.

## Replay

The implementation computes exact strongly connected components and the determinant's nonzero coefficients by trace recursion on each branching component. Its memory is linear in the reduced state count, and it never builds the full original strip.

```js
function reduced(j){
 const b=j-1,n=1<<b,M=n-1,tag=new Uint8Array(n),seen=new Uint8Array(n),ord=new Int32Array(n);
 if(j<2)throw Error("j=1 separate");
 for(let a=0;a<n;a++)for(let d=0;d<2;d++){
  let u=a|(d<<b),v=u;for(let k=1;k<j;k++){u^=(u|v)<<1;v^=(v<<1)|u;}
  if(!((v>>>b)&1))tag[a]|=1<<d;
 }
 const dest=(a,d)=>(a>>>1)|(d<<(b-1));
 const st=new Int32Array(n),ptr=new Uint8Array(n);let K=0;
 for(let a=0;a<n;a++)if(!seen[a]){
  let h=1;st[0]=a;ptr[0]=0;seen[a]=1;
  while(h){const i=h-1,x=st[i],d=ptr[i]++;if(d===2){ord[K++]=x;h--;continue;}
   if((tag[x]>>>d&1)){const y=dest(x,d);if(!seen[y]){seen[y]=1;st[h]=y;ptr[h]=0;h++;}}
  }
 }
 const I=new Int32Array(n).fill(-1),cyc=[];let comps=0;
 for(let z=n-1;z>=0;z--){const a=ord[z];if(I[a]>=0)continue;let h=1;I[a]=comps;st[0]=a;
  for(let i=0;i<h;i++){
   const x=st[i],d=x>>>(b-1),y0=(x<<1)&M;
   for(let y=y0;y<=y0+1;y++)if(I[y]<0&&(tag[y]>>>d&1)){I[y]=comps;st[h++]=y;}
  }
  if(h>1||(tag[a]&1&&dest(a,0)===a)||(tag[a]&2&&dest(a,1)===a))cyc.push({a:Array.from(st.slice(0,h)),k:comps});
  comps++;
 }
 return {j,n,tag,I,cyc,dest};
}
function cp(Q){
 const n=Q.length;let M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 const C=[1n];
 for(let k=1;k<=n;k++){
  const T=Q.map(a=>Array.from({length:n},(_,j)=>a.reduce((s,i)=>s+M[i][j],0n)));
  const tr=T.reduce((s,row,i)=>s+row[i],0n);if(tr%BigInt(k))throw Error();
  const b=-tr/BigInt(k);C.push(b);T.forEach((a,i)=>a[i]+=b);M=T;
 }
 return C.flatMap((b,i)=>b?[[i,Number(b)]]:[]);
}
const expected={
 8:[[0,1],[2,-1],[3,-1]],14:[[0,1],[4,-1],[5,-1]],16:[[0,1],[5,-1],[6,-1],[7,-1]],
 32:[[0,1],[5,-2],[10,1],[16,-1],[21,1],[24,-1]],44:[[0,1],[19,-1],[56,-1]]
};
for(let j=2;j<=22;j++){
 const {tag,I,cyc,dest}=reduced(j), got=[];
 for(const {a,k} of cyc){
  const ind=new Map(a.map((v,i)=>[v,i]));
  const Q=a.map(x=>[0,1].filter(d=>(tag[x]>>>d&1)&&I[dest(x,d)]===k).map(d=>ind.get(dest(x,d))));
  if(Q.some(ns=>ns.length===2))got.push(cp(Q));
 }
 if(JSON.stringify(got)!==JSON.stringify(expected[2*j]?[expected[2*j]]:[]))throw Error("lag "+2*j);
}
```
