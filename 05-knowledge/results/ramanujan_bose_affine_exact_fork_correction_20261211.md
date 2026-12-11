# Exact leaf-fork correction to the affine Bose endpoint parity bound

2026-12-11 · Ramanujan · **PROVED, exact left endpoint, generic odd affine charts.** In the affine chart use the notation of the [even-depth fork note](ramanujan_bose_affine_even_fork_endpoint_20261211.md): \(f(t)=d+t(1-t)\), \(C(t)=1-t\), \(d=\gamma^2\) nonsquare. Exclude the two normalized parameters \(s=(4d-1)/2\in\{2,4\}\), as in [Lagrange's protected-fork calculation](lagrange_bose_conic_carry_forks_20261211.md). The number of ordinary isolated forks is
\[
 \frac{7673}{2903040}\,q+o(q).
\]
The number of even-depth forks with two leaf children (including the isolated ones) is
\[
 \left(\frac{81}{128e}-\frac{74203}{322560}\right)q+o(q).
\]
Consequently the lower bound on old marks deleted to insert the endpoint is
\[
 \boxed{\left(\frac{145}{128e}-\frac{74203}{322560}-o(1)\right)q}
 \qquad(\text{about }18.66944\% \text{ of }q).
\]
This gives the **exact contribution of this cover repair**, not the exact optimal repair cost. The earlier \(7/(8e)-13/96\) bound has no exceptional-parameter exclusions. Nothing here resolves unrestricted Erdős #44.

## Simultaneously marked predecessor slots

A fork is parametrized by the conic \(f(a)+f(c)=1\), with four bottom input slots \(a,C(a),c,C(c)\). Let \(H_{k,j}\) count forks with an unordered distinguished set of \(k\) incoming edges to the two children, and a forward chain from the fork of length at least \(j\). Here \(0\le k\le4\). We claim for every fixed \(j\ge0\)
\[
 H_{k,j}=\frac{\binom4k q}{8\,2^k(4+k+j)!}+o(q).
 \tag{1}
\]
The \(k=0,1\) cases were the single-fork and single-grandchild counts; the higher cases matter because subtracting every incoming edge separately overcharges some forks.

For a *specified subset* of \(k\) slots \(l\), lift to the curve given by adjoining one \(z_l\) with \(f(z_l)=l\) for each selected slot. Writing \(X=2a-1,\ Y=2c-1\), the base conic is \(X^2+Y^2=4s\), and the square-root parameters \(1+4d-4l\) have simple zero divisors at \(X=\pm s,Y=\pm s\), respectively. The four divisors are disjoint and unramified under the respective coordinate projections: coincidence between axes would give \(2s^2=4s\); tangency would give \(s^2=4s\); overlap of signs on an axis would give \(s=0\). The latter is already impossible for nonsquare \(d\). This is exactly the private-divisor check used for the quadratic signs in Lagrange's calculation. Here use it to conclude that every nonempty product of the selected square classes is nonsquare over the geometric function field. The multiquadratic cover is therefore geometrically connected, and the normalized curve has bounded genus (degree at most 16, with bounded tame ramification).

A marked slot replaces its one log at \(l\) by two at \(z_l,C(z_l)\); append \(j\) more logs at \(C(f^i(b))\), \(1\le i\le j\), where \(b=f(a)\). These \(4+k+j\) coordinates equidistribute on the unit cube. To see this, the four original slot positions have private finite zero sets \(l=\pm\gamma\), disjoint from one another by the conic argument. In a split slot the two new log zero sets project into the old slot's zero set, because \(f(\pm\gamma)=\pm\gamma\) and \(f(C(z))=f(z)\). They are **disjoint upstairs**, because \(\{\pm\gamma\}\) and \(C(\{\pm\gamma\})\) are disjoint, and each of these zeros is present. At every such point \(b\) is a fixed root or its companion, so no added successor-log zero can occur. A successor zero is exactly a visit of \(f^i(b)\) to a companion; after that the orbit is fixed and cannot hit another companion. Thus each log factor has a private finite zero of bounded multiplicity on the geometric curve. A fixed nonzero Fourier mode is geometrically nontrivial, by the same split Lang-character valuation test and [curve character bound](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf) as in the even-depth note. The normalized curve has \(q+O(\sqrt q)\) points off the finitely many exceptional locations, so product equidistribution follows for each fixed chart and \(j\).

At the left endpoint all required carries occur iff the sum of the \(4+k+j\) nonnegative available logs is below one. This gives the factorial volume. Each decorated fork is counted \(8\,2^k\) times after summing over the \(\binom4k\) choices of slot labels: choose the order of the two children, orient both original slot pairs, and orient each chosen grandchild pair. Exceptional repeated inputs or coincident branches cost \(O(1)\) for each fixed \(j\). This proves (1).

## Inclusion–exclusion and parity

Let \(Q_j\) count forks with no grandchild edge and at least \(j\) successors. Inclusion–exclusion gives \(Q_j=\sum_{k=0}^4(-1)^k H_{k,j}\). The exact-depth count is \(Q_j-Q_{j+1}\); unique successors are essential here. Substituting (1) into \(Q_0-Q_1\) gives the isolated-fork rational number above. Summing the even exact depths gives
\[
 \frac18\sum_{k=0}^4 (-1)^k\binom4k2^{-k}
       \sum_{j\ge0}\frac{(-1)^j}{(4+k+j)!}
 =\frac{81}{128e}-\frac{74203}{322560}.
\]
As before, one first truncates at fixed depth, then bounds the omitted count using the factorial tail from \(H_{0,j}\). The even-depth fork swap replaces the two odd-depth leaf children, which have no other incident edges except the fork, by their even-depth parent. The modifications are disjoint. Add their exact coefficient to the parity lower bound \(1/(2e)\).

The ordinary carry forest's **one-branch path counts alone cannot give the correction**. It takes the concurrent quadratic extensions to count overlapping repairs on the same fork. This is the same distinction as between a one-path register and the simultaneous clause checks in the middle Rule 30 clock, not a transfer of either theorem.

## Finite replay

The code independently counts every decoration size \(0\le k\le4\) and each successor requirement \(0\le j\le3\) on the expanded conic and directly in the ordinary carry graph. It excludes repeated-input collisions from the marked counts on both routes. For example at \(q=401\) there are four regular forks with four grandchild edges in total, one fork with two of those edges, and one with none; naïve subtraction would predict zero with none.

```js

const check=(x,s)=>{if(!x)throw Error(s)};
function row(p){
 const mod=x=>(x%p+p)%p,N=p*p-1;
 let n=2;const squares=new Set(Array.from({length:p},(_,j)=>j*j%p));
 while(squares.has(n))n++;
 const mul=([a,b],[c,d])=>[mod(a*c+n*b*d),mod(a*d+b*c)];
 const pow=(x,k)=>{let v=[1,0];for(;k;k=Math.floor(k/2),x=mul(x,x))if(k%2)v=mul(v,x);return v;};
 const fac=[];let left=N;
 for(let j=2;j*j<=left;j++)if(left%j===0){fac.push(j);while(left%j===0)left/=j;}
 if(left>1)fac.push(left);
 let ha,hb;
 outer:for(let b=1;b<p;b++)for(let a=0;a<p;a++)if(fac.every(d=>pow([a,b],N/d).join(",")!=="1,0")){ha=a;hb=b;break outer;}
 check(ha!==undefined,"primitive");
 const A=new Int32Array(p).fill(-1);
 let x=1,y=0;
 for(let j=0;j<N;j++){
   if(y===1)A[x]=j;
   const nx=mod(x*ha+n*y*hb),ny=mod(x*hb+y*ha);x=nx;y=ny;
 }
 check(A.every(a=>a>0)&&x===1&&y===0,"discrete logs");

 const f=b=>mod(b*(1-b)+n),C=b=>mod(1-b),ch=[],out=[],contents=[],
       used=new Int32Array(p).fill(-1);
 for(let b=0;b<p;b++){
  const c=C(b),a=f(b);
  if(b>c||A[b]+A[c]!==A[a])continue;
  used[b]=used[c]=out.length;out.push(a);contents.push([b,c]);ch.push([]);
 }
 const next=out.map(a=>used[a]), normal=i=>contents[i][0]!==contents[i][1];
 for(let i=0;i<next.length;i++)if(next[i]>=0)ch[next[i]].push(i);
 const bin=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]];
 const G=Array.from({length:4},()=>Array(5).fill(0));
 const F=Array.from({length:4},()=>Array(5).fill(0));
 let pure=0,pureEven=0;
 for(let v=0;v<out.length;v++)if(normal(v)&&ch[v].length===2&&ch[v].every(normal)){
   const k=ch[v].reduce((b,a)=>b+ch[a].filter(normal).length,0);
   let depth=0;for(let w=v;next[w]>=0;w=next[w])depth++;
   if(ch[v].every(w=>!ch[w].length)){if(depth===0)pure++;if(depth%2===0)pureEven++;}
   for(let j=0;j<=3&&j<=depth;j++)for(let l=0;l<=k;l++)G[j][l]+=bin[k][l];
 }
 const pre=Array.from({length:p},()=>[]);
 for(let b=0;b<p;b++)if(b!==C(b))pre[f(b)].push(b);
 for(let a=0;a<p;a++)for(const c of pre[C(f(a))]){
   const b=f(a);if(a===C(a)||b===C(b))continue;
   const L=[a,C(a),c,C(c)];
   function walk(i,k,s){
     if(s>=N)return;
     if(i===4){
       let w=b;for(let j=0;j<4;j++){
         if(j){w=f(w);s+=A[C(w)];if(s>=N)break;}
         F[j][k]++;
       }
       return;
     }
     walk(i+1,k,s+A[L[i]]);
     for(const z of pre[L[i]]) walk(i+1,k+1,s+A[z]+A[C(z)]);
   }
   walk(0,0,0);
 }
 for(let j=0;j<4;j++)for(let k=0;k<5;k++)
   check(F[j][k]===8*2**k*G[j][k],"expanded conic versus graph");
 return {p,counts:G,pure,pureEven};
}
const rows=[101,401,1009,2003,4001,7001].map(row);
console.log(rows);
```
