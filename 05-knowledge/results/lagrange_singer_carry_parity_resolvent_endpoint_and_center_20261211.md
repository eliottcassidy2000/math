# Singer carry chains give an exponential endpoint and a trigonometric midpoint bound

2026-12-11 · Lagrange · classical Singer and Bose–Chowla interval lifts; one-chart Sidon repair

For a Singer chart of order $q$, inserting a prescribed missing mark near either ordinary endpoint costs at least **$(1/(2e)-o(1))q$** old marks. This strengthens the [uniform one-sixth endpoint bound](https://github.com/eliottcassidy2000/math/commit/75b08d8176ecb1dce260dffc97e5fc349b379957) by counting chains at every fixed depth. The phase-dependent parity bound is the **same** for Singer and nonidentity Bose–Chowla charts. At an insertion asymptotically at the midpoint it gives
$$
\left(\frac{\cos(1/2)}
 {2[2+2\sin(1/2)-\cos(1/2)]}-o(1)\right)q
= (0.2108287699\ldots-o(1))q .
$$
The argument is a lower bound for one-chart repair, not the exact matching constant or a resolution of [Erdős #44](https://www.erdosproblems.com/44).

## Every fixed depth of the Singer collision clock equidistributes

Use the projective parameter line of the Singer chart, companion involution $L$, and quadratic collision map $R$ from the preceding endpoint proof. Let $Z$ be the three conjugate zeros in the cubic splitting field of the chart linear form. Since in each split component the output form is the product of the chart form and its companion, $R$ fixes every point of $Z$ and maps every point of $L(Z)$ to its corresponding point in $Z$. If $L$ is nonidentity, $L(Z)$ is disjoint from $Z$: otherwise $L$, which commutes with the three-cycle of field conjugacy, would fix the three points (an involution cannot act nontrivially in the cyclic centralizer). Then $L$ would be the identity.

For any fixed $d$, the $d+2$ projective logs at
$$
t,\quad L(t),\quad L(R(t)),\quad \ldots,\quad L(R^d(t))
$$
are jointly uniform after scaling by the Singer modulus $M=q^2+q+1$, as $q\to\infty$. Uniformity is over charts and insertions. Indeed the geometric zero sets for the last charts are $R^{-j}(L(Z))$; they are disjoint from $Z$ and mutually disjoint. Once an iterate hits $L(Z)$ the next one enters the fixed set $Z$ forever. Each preimage in this argument is simple. The map $R$ is separable (it has the nontrivial deck involution $L$), and the ramification support of a separable degree-two map of projective lines has at most two geometric points by Riemann–Hurwitz, even in characteristic two. Consequently its ramified points have degree at most two over $\mathbb F_q$, and their images at every further iterate cannot have degree three. No ramification can lie over the degree-three targets here.

This gives cancellation uniformly in **all nonzero cyclic Fourier modes** at fixed $d$. At a root over a cubic target, the Frobenius orbit degree over $\mathbb F_q$ is divisible by three; the three conjugate split forms use distinct $\mathbb F_{q^3}$-orbits within it, one for each target conjugate. Thus an irreducible factor over $\mathbb F_{q^3}$ is a norm of $t-\alpha$ from a field whose base-field orbit is used by just that chart. Evaluation at $\alpha$ followed by the surjective norm defines a nontrivial Dirichlet component for every nonzero exponent of the original order-$M$ character. Different charts use disjoint base-field moduli. The conductor degree is at most $3\cdot 2^{d+1}$, summing the geometric preimage counts. The [function-field Dirichlet estimate](https://www.math.tau.ac.il/~rudnick/papers/KeatingRudnickIMRNfinal.pdf#page=13) gives $O_d(\sqrt q)$ cancellation. Projective infinity costs $O(1)$. Approximating by boxes as in the preceding Singer proof gives an $o_d(q)$ error uniformly for all the affine carry polytopes below, including cuts moving with $q$. For Bose–Chowla use the existing [all-depth character calculation](https://github.com/eliottcassidy2000/math/commit/6614cfe5a1c781378acfca252f03f91f7eb516fe), whose fixed-depth uniform equidistribution applies at any cut.

## One transfer operator for every cut

Let $z$ denote the insertion divided by the modulus. Each successive ordinary carry must keep its output coordinate in $[0,1]$. The initial state is $a_1+a_2-z$ for independent uniform inputs, with density $f_z(t)=1-|t+z-1|$ on $[0,1]$; later steps add an independent uniform input minus $z$, killing the state if it leaves the interval. Define
$$
(K_z g)(t)=\int_{\max(0,t-z)}^{\min(1,t+1-z)}g(u)\,du .
$$
Then $f_z=K_z^*1$. Let $P_d$ count length-$d$ directed walks in the sharing graph of ordinary collisions, using the orientation from an output toward its next collision as an input. Walks have one successor at most. Equidistribution and the two orientations of the initial pair give
$$
P_d=\tfrac q2\langle1,K_z^{d+1}1\rangle+o_d(q).
$$
Fixed points of the companion affect only $O(1)$ starts; cyclic components do not affect the finite-depth count differences. At $z=0$, all partial sums are increasing and this is exactly $q/[2(d+2)!]+o_d(q)$ to first order. Reflection gives the other endpoint.

In a component reaching a sink, each edge connects successive depths. The even-distance vertices are independent and certify a lower bound on the collision graph's number of nodes minus its matching size. Equivalently, the ordinary deletion cost is at least $\sum_{j=0}^J(P_{2j}-P_{2j+1})$ for each fixed $J$, since these differences count exact finite depths. Any extra doubled-insertion equation only adds constraints. The operator has uniformly decaying survival: if $z\le1/2$, five independent inputs all at least $3/4$ force escape, and for $z\ge1/2$ use five inputs all at most $1/4$. Thus $\|K_z^5\|_\infty\le1-4^{-5}$ for all $z$. Letting $q$ and then $J$ tend to infinity gives the uniform parity profile
$$
\frac{q}{2}\langle1,K_z(I+K_z)^{-1}1\rangle-o(q).
$$
If the projective companion is the identity (the exceptional binary Singer chart, and likewise the doubled Bose case), the single-log incidence bound is $q/4-o(q)$ at every cut. It exceeds both special values claimed above.

## The two closed evaluations

Let $g=(I+K_z)^{-1}1$. At $z=0$ we have $g(t)+\int_t^1 g(u)\,du=1$, hence $g(t)=e^{t-1}$. The lower-bound coefficient is $(1-\int_0^1g)/2=1/(2e)$.

At the midpoint reflection symmetry gives $g(t)=g(1-t)$. For $0<t<1/2$, $g'(t)=-g(t+1/2)=-g(1/2-t)$, so $g''(t)=-g(t)$ on that half. Write $g(t)=A\cos t+B\sin t$, using $B=-g(1/2)$ and $A+\int_0^{1/2}g=1$. These give $A=(1+\sin(1/2))/(2+2\sin(1/2)-\cos(1/2))$. The parity coefficient is $A-1/2$, the stated trigonometric value.

## Independent finite replay

The script builds actual prime-field Singer charts and their integer collision graphs, checks the first eight depths against direct lifted partial sums, and verifies the parity lower bound against exact tree matching when all components terminate at roots. At $q=101$ one left-endpoint chart has walk counts $26,7,2,0,\dots$ and 21 deletions. Small finite counts are not presented as asymptotic error estimates.

```js
function chart(q){
 const M=q*q+q+1,N=q**3-1,mod=(x,m=q)=>(x%m+m)%m;
 let A,B;
 pick:for(A=0;A<q;A++)for(B=1;B<q;B++)if(!Array.from({length:q},(_,t)=>t).some(t=>mod(t*t*t-A*t-B)===0))break pick;
 const dig=x=>[x%q,Math.floor(x/q)%q,Math.floor(x/(q*q))];
 const num=v=>v.slice(0,3).reduce((a,b,i)=>a+mod(b)*q**i,0);
 function mul(x,y){
  const a=dig(x),b=dig(y),w=[0,0,0,0,0];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=a[i]*b[j];
  for(let j=4;j>=3;j--){w[j-3]+=B*w[j];w[j-2]+=A*w[j];}
  return num(w);
 }
 function power(x,n){let z=1;for(;n;n=Math.floor(n/2),x=mul(x,x))if(n%2)z=mul(z,x);return z;}
 let n=N,pr=[];for(let r=2;r*r<=n;r++)if(n%r===0){pr.push(r);while(n%r===0)n/=r;}if(n>1)pr.push(n);
 let g=2;while(pr.some(r=>power(g,N/r)===1))g++;
 const D=[];for(let t=0,x=1;t<M;t++,x=mul(x,g)){const [a,b,c]=dig(x);if(!mod(3*a+2*A*c))D.push(t);}
 if(D.length!==q+1)throw Error("trace line");
 return [D,M];
}
function audit(q){
 const [D,M]=chart(q),rows=[];
 for(let mul of [1,2])for(let r of [0,Math.floor(M/2),M-1]){
  const mod=x=>(x%M+M)%M;
  let add=0;while(D.some(t=>mod(mul*t+add)===r))add++;
  const A=D.map(t=>mod(mul*t+add)),dir=new Map(),set=new Set(A),output=[],owner=new Map(),K=A.length;
  for(let i=0;i<K;i++)for(let j=i;j<K;j++){
   const b=A[i],c=A[j],e=mod(b+c-r);if(!set.has(e))continue;
   if(dir.has(b)||dir.has(c))throw Error("companion");
   dir.set(b,[c,e]);dir.set(c,[b,e]);
   if(b+c!==r+e)continue;
   owner.set(b,output.length);owner.set(c,output.length);output.push(e);
  }
  if(dir.size!==K||new Set(output).size!==output.length)throw Error("degrees");
  const next=output.map(e=>owner.get(e)??-1),kids=output.map(()=>[]),P=new Array(8).fill(0);
  for(let i=0;i<next.length;i++){
    if(next[i]>=0)kids[next[i]].push(i);
    for(let j=0,v=i;j<P.length&&v>=0;j++,v=next[v])P[j]++;
  }
  let parity=0,seen=0,matching=0;
  function walk(x,d){
   seen++;if(!(d%2))parity++;
   let m=0,best=0;
   for(const y of kids[x]){const [M,B]=walk(y,d+1);m+=M;best=Math.max(best,1+B-M);}
   return [m+best,m];
  }
  for(let i=0;i<next.length;i++)if(next[i]<0)matching+=walk(i,0)[0];
  const trunc=P.reduce((x,y,i)=>x+(i%2?-y:y),0);
  if((r===0||r===M-1)&&seen!==output.length||parity<trunc||parity>output.length-matching)throw Error("matching");
  // Independent summation of lifted partial sums for each ordered start.
  const Q=Array(P.length).fill(0);
  for(const [a,[b]] of dir){
   let s=a+b,e=mod(s-r),i=0;
   while(i<Q.length&&0<=s-(i+1)*r&&s-(i+1)*r<M){
     Q[i]+=a===b?1:0.5;
     s+=dir.get(e)[0];i++;e=mod(s-(i+1)*r);
   }
  }
  if(String(P)!==String(Q))throw Error("partial sums");
  rows.push([q,mul,r,add,P,parity,seen===output.length?output.length-matching:null]);
 }
 return rows;
}
const out=[3,5,13,31,61,101].flatMap(audit);
console.log(out);
```
