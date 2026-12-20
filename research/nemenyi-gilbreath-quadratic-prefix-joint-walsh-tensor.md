# An exact joint Walsh transform for quadratic Gilbreath prefix counts

**Proved after the binary plateau and fixed quadratic parts are certified.** The [shared-parity prefix calculation](https://github.com/eliottcassidy2000/math/blob/22a76888c92ff965597a9b247c6e8443c2a2f44c/research/cauchy-gilbreath-uniform-quadratic-prefix-shared-parity.md) considers \(b\) dyadic blocks with one common affine raw-parameter space. Its per-pattern inclusion-exclusion can be reused across all patterns. The entire joint histogram takes at most \(3^b\) quadratic elimination tests, not \(6^b\), followed by \(O(b3^b)\) elementary operations. In particular two blocks use at most nine eliminations rather than 36. The method counts assignments, not just feasible minimum leaf weights.

For block \(i\), write its Walsh sum as \(A_i s_i(\eta)\), where \(A_i>0\) is fixed, \(s_i=0\) off its affine radical-orthogonality space \(S_i\), and \(s_i=(-1)^{q_i(\eta)}\) on \(S_i\). The polynomial \(q_i\) is quadratic in the shared parameters, as in the source. For indexed exponents \(e_i\in\{0,1,2\}\) form the mixed moment
\[
T_e=\sum_\eta\prod_{i=1}^b s_i(\eta)^{e_i},
\]
with \(s_i^0=1\) even if \(s_i=0\). This is exactly one quadratic sum: impose the affine equations of \(S_i\) for every \(e_i>0\), and on that common intersection sum the sign of \(\sum_{e_i=1}q_i\). Exponent two retains the support condition but cancels the sign. Empty affine intersections contribute zero.

For an individual status symbol \(s\in\{0,+1,-1\}\), its three indicators are \(1-s^2,\ (s^2+s)/2,\ (s^2-s)/2\). Applying this basis change independently along each coordinate gives the full histogram from the tensor \(T\). Exact counts, the maximum feasible signed weighted sum, and the distribution of total live hits all follow from the same table. No different parity assignment is selected by different blocks.

Ordinary quadratic elimination computes every needed sum. After parameterizing the affine intersection, a nonzero cross coefficient permits elimination of a pair \(u,v\):
\[
\sum_{u,v\in\mathbb F_2}(-1)^{uv+uL+vM+q_0}
 =2(-1)^{LM+q_0}.
\]
The rest is again quadratic; in the absence of cross terms a nonconstant linear part balances the sum. If the polar parts themselves vary, stratifying by their named values as in the source gives a separate fixed-polar tensor in each stratum, not a free extension to arbitrary quadratic families.

The distinction between support and signed interaction parallels the [marked Walsh tournament clock](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/tournament-clock-hidden-mass-mixed-jet-order.md) and [joint zero-block budget](https://github.com/eliottcassidy2000/math/blob/59a8240380ddac760494917c686182675d817a80/research/lagrange-gilbreath-joint-zero-block-prefix-budget.md). The transform supplies an exact local budget, not the actual binary plateau or a proof of infinite renewal.

## Exact replay

400 full joint histogram comparisons against exhaustive seven-parameter fixtures, one through five blocks.

```js
const pop=x=>{let y=0;while(x){x&=x-1;y^=1;}return y;};
function restrict(eq,k){
 let A=eq.slice(),pos=0,piv=[];
 for(let j=0;j<k;j++){
  const v=A.findIndex((a,i)=>i>=pos&&(a>>j&1));if(v<0)continue;
  [A[v],A[pos]]=[A[pos],A[v]];for(let i=0;i<A.length;i++)if(i!==pos&&(A[i]>>j&1))A[i]^=A[pos];
  piv.push(j);pos++;
 }
 if(A.includes(1<<k))return null;
 const free=Array.from({length:k},(_,i)=>i).filter(i=>!piv.includes(i));
 return [free.length,t=>{let x=0;for(let i=0;i<free.length;i++)x|=((t>>i)&1)<<free[i];for(let i=0;i<piv.length;i++)x|=((A[i]>>k&1)^pop(A[i]&x))<<piv[i];return x;}];
}
function gauss(f,k){
 const c=f(0),a=Array.from({length:k},(_,i)=>f(1<<i)^c);
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(f((1<<i)|(1<<j))^c^a[i]^a[j]){
  const R=Array.from({length:k},(_,h)=>h).filter(h=>h!==i&&h!==j);
  let L=0,M=0;for(let h=0;h<R.length;h++){
   const z=R[h];L|=(f((1<<i)|(1<<z))^c^a[i]^a[z])<<h;
   M|=(f((1<<j)|(1<<z))^c^a[j]^a[z])<<h;
  }
  return 2*gauss(t=>{let x=0;for(let h=0;h<R.length;h++)x|=((t>>h)&1)<<R[h];return f(x)^((a[i]^pop(L&t))&(a[j]^pop(M&t)));},k-2);
 }
 return a.some(Boolean)?0:(c?-1:1)*2**k;
}
function tensor(B,k){
 const n=3**B.length,F=Array(n);
 for(let m=0;m<n;m++){
  const eq=[],sg=[];let x=m;
  for(const b of B){const e=x%3;x=Math.floor(x/3);if(e)eq.push(...b[0]);if(e===1)sg.push(b[1]);}
  const T=restrict(eq,k);F[m]=T?gauss(x=>sg.reduce((z,q)=>z^q(T[1](x)),0),T[0]):0;
 }
 for(let step=1;step<n;step*=3)for(let a=0;a<n;a+=3*step)for(let z=a;z<a+step;z++){
  const [v,w,t]=[F[z],F[z+step],F[z+2*step]];
  [F[z],F[z+step],F[z+2*step]]=[v-t,(t+w)/2,(t-w)/2];
 }
 return F;
}
let seed=233,rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>9)%n;
let tests=0;
for(let b=1;b<=5;b++)for(let rep=0;rep<80;rep++){
 const k=7,B=Array.from({length:b},()=>{const S=Array.from({length:rand(4)},()=>rand(1<<(k+1))),M=Array.from({length:8},()=>rand(1<<k)).filter(x=>(x&(x-1))===0||((x&(x-1))&&((x&(x-1))&((x&(x-1))-1))===0));
 return [S,x=>M.reduce((a,h)=>a^+((x&h)===h),0)];});
 const F=tensor(B,k),G=Array(3**b).fill(0);
 for(let x=0;x<1<<k;x++){let j=0,s=1;for(const [S,f] of B){const t=S.every(a=>pop(a&((1<<k)|x))===0)?(f(x)?2:1):0;j+=t*s;s*=3;}G[j]++;}
 if(String(F)!==String(G))throw Error('distribution');
 tests++;
}
console.log(tests);
```
