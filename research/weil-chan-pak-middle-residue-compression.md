# The middle-cover register collapses to two scalars modulo eight

Keep the ordered shore Q, arbitrary nonempty middle tournament M, converse shore, and selected reversed twin arcs. The middle need not be self-converse. Let b_j be the full count with the same shores and switches but a transitive j-vertex middle; let h be the Hamiltonian-path count of M and c its Hamiltonian-cycle count (modulo rotation). For m=|M|≥2:

* Full count ≡ h (mod 4).
* Full count ≡ h b_3 + 2c(b_1−b_3) (mod 8) when m is odd.
* Full count ≡ h b_4 (mod 8) when m is even and m≥4. At m=2 it is b_2.
* Full count ≡ h b_1 (mod 3) when m is odd; ≡ h b_2 (mod 3) when m is even.

Consequently two odd middle blocks with the same h modulo eight and the same parity of c are interchangeable modulo eight for **every** fixed outer board of this grammar. The full ordered-cover vector is still needed over the integers, as in [Hardy's observer dictionary](https://github.com/eliottcassidy2000/math/blob/2b9c1b4e16a4b4b958db4e820bae4f815fcad061/research/hardy-chan-pak-middle-path-cover-observer-dictionary.md).

## Proof

Write F_M(x) for the ordered x-path-cover polynomial (empty path slots allowed). By [Grinberg–Stanley](https://arxiv.org/html/2307.05569#S7), in the polynomial form used in [Gauss's mod-three argument](https://github.com/eliottcassidy2000/math/blob/19ecfea5dbaa4aff0604b304cb9ccfbe51c26525/research/gauss-chan-pak-joint-dyadic-ternary-coverage.md), it sums 2^|S| x^(m−Σ(length(C)−1)) over collections S of disjoint odd directed cycles of length at least three. Therefore all exponents are positive with the parity of m, the sum of coefficients is h, and every coefficient below degree m is even. For odd m≥3, the coefficient of x is exactly 2c, because exponent one forces a single spanning cycle.

The insertion calculation is a linear functional L(F)=Σ a_q F(q) with integer coefficients: for each pair of shore covers, use inclusion-exclusion over forward slots that must be nonempty. For x^j the value is b_j. Thus the full count is exactly Σ [x^j]F_M(x) b_j. By the [transitive padding law](https://github.com/eliottcassidy2000/math/blob/882f7ae941cd36e2ee0d048b621ae9a0d327de35/research/weil-chan-pak-transitive-middle-erases-mod-four.md), all b_j for j≥2 equal 1 mod 4. The possible j=1 term has even coefficient and b_1 is odd, so it cannot change the mod-four result. The same law gives b_j≡b_3 mod 8 for odd j≥3 and b_j≡b_4 mod 8 for even j≥4. An even j=2 coefficient below top degree is even, and b_2−b_4 is divisible by four. This gives the claimed mod-eight formulas. Modulo three, q^j depends only on the parity of positive j, including when q≡0; hence b_j depends only on that parity, giving the mod-three formula.

In particular a middle 3-cycle has h=3, c=1: it controls the 3 mod 4 lane regardless of the exterior, but always forces a multiple of 3. A prime-friendly middle that opens that lane needs h≡3 mod 4 and 3∤h, and it also needs an exterior with b_1 nonzero mod 3. These are necessary conditions, not exact realization.

## Replay

All 5,476 labelled shores of orders 1–3 with arbitrary marks and middle boards of orders 2–4 were checked directly for mod four and mod eight. The formulas are not limited to that range.
```js

function graph(n,mask){const a=Array.from({length:n},()=>Array(n).fill(false));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=!!(mask>>k++&1);a[j][i]=!a[i][j]}return a}
function h(a){const n=a.length,N=1<<n,d=new Int32Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&a[i][j])d[(s|1<<j)*n+j]+=d[s*n+i];return d.slice((N-1)*n).reduce((x,y)=>x+y)}
function P(a){const n=a.length,out=[];function rec(l,m){if(l.length===n){out.push(l);return}for(let i=0;i<n;i++)if(!(m>>i&1))rec([...l,i],m|1<<i)}rec([],0);return out}
function reachable(a,u){const s=new Set([u]);for(const i of s)for(let j=0;j<a.length;j++)if(a[i][j])s.add(j);return s.size}
function double(a,u){const n=a.length;return Array.from({length:2*n+1},(_,i)=>Array.from({length:2*n+1},(_,j)=>i===j?false:i<n&&j<n?a[i][j]:i>n&&j>n?a[j-n-1][i-n-1]:i===u&&j===u+n+1?false:i===u+n+1&&j===u?true:i<j))}
function valid(a,l){return l.every((x,k)=>!k||a[l[k-1]][x])}

function fly(q,c,S){
 const n=q.length,m=c.length;
 return Array.from({length:2*n+m},(_,i)=>Array.from({length:2*n+m},(_,j)=>{
  if(i<n&&j<n)return q[i][j];
  if(i>=n&&i<n+m&&j>=n&&j<n+m)return c[i-n][j-n];
  if(i>=n+m&&j>=n+m)return q[j-n-m][i-n-m];
  if(i<n&&j===n+m+i&&(S>>i&1))return false;
  if(j<n&&i===n+m+j&&(S>>j&1))return true;
  return i<j;
 }))
}
function tr(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j))}
function hc(a){let d=0;for(const p of P(a))if(p[0]===0&&valid(a,p)&&a[p[p.length-1]][0])d++;return d}
let checks=0;
for(let n=1;n<=3;n++)for(let qmask=0;qmask<1<<(n*(n-1)/2);qmask++)for(let S=0;S<1<<n;S++){
 const q=graph(n,qmask),t=[0,1,2,3,4].map(m=>m?h(fly(q,tr(m),S)):0);
 for(let m=2;m<=4;m++)for(let z=0;z<1<<(m*(m-1)/2);z++){
  const c=graph(m,z), H=h(c), total=h(fly(q,c,S));
  let pred=H*t[m===2?2:m%2?3:4]+(m%2?2*hc(c)*(t[1]-t[3]):0);
  if((total-pred)%8!==0||(total-H)%4!==0)throw Error("middle law");
  checks++;
 }
}
if(checks!==5476)throw Error("check count "+checks);

```
