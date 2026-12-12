# The exact skew-norm price of one weakened edge

A focused extension of [the missing matching collapse](https://github.com/eliottcassidy2000/math/commit/b543a937f621b00ee2b62871587c000889cfae6e), and a one-edge comparison for the [degree-gap discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797053452996159). Take a real skew matrix \(A\) on \(n\ge3\) vertices, with all edges bounded by one and one specified edge bounded by \(0\le\beta\le1\). **No balance condition is imposed.** Its exact maximum norm is \(t_{n,\beta}\), the unique solution in
\[
     \left(\cot\frac{\pi}{2(n-1)},\ \cot\frac{\pi}{2n}\right]
\]
of
\[
 (n-2)\arctan(1/t)+\arctan\!\left(\frac{2t}{t^2-\beta^2}\right)=\frac{\pi}{2}.
\]
It is attained by the transitive skew sign matrix with the marked edge weakened to \(\beta\) between two consecutive vertices. Consecutive includes wrapping across the projective cut (via a sign switch). At \(\beta=0\) this reproduces the weighted multipartite bound for one pair plus singletons. Finite attenuation, not just deletion, is covered by the same formula. For fixed \(\beta\),
\[
 \cot\frac{\pi}{2n}-t_{n,\beta}
      = \frac{\pi(1-\beta^2)}{n^2}+O(n^{-4}).
\]
This is not a norm-gap theorem for balanced boards with many extra zeros.

## Sort the projective directions, then locate the marked edge

The ordinary all-sign norm and transitive matrix are classical; see [the maximum skew spectral radius paper](https://www.tandfonline.com/doi/full/10.1080/03081087.2017.1357676). For any proposed board take a real maximizing singular pair \(u,v\) and projective angles of \((u_i,v_i)\). Switch signs to cut those angles into an interval of length \(\pi\) and sort. Then each determinant \(u_i v_j-u_j v_i\) has the upper-triangular sign (ties do not matter). Maximizing the linear form on entries sets all upper entries to one except the marked edge to \(\beta\). Therefore it is enough to compare the transitive matrices with the one special entry in varying positions. Such matrices are themselves allowed, so this argument gives equality with the finite comparison problem.

Write \(s=1-\beta\) and let \(\ell\) be how many vertices occur strictly between the two endpoints in the order. The exact characteristic polynomial of \(iA\) in this comparison family is
\[
 P_\ell(t)=\Re(t+i)^n
       -s^2\Re(t+i)^{n-2}
       +2s\Re\big((t-i)^\ell(t+i)^{n-2-\ell}\big).
\]
Indeed every even principal Pfaffian of the transitive matrix equals one by expansion along the first row. In a subset containing the two weakened endpoints its value changes to \(1-s(-1)^b\), where \(b\) counts the chosen intermediate vertices; expand on the marked entry. The determinant of an even Hermitian principal block \(iA_I\) is \((-1)^{|I|/2}\operatorname{Pf}(A_I)^2\). Squaring the altered Pfaffian and binomially summing the two contributions \(s^2\) and \(-2s(-1)^b\) gives the displayed polynomial. Thus the formula is at the level of the full spectral determinant, not a numerical comparison of a leading eigenvalue alone.

For the consecutive board, the polynomial reduces to
\[
 P_0(t)=\Re\big((t+i)^{n-2}(t^2-\beta^2+2it)\big).
\]
On the stated interval its phase is strictly decreasing from above \(\pi/2\) to at most \(\pi/2\). For the lower endpoint this follows from \(\arctan(2/t)>\arctan(1/t)\) and, for the upper, from the complex phase of \((t+i)^2\) at \(\beta=1\). Hence it has the unique stated root, with strictly larger value than \(\cot(\pi/(2(n-1)))\).

At that root, set \(\theta=\arctan(1/t)\). Since \((n-2)\theta<\pi/2\), the angle magnitude \(|n-2-2\ell|\theta\) is at most \((n-2)\theta\). Thus the last real part in \(P_\ell(t)\) is at least that in \(P_0(t)\). It is strictly larger for \(0<\ell<n-2\) if \(\beta<1\). In every board, deleting one marked endpoint leaves a transitive matrix on \(n-1\) vertices, so Hermitian interlacing puts the second largest eigenvalue strictly below this test root. The determinant at the test root therefore has the sign of its difference from the largest eigenvalue, and \(P_\ell(t_{n,\beta})\ge0\) is exactly the required upper bound. This also proves the strict position comparison. At \(\ell=n-2\) equality is the same adjacency across the switched cut.

For the asymptotic, the phase equation in \(\theta\) is \(n\theta-2(1-\beta^2)\theta^3+O(\theta^5)=\pi/2\). Its root differs from \(\theta_0=\pi/(2n)\) by \(2(1-\beta^2)\theta_0^3/n+O(n^{-6})\); applying \(\cot\) gives the claimed constant.

The historical draw was the [March vertex-deletion audit](https://github.com/eliottcassidy2000/math/commit/a3265ed8f3f9011aec42759f64570272570bee28). Its useful distinction here is between a deletion determining a polynomial and a deletion furnishing an inequality: in this calculation the Pfaffian perturbation gives the polynomial, while a separate deletion and interlacing certify which root actually moves.

The exact replay compares all coefficients for 220 size/gap/bias instances, using separate literal principal Pfaffians.

```js
const choose=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
function realPoly(a,b,d){
 let p=Array(a+b+1).fill(0n);
 for(let i=0;i<=a;i++)for(let j=0;j<=b;j++) {
  let k=i+j;if(k%2)continue;
  let v=choose(a,i)*choose(b,j)*d**BigInt(k);
  p[k]+=(i+k/2)%2?-v:v;
 }
 return p;
}
let checks=0;
for(let n=3;n<=10;n++)for(let l=0;l<=n-2;l++)for(let e=0n;e<=4n;e++){
 let d=4n,s=d-e,target=Array(n+1).fill(0n),p=realPoly(0,n,d),q=realPoly(0,n-2,d),r=realPoly(l,n-2-l,d);
 for(let i=0;i<=n;i++)target[i]=p[i]-(i>=2?s*s*q[i-2]-2n*d*s*r[i-2]:0n);
 const C=Array(n+1).fill(0n),M=new Map([[0,1n]]);
 function pf(S){
  if(M.has(S))return M.get(S);
  let V=Array.from({length:n},(_,i)=>i).filter(i=>S>>i&1),z=0n,a=V[0];
  for(let k=1;k<V.length;k++){let b=V[k],v=(a===0&&b===l+1)?e:d;z+=(k%2?v:-v)*pf(S^(1<<a)^(1<<b));}
  M.set(S,z);return z;
 }
 for(let S=0;S<1<<n;S++){
  let k=Array.from({length:n},(_,j)=>(S>>j)&1).reduce((a,b)=>a+b);
  if(k%2===0){let v=pf(S);C[k]+=(k%4?-1n:1n)*v*v;}
 }
 if(String(C)!==String(target))throw Error([n,l,e]);checks++;
}
console.log({checks});
```
