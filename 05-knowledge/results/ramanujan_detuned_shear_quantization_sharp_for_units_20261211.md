# The detuned shear mesh obstruction is sharp for unit slopes

**PROVED (composite moduli allowed).** For the offsets \(0,D,2D+1,3D\), suppose the four marked unit slopes modulo \(n\) have distinct primitive pencils of integer budget \(T\), with \(D\to\infty\), \(n/D^3\to c\in[0,\infty)\), and \(T\sqrt{D/n}\to11/8\). Then \(c=16\ell^2\) for some positive integer \(\ell\). Conversely **every** such value occurs along an infinite family of even \(D\), with all four slopes units and normalized budget \(11/8+O_\ell(D^{-1})\). There is no assertion here that \(n\) is prime.

Necessity follows from the [exact continuous optimum](ramanujan_irregular_shear_pencil_frame_switch_and_exact_onset_20261211.md): every asymptotically optimal frame has normalized horizontal difference \(h\) with \(Dh\to1/4\). In the integer slope lattice divided by \(\sqrt n\), \(Dh=D^{3/2}\Delta x/\sqrt n\) where \(\Delta x\) is an integer. At a finite positive \(c\), eventually \(\Delta x=\sqrt c/4\) must be a positive integer; if \(c=0\), no such sequence is possible.

## An explicit unit-slope construction

The method parallels [Riemann's equal-gap integer delay construction](riemann_collective_integer_shear_sharp_quadratic_delay_coefficient_20261211.md), but the target here is a specified nonzero limiting mesh point, and both \(D\) and \(n\) grow. Fix \(\ell\ge1\), take \(D=2d\), and put
\[
 X=8\ell d+1,\qquad Y_0=3\ell d+1,\qquad Y_1=-3\ell d+v.
\]
Use basis \(v_0=(X,Y_0),\ v_1=(X+\ell,Y_1-D(X+\ell))\), and define \(n=-\det(v_0,v_1)\). Its horizontal projection is unimodular because \(\gcd(X,X+\ell)=1\). Therefore the lattice is literally \(y\equiv mx\pmod n\) for some \(m\): any lift of horizontal 1 gives \((1,m)\), and the vertical kernel is \(n\mathbb Z\). The four observed vectors \((1-q)v_0+qv_1\), \(q=0,1,2,3\), are primitive and pairwise nonparallel.

For the mark \(r=qD+e_q\), let \(f_q(d)=Y_0+rX,\ g_q(d)=Y_1+(r-D)(X+\ell)\). The slope \(m+r\) is a unit iff \(\gcd(f_q(d),g_q(d))=1\), by taking the vertical projection of the sheared lattice. Choose \(v\) from \(-\ell,-\ell+2,\ldots,-\ell+14\) as follows. For every complex root of any \(f_q\), at most one value of \(v\) makes \(g_q\) vanish there. The \(f_q\)'s are independent of \(v\), and their degrees sum to seven. Thus at least one of the eight choices gives nonzero resultant for every pair. Let \(d\) run through the positive multiples of the product of their absolute resultants. If a prime divides both evaluated polynomials, it divides their resultant (by the Sylvester matrix identity), so \(d\equiv0\) modulo that prime. But at \(d=0\) the anchor ordinates are \((1,v)\) except at \(q=2\), where they are \((2,v+\ell+1)\) with odd second entry. No common prime can occur.

Finally
\[
 n=16\ell^2D^3+O_\ell(D^2),\quad \sqrt{n/D}=4\ell D+O_\ell(1).
\]
The four sheared ordinates, divided by \(\sqrt{n/D}\), tend to \((3/8,-3/8,3/8,-3/8)\) with error \(O_\ell(D^{-1})\): the raw ordinates are \((1-q)Y_0+qY_1+Dq(q-1)\ell+e_q(X+q\ell)\). Every normalized horizontal width is \(1+O_\ell(D^{-1})\). Taking \(T\) to be the largest exact integer width proves the converse. Thus the real frame and the horizontal mesh, once supplemented by the finite unit test above, identify the entire finite-\(c\) set for this detuned bank.

## Replay

Node; 75 BigInt trials verify the resultants, all units, and the squared budget and modulus estimates.

```js
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const trim=a=>{while(a.length>1&&!a.at(-1))a.pop();return a};
function det(a){if(!a.length)return 1n;return a[0].reduce((s,v,i)=>s+(i%2?-1n:1n)*v*det(a.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n)}
function res(f,g){f=trim(f.slice()).reverse();g=trim(g.slice()).reverse();const M=f.length-1,N=g.length-1;
return det([...Array(N)].map((_,i)=>[...Array(i).fill(0n),...f,...Array(N-1-i).fill(0n)]).concat([...Array(M)].map((_,i)=>[...Array(i).fill(0n),...g,...Array(M-1-i).fill(0n)])))}
let checked=0;
for(let l=1n;l<=25n;l++){
 const marks=[[0n,0n],[1n,0n],[2n,1n],[3n,0n]];
 let v,R;
 for(let j=0n;j<8n;j++){
  v=-l+2n*j;R=marks.reduce((P,[q,e])=>P*res([1n+e,3n*l+8n*l*e+2n*q,16n*l*q],[v+e*(1n+l),-3n*l+8n*l*e+2n*(q-1n)*(1n+l),16n*l*(q-1n)]),1n);if(R)break;
 }
 if(!R)throw Error('no resultant');
 for(const mult of [100n,300n,1000n]){
  const d=abs(R)*mult,D=2n*d,X=8n*l*d+1n,Y0=3n*l*d+1n,Y1=-3n*l*d+v;
  const n=D*X*(X+l)+(X+l)*Y0-X*Y1;
  if(gcd(X,X+l)!==1n||n<=0n)throw Error();
  let T=0n;
  for(const [q,e] of marks){
   const off=q*D+e,s=Y0+off*X,t=Y1+(off-D)*(X+l);
   if(gcd(s,t)!==1n)throw Error('not unit');
   const W=X+q*l+abs((1n-q)*s+q*t);if(W>T)T=W;
  }
  // Difference of squared normalized width and (11/8)^2 is O(1/D).
  if(abs(64n*D*T*T-121n*n)*D>500n*n)throw Error('bad width');
  if(abs(n-16n*l*l*D**3n)*D>100n*l*l*D**3n)throw Error('bad modulus');
  checked++;
 }
}
console.log({checked});
```
