# Smooth third digit and all-order relaxed Pollock grid repair

This continues [Gauss's sharp cap-six first repair](https://github.com/eliottcassidy2000/math/commit/eb7ea8ffc6c4a2563a2bbe7d319f2f61222011a3). Fix the monic lift \(H=L^9+L^5+L+2\) over the ring of integers \(\mathcal O\) of an unramified extension of \(\mathbb Q_3\), with residue size \(Q\). Let \(R=\mathcal O[L]/H\), and take Gauss's \(P,X_0,Y_0,C_2,C_4\). The polynomial map
\[
 G(A,B)=(C_2(X_0+3A)+C_4(Y_0+3B))/3
\]
has fourteen coefficient variables when both corrections have degree at most six. Modulo 3 its linear part has rank eight. Its zero fiber is Gauss's particular pair plus \(((1-L)Z,-(1+L)Z)\) with \(\deg Z\le5\). Let \(\lambda\) return the coefficient of \(L\) modulo \(1+L^2\) in the degree-at-most-eight remainder modulo \(H\); mod 3 it spans the cokernel.

For \(Z=\sum_{i=0}^{5}z_iL^i\), the next obstruction is \(\lambda(G)/3\bmod3\), equal to
\[
 F(Z)=2z_4^2+2z_4+(z_3+1)z_5.
\]
Changing the lifts of the first-digit parameters does not affect the obstruction because \(\lambda\) kills the first linear image mod 3. To compute it, reduce the integral composition sum modulo \(27,H\), divide its coefficients by 9 and apply \(\lambda\); the replay evaluates this equality on \(\mathbb F_3^6\). Taylor expansion shows degree at most two, so interpolation on three values per coordinate identifies the polynomial, also over the residue extensions.

The zero set has \(Q^4(Q+1)\) points: for \(z_3\ne-1\), each \(z_4\) gives exactly one \(z_5\); for \(z_3=-1\), two values \(0,-1\) of \(z_4\) leave \(z_5\) free. The other three coordinates are free. Every zero is smooth: if the three derivatives vanish then \(z_3=-1,z_5=0,z_4=1\), where \(F=1\).

For lifting, choose eight domain coordinates complementary to the first-digit kernel and the eight target rows complementary to the cokernel. Lift the coordinate choices integrally, taking the particular first solution as origin. The eight projected equations have form \(Mu+3P(u,z)=0\) with \(M\) integral invertible, where \(u\) comprises eight coordinates and \(z\) comprises six. Iterating \(u=-3M^{-1}P(u,z)\) converges in the restricted power-series ring and fixes \(u\bmod3=0\). Applying \(\lambda\) to the remaining equation and dividing by 3 gives a restricted power series reducing to \(F\): the correction \(u\) is a multiple of 3 and does not affect this reduction since \(\lambda DG=0\bmod3\). Smoothness now gives an ordinary one-coordinate Hensel lift for every root, with five free coordinates at each new digit. Precisely, each admissible class extends to \(Q^{5(m-2)+6}\) correction pairs modulo \(3^m\) solving \(G=0\bmod3^m\), \(m\ge2\), because the desingularized scalar equation is needed only modulo \(3^{m-1}\). Over \(\mathbb F_3\) the third digit retains 324 of the 729 first repairs, and **all 324 admit lifts to every order**.

The actual chart has cap four and is already obstructed mod 9. This is a result for the relaxed cap-six equations with the chosen monic grid lift, not for arbitrary lifts and not a Pollock proof.

```javascript

const H=[2,1,0,0,0,1,0,0,0,1], mod=(x,m)=>(x%m+m)%m;
function reduce(p,m){let q=p.map(x=>mod(x,m));for(let i=q.length-1;i>=9;i--)for(let j=0;j<9;j++)q[i-9+j]=mod((q[i-9+j]||0)-q[i]*H[j],m);return Array.from({length:9},(_,i)=>q[i]||0);}
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
const sc=(a,k)=>a.map(x=>x*k);
function mul(a,b){let s=Array(a.length+b.length-1).fill(0);a.forEach((u,i)=>b.forEach((v,j)=>s[i+j]+=u*v));return s;}
const P=[1,0,1], L=[1,1], M=[1,-1], X=mul(P,L),Y=mul(P,M), A=[0,2,0,2,2,0,1],B=[1];
const C=(W,j)=>add([2*j],add(sc(W,32259),add(sc(mul(W,W),25),sc(mul(mul(W,W),W),-40))));
function obstruction(c){return mod(c.reduce((s,x,i)=>s+(i%2?x*(((i-1)/2)%2?-1:1):0),0),3);}
function v(Z){const U=add(A,mul(M,Z)),V=add(B,sc(mul(L,Z),-1));
 const p=reduce(add(C(add(X,sc(U,3)),2),C(add(Y,sc(V,3)),4)),27);if(p.some(x=>x%9))throw Error("first digit");
 return obstruction(p.map(x=>x/9));}
const w=z=>mod(2*z[4]**2+2*z[4]+(z[3]+1)*z[5],3);let count=[0,0,0];for(let t=0;t<729;t++){let z=Array.from({length:6},(_,i)=>Math.floor(t/3**i)%3);if(w(z)!==v(z))throw Error("quadratic");count[v(z)]++;}console.log(count);
```
