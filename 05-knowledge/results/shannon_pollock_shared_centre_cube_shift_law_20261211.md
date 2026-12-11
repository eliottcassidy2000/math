# Exact shifted five-cube collision law at a shared unit centre

December 11, 2026. This extends [Lagrange's zero-shift law](lagrange_pollock_cube_shared_centre_collision_laws_20261211.md); compare the independent [higher coincident moments](pollock_shared_centre_multimark_collision_moments_20261211.md). Use that same model: \(X=w^3+6mK\), where \(m\) is a fixed unit, \(w\) is Haar and \(K\) is an independent unweighted local two-square norm draw. In two copies the shift from the common centre \(4m^3\) cancels. This is a law for independent local draws, not for correlated integer norm indicators.

Write \(R_p(t)=\lim_h p^h\Pr(X_1-X_2\equiv t\bmod p^h)\). In particular,
\[
 R_2(t)=1\quad(v_2(t)<2),\qquad R_2(t)=3/4\quad(v_2(t)=2).
\]
For a unit shift at \(3\), the answer depends on an actual mod-nine digit:
\[
 R_3(t)=
 \begin{cases}
 10/9 & t\equiv\pm1\pmod9,\\
 1 & t\equiv\pm2\pmod9,\\
 8/9 & t\equiv\pm4\pmod9.
 \end{cases}
\]
Here \(t\mapsto R_p(t)\) is independent of the shared unit \(m\). For \(p=3\), the law of the norm draw is unit invariant. For \(p=2\), multiplication by any unit preserves the distribution of the cube term, so changing \(m\) just scales the shift by a unit; the formula below depends only on valuation at \(2\).

## Scale decomposition

Let \(f\) be the density for one draw, write \(g=f-1\) for its centered version, and normalize \(m=1\). Set \((s,b,a)=(3,5,1/2)\) at \(2\), and \((6,6,1/9)\) at \(3\). The full density is bounded: peel off the event \(p^{s/3}\mid w,\ p^s\mid K\) to get a finite step boundary plus a geometric copy of the original density, with factor \(a\) in density. Subtract the constant \(1\) to obtain
\[
 g(x)=\psi_p(x)+a\,1_{p^s\mid x}g(x/p^s),
\]
where \(\psi_p\) is constant modulo \(p^b\) and has mean zero. At \(3\), \(\psi_3\) is exactly \(f_6-1\), where \(f_6\) denotes the conditional density on residues modulo \(3^6\). To see this at the zero residue, the complementary event that can reach \(3^6\mathbf Z_3\) requires \(v_3(w)=1,\ v_3(K)=2\). The two valuation-three terms cancel modulo the next digit with conditional chance \(1/2\), and are Haar within the canceled class since the norm unit is Haar. The boundary density on the whole deep ball is therefore
\[
 3^4\cdot(2/9)\cdot(8/81)\cdot(1/2)=8/9.
\]
Adding the scaled average \(1/9\) at the zero residue gives density one, so the centered boundary vanishes there.

At \(2\) the centered boundary is explicit:
\[
 \psi_2=-1_{x\equiv2(8)}+1_{x\equiv6(8)}
        -\tfrac12\,1_{x\equiv8(32)}
        +\tfrac12\,1_{x\equiv24(32)}.
\]
For odd targets cubing is a bijection on units, so the density is \(1\). For valuation one, \(w\) must be even and \(6K\) has one allowed unit class mod \(4\), giving densities \(0,2\). For valuation two, \(w^3\) toggles the bit at \(8\) with conditional probability \(1/2\), giving the density \(1\) in both classes. In the deep ball the only boundary is \(v_2(6K)=3\): if \(v_2(w)=1\) it produces uniform density \(1/2\) on \(16\mathbf Z_2\); otherwise it gives density \(1\) on \(24\bmod32\). Subtracting \(1-a=1/2\) on the deep ball gives the last two terms displayed. In particular \(\psi_2=f_5-1\), and its conditional average on mod \(4\) is zero.

At \(3\), the Fourier support of \(\psi_3\) is in conductors of depths \(1,\ldots,6\). At \(2\), the two displayed differences occupy exactly depths \(3\) and \(5\); each cancels on the preceding depth. Dilation and extension by zero, \(\psi(x)\mapsto 1_{p^s\mid x}\psi(x/p^s)\), shifts these depths by exactly \(s\). One way to verify this is to restrict additive characters to the scaled ball: the conductor drops by \(s\), and characters of conductor at most \(p^s\) see only the mean zero. Thus distinct terms of the geometric expansion of \(g\) are orthogonal **even after any translate**, not just for zero shift. This also holds after conditional averaging on mod \(p^h\).

## The entire shift kernel

Set \(K_p(t)=\int\psi_p(x)\psi_p(x+t)\,dx\). Orthogonality between scales gives
\[
 R_p(t)=1+\sum_{\substack{j\ge0\\ p^{sj}\mid t}}
         (p^{-s}a^2)^j\,K_p(t/p^{sj}).
\]
Each term is zero if its two support balls do not meet. In particular at a nonzero shift this is a finite sum. It is already exact at finite precision \(h\ge s\lfloor v_p(t)/s\rfloor+b\), because all contributing levels are resolved and the deeper levels have disjoint supports even after conditional averaging. At zero shift it gives a geometric series, recovering \(79/62\) and \(151/121\).

For \(2\), the values of \(K_2\) at valuations \(0,1,2,3,4,\ge5\) are
\[
 (0,\ 0,\ -1/4,\ 1/4,\ 15/64,\ 17/64).
\]
This follows either from the displayed boundary function or by separately convolving its two different conductor differences. For \(3\) the exact finite kernel is below. In the rows with three entries the column is the normalized unit \(t/3^{v_3(t)}\) in \(\{\pm1,\pm2,\pm4\}\bmod9\), in that order.

| \(v_3(t)\) | \(K_3(t)\) |
|---:|---|
| 0 | \(1/9,\ 0,\ -1/9\) |
| 1 | \(-1/9\) |
| 2 | \(17/81\) |
| 3 | \(541/2187,\ 20/81,\ 539/2187\) |
| 4 | \(539/2187\) |
| 5 | \(4877/19683\) |
| \(\ge6\) | \(4880/19683\) |

For \(v_p(t)\ge b\), it follows that \(R_p(0)-R_p(t)=p^{-s}a^2[R_p(0)-R_p(t/p^s)]\). The small-shift loss thus has exponent \(5/3\), with a finite periodic and unit-dependent coefficient. The same orthogonal bands that controlled the depth correction at zero now give the entire lag kernel.

## Exact boundary table replay

The weights for the two-square norm law are as in Lagrange's replay. The following directly verifies every residue in the two base kernels. It also checks the deeper-shift stabilization on representative residues.

~~~javascript

const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const F=(n,d)=>{let t=gcd(n,d);return [n/t,d/t]};
const A=([a,b],[c,d])=>F(a*d+b*c,b*d),D=([a,b],[c,d])=>F(a*d-b*c,b*d),M=([a,b],[c,d])=>F(a*c,b*d);
const B=([a,b],[c,d])=>F(a*d,b*c);
function distribution(h,p){
 if(h===0)return [[1],1n];const n=p**h,W=Array(n).fill(0),U=Array(n).fill(0),V=Array(n).fill(0);
 for(let w=0;w<n;w++)W[w*w*w%n]++;
 for(let k=0;k<n;k++){let j=0,u=k;while(u&&u%p===0){j++;u/=p;}const wt=p===2?(!k||j===h-1?1:u%4===1?2:0):(k===0?(h%2?1:3):(j%2?0:4));U[6*k%n]+=wt;}
 for(let i=0;i<n;i++)if(U[i])for(let j=0;j<n;j++)if(W[j])V[(i+j)%n]+=U[i]*W[j];
 return [V,BigInt((p===3?3:1)*n)];
}
function I(h,p,j){const [V,D]=distribution(h,p);let u=0n;for(const v of V)u+=(BigInt(v)-D)**BigInt(j);
 return F(u,D**BigInt(j)*BigInt(V.length));}
function choose(n,j){let b=1n;for(let i=1;i<=j;i++)b=b*BigInt(n+1-i)/BigInt(i);return b;}

function xc(p,h,t) {
 const [V,Z]=distribution(h,p),n=V.length; let u=0n;
 t=(t%n+n)%n;
 for(let i=0;i<n;i++)u+=(BigInt(V[i])-Z)*(BigInt(V[(i+t)%n])-Z);
 return F(u,Z*Z*BigInt(n));
}
function val(p,t){
 if(!t)return Infinity;let j=0;while(t%p===0){j++;t/=p;}return j;
}
function K(p,t){
 const v=val(p,t);
 if(p===2)return [[0n,1n],[0n,1n],[-1n,4n],[1n,4n],[15n,64n],[17n,64n]][Math.min(v,5)];
 if(v===0||v===3){
   const w=Math.abs(t/3**v)%9,j=[1,2,4].indexOf(Math.min(w,9-w));
   return (v===0?[[1n,9n],[0n,1n],[-1n,9n]]:[[541n,2187n],[20n,81n],[539n,2187n]])[j];
 }
 return ({1:[-1n,9n],2:[17n,81n],4:[539n,2187n],5:[4877n,19683n],6:[4880n,19683n]})[Math.min(v,6)];
}
for(const [p,b] of [[2,5],[3,6]]){
 const [V,Z]=distribution(b,p),n=V.length;
 for(let t=0;t<n;t++){let u=0n;for(let i=0;i<n;i++)u+=(BigInt(V[i])-Z)*(BigInt(V[(i+t)%n])-Z);
  if(String(F(u,Z*Z*BigInt(n)))!==String(K(p,t)))throw Error([p,t]);}
}
for(const [p,s,b,T] of [[2,3,5,[1,4,8,16,32]],[3,6,6,[1,2,4,27,243,729]]]){
 for(const orig of T){let t=orig;const h=b+s*Math.floor(val(p,t)/s);if(h>9)continue;
  let u=[0n,1n],c=[1n,1n];for(;;){u=A(u,M(c,K(p,t)));if(t%p**s)break;t/=p**s;c=M(c,[1n,BigInt(p)**BigInt(5*s/3)]);}
  if(String(u)!==String(xc(p,h,orig)))throw Error([p,h,orig,String(u)]);
 }
}

~~~
