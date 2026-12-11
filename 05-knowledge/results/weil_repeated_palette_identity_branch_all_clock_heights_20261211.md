# The coupled identity branch of a repeated palette at every clock height

2026-12-11. [Kaczynski's first higher repeated-palette layer](https://github.com/eliottcassidy2000/math/commit/cb9ac1cf3e61041a4c8e94e68ec99d62670838e6) leaves the coupled identity branch at higher clock powers. It has an all-depth scalar index recursion, generalizing the [ramified cubic common thickening](https://github.com/eliottcassidy2000/math/commit/95adb75faf6eb3ff81db7c065a013e20ce5f900a) by changing the number of omitted low layers and the weight of the multiplier.

On an \(m\)-clock take \(S_t(q)^u\), where \(S_d(q)=1+\cdots+q^{d-1}\). Write \(d=(m,t),\ n=m/d,\ \beta=v_p(d)\ge1,\ \nu=v_p(n),\ k=u-1\). The free part \(d-1\) and the nonidentity sectors are separate; below is the finite identity-chart Smith group. Put
\[
 a=p^\beta-1,\quad e_i=(p-1)p^{\beta+i-1},\quad b_i=p^{\beta+i-1}-a .
\]
For \(s\le0\) let \(J_i(s)=0\); for \(s>0\) define
\[
 J_0(s)=(s-\beta k)_+,\qquad
 J_i(s)=J_{i-1}(s-1)+(s e_i-ak+b_i)_+ .
\]
Then the number of factors of exponent at least \(s\ge1\) is
\[
 (p^{\beta+\nu}-p^\beta+1)-J_\nu(s)+J_\nu(s-1).
\]
For \(k\ge1\) the top exponent is \(\beta k+\nu\) and the sum of exponents is \(k(\nu a+\beta)\). For example at \(p=3,\beta=2,\nu=2,k=7\), the list is 37 ones, 17 fours, one five and one sixteen (meaning exponents of 3). This includes the dyadic prime and is not restricted to the square-zero or one-early-layer range.

## The identity chart

Factor \(q^m-1=S_d(q)H\) and \(S_t(q)=S_d(q)S_{t/d}(q^d)\), with \(H=(q-1)S_n(q^d)\). Multiplication by the monic \(S_d(q)\) identifies the saturated ideal it generates with \(\mathbb Z[q]/H\); its free quotient is \(\mathbb Z[q]/S_d(q)\). The relevant image inside is multiplication by \(S_d^k S_{t/d}(q^d)^u\). At \(\nu\ge1\) the latter geometric sum is a unit near \(q=1\), since \((n,t/d)=1\). For \(\nu=0\) the torsion from this \(p\)-component may additionally include the scalar \(S_{t/d}(1)^u=(t/d)^u\); the displayed formula in that case describes the \(S_d^k\) factor alone (and is the full identity part when \(p\nmid t/d\)).

Near \(q=1\) write \(X=q^{d/p^\beta}=1+T\), a formal change of coordinates with unit derivative. Then \(S_d(q)\) is a unit times \(A=S_{p^\beta}(X)\). The prime-to-\(p\) part of \(n\) also factors out as a unit, so \(H\) is a unit times
\[
 G_\nu=T\prod_{i=1}^{\nu}\Phi_{p^{\beta+i}}(1+T).
\]
Thus the finite group in the theorem is the cokernel of multiplication by \(A^k\) on \(\mathbb Z_p[T]/G_\nu\). At \(\nu=0\), \(G_0=T\) and \(A(0)=p^\beta\). For stage \(i\), the top DVR has uniformizer \(T\), \(T\)-valuation \(e_i\) for \(p\), and valuation \(a\) for \(A\), by writing \(A=((1+T)^{p^\beta}-1)/T\). It glues to the lower ring over \(\mathbb F_p[T]/T^{b_i}\): the top cyclotomic factor is \(p\) in the lower ring, its lower polynomial is monic of degree \(b_i<e_i\) with other coefficients divisible by \(p\), and the two monic factor ideals intersect in their product.

## Weighted gluing argument

Give \(T\) weight 1 and \(A\) weight \(a\). In the lower ring a monomial \(T^u A^v/p\) of weight \(w=u+av\ge b_i\) is integral. Its residue on the seam has order at least \(\max(0,w-e')\), where \(e'=e_{i-1}\) for \(i\ge2\) and \(e'=a\) for \(i=1\). Indeed, at \(i=1\) use \(T=0,\ A(0)=p^\beta\). At higher \(i\), the first term of \((G_{i-1}-T^{b_i})/p\bmod p\) is in degree \(b_i-e'\), by taking the constant \(p\) in the largest lower Eisenstein factor and the leading terms in the others. Expand \(A=T^a+pV\). After dividing by \(p\), the possible extra term \(v T^{w-a}V\) cannot lower the order below \(w-e'\). More generally if \(w\ge s(b_i+a-1)\), partition into \(s\) packets greedily just past weight \(b_i\), at cost at most \(b_i+a-1\) each. This proves integrality after division by \(p^s\), with residue order at least \(\max(0,w-se')\). In particular this applies throughout weight \(w\ge se_i\).

Let \(J_i(s)\) be the base-\(p\) index of inputs whose \(A^k\)-output is divisible by \(p^s\). If \(ak\ge se_i\), both normalized multipliers are integral and their orders on the seam differ: above the order is \(ak-se_i\), below it is at least \(ak-se'>ak-se_i\). Thus agreement costs exactly \((b_i-ak+se_i)_+\) common residue digits, and \(J_{i-1}(s-1)=0\). If \(ak<se_i\), the upper input is \(T^{se_i-ak}z\), with normalized output \(Uz\) for a top unit \(U\). For a lower input \(x\) to match both before and after multiplication, its residue must satisfy
\[
 \bar x=\bar U^{-1}\overline{(T^{se_i-ak}A^k/p^s)x}.
\]
The normalized scalar on the lower ring is integral with residue of positive order, so the equation forces \(x\in pA_{\mathrm{lower}}\). Its index cost is \(b_i+J_{i-1}(s-1)\); the top input costs \(se_i-ak\) plus \(b_i\) digits for the determined residue of \(z\). Subtract the index \(b_i\) of the pullback. This gives the recurrence. Reading differences of \(\sum_j(s-\alpha_j)_+\) gives the Smith counts. The total length follows by the determinant on the separated rational branches. For the largest exponent, as one descends the recurrence from \(s=\beta k+\nu\), the \(i\)-th term sees \(s_i=\beta k+i\) and \((s_i-1)e_i\ge ak\), so its two adjacent values differ by \(e_i\) and it contributes no factor at that threshold. Exactly the base scalar remains, and it disappears at the next threshold.

## Three archive tests

1. [The two OU clocks](https://github.com/eliottcassidy2000/math/commit/7312d5a9ec2cb09682a8db6b87b7e536b78b1008) suggested keeping the clock height and observable power independent. Here their thresholds involve \(se_i\) versus \(ak\), not a single combined height.
2. [September decoder gcd transport](https://github.com/eliottcassidy2000/math/commit/74f40fc11f0efb92af351be15aa1d845ddc26707) suggested taking out the prime-to-\(p\) part by a unit coordinate change before counting losses.
3. [Quadratic evaluation determinants](https://github.com/eliottcassidy2000/math/commit/b17b69aee19508d87c76cdc4e6c140c0b6cccc81) suggested separating the determinant from the actual Smith list. The separated branches give the total length immediately but not the individual exponents; the pullback provides that extra information.

## Replay

Compare every exponent with direct modular Smith reduction of multiplication by \(H\) modulo \(A^k\) on 261 base matrices and the displayed example. This is an integral palette computation, not a global shtuka construction.

```javascript
const assert=x=>{if(!x)throw Error("palette Smith")};
function coeff(n){const a=[1n];for(let j=1;j<=n;j++)a.push(a[j-1]*BigInt(n-j+1)/BigInt(j));return a;}
function mul(A,B){const f=Array(A.length+B.length-1).fill(0n);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)f[i+j]+=A[i]*B[j];return f;}
function test(p0,beta,nu,k){
 const p=BigInt(p0),a=p0**beta-1,e=(a+1)*(p0**nu-1)+1;
 let F=[1n];const A=coeff(a+1).slice(1);for(let i=0;i<k;i++)F=mul(F,A);
 const m=F.length-1,cap=nu*m+beta*k+2,Q=p**BigInt(cap),mod=x=>(x%Q+Q)%Q;
 let h=Array(e+1).fill(0n);
 for(let i=0;i<p0**nu;i++)coeff(i*(a+1)).forEach((c,j)=>h[j+1]+=c);
 for(let i=h.length-1;i>=m;i--)for(let j=0;j<m;j++)h[i-m+j]=mod(h[i-m+j]-h[i]*F[j]);
 h=Array.from({length:m},(_,i)=>mod(h[i]??0n));
 const cols=[];
 for(let i=0;i<m;i++){cols.push(h);const x=h[m-1];h=[0n,...h.slice(0,-1)].map((c,j)=>mod(c-x*F[j]));}
 const M=cols.map((_,i)=>cols.map(h=>h[i])),out=[];
 const val=x=>{if(!x)return cap;let j=0;while(x%p===0n){x/=p;j++;}return j;};
 const inv=(x,q)=>{let y=q,u=1n,v=0n;while(y){let t=x/y;[x,y]=[y,x-t*y];[u,v]=[v,u-t*v];}return (u%q+q)%q;};
 for(let t=0;t<m;t++){
   let I=t,J=t,b=cap;
   for(let i=t;i<m;i++)for(let j=t;j<m;j++){let w=val(M[i][j]);if(w<b){I=i;J=j;b=w;}}
   assert(b<cap);out.push(b);
   [M[t],M[I]]=[M[I],M[t]];for(const row of M)[row[t],row[J]]=[row[J],row[t]];
   const h=p**BigInt(b),u=inv(M[t][t]/h,Q/h);
   for(let i=t+1;i<m;i++){const c=(M[i][t]/h*u)%(Q/h);if(c)for(let j=t+1;j<m;j++)M[i][j]=mod(M[i][j]-c*M[t][j]);}
 }
 function J(i,s){
   if(s<=0)return 0;
   if(i===0)return Math.max(0,s-beta*k);
   const z=p0**(beta+i-1);
   return J(i-1,s-1)+Math.max(0,s*z*(p0-1)-a*k+z-a);
 }
 assert(out.reduce((s,i)=>s+i,0)===nu*m+beta*k);
 assert(Math.max(...out)===beta*k+nu);
 for(let s=1;s<=cap;s++)assert(out.filter(x=>x>=s).length===e-J(nu,s)+J(nu,s-1));
 return out;
}
let count=0;
for(const p of [2,3,5,7])for(let b=1;b<=3;b++)for(let nu=0;nu<=4;nu++)
for(const k of [1,2,3,4,5,6,8,11,16,20]){
 if((p**b-1)*k>56||p**(b+nu)>390)continue;
 test(p,b,nu,k);count++;
}
const example=test(3,2,2,7);assert(count===261);
```
