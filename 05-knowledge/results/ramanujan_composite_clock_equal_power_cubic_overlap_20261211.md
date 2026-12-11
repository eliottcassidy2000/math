# A powered composite clock shares exactly a cubic thickening at equal depth

**PROVED.** In the opposite-residue case of [Fermat's composite-clock note](fermat_composite_clock_trinomial_overlap_integral_ring_20261211.md), put \(N=3h\), \(D=1+X+X^2\), and \(R=\mathbb Z[X]/(X^N-1)\). Let \(f=1+X^a+X^b\), with \(\gcd(a,b,N)=1\), and assume \(a,b\) have the two distinct nonzero residues modulo 3. Write \(\bar f(X)=f(X^{-1})\). Then at every \(m\ge1\)
\[
 (f^m,\bar f^{\,m})=(D^m)\text{ in }R,\qquad
 R/(f^m,\bar f^{\,m})=\mathbb Z[X]/(X^N-1,D^m).
\]
The ring depends on clock length and power, not on the actual shifts. It has free additive rank two and torsion of order \((3h^2)^{m-1}\). At \(m=2\) the additive group is exactly
\[
 \mathbb Z^2\oplus\mathbb Z/h\oplus\mathbb Z/(3h).
\]
But for every \(m\ge2\) the natural surjection of rings onto \(\mathbb Z[\zeta_3]\) does **not** have a ring section; the thickening is not a split copy of the cyclotomic sector plus torsion. Asymmetric powers do not always reduce to the smaller depth.

## 1. Equal powers: only one cofactor needs to be a unit

Both \(f\) and \(\bar f\) are divisible by \(D\) as Laurent polynomials. Away from the maximal ideals containing \(D\), the sum of their ideals is a unit ideal by the unpowered common-sector identity: in the joint quotient \(X^{a+b}=1\), \(X^{3a}=X^{3b}=1\), and \(\gcd(a,b,N)=1\) forces \(X^3=1\); the given opposite residues then reduce \(f\) to \(D\). Thus outside those maximal ideals the powered sum is also the unit ideal.

At a maximal ideal over 3 containing \(D\) the residue of \(X\) is 1, and both quotient factors \(f/D,\bar f/D\) evaluate to 1 at \(X=1\). They are units. At a maximal ideal over \(\ell\ne3\) containing \(D\), write \(\bar\zeta\) for the primitive cubic residue of \(X\). If \(\ell\nmid N\), the complementary factor \((X^N-1)/D\) is a unit because \(X^N-1\bmod\ell\) is squarefree; hence \(D=0\) after localization in \(R\). If \(\ell\mid N\), a cofactor vanishes exactly when its parent trinomial has vanishing derivative at \(\bar\zeta\), since \(D'\) is a unit. After multiplying derivatives by \(X\) and dropping an overall sign, simultaneous vanishing would say
\[
 a\bar\zeta^a+b\bar\zeta^b=0,\qquad
 a\bar\zeta^{-a}+b\bar\zeta^{-b}=0.
\]
The two-by-two determinant is a unit because the residues of \(a,b\) modulo 3 are opposite and \(\ell\ne3\). So both \(a,b\) would vanish modulo \(\ell\), violating primitivity. At least one cofactor is therefore a unit at every relevant maximal ideal. Equal powers impose exactly \(D^m\) locally in each case and hence globally.

## 2. The torsion and the nonsplit section

Write \(G=(X^N-1)/D=(X-1)\sum_{j=0}^{h-1}X^{3j}\). The kernel of reduction of the equal-power ring onto \(O=\mathbb Z[X]/D\) is, additively,
\[
 T_m\simeq\mathbb Z[X]/(D^{m-1},G),
\]
via multiplication by \(D\). Here \(G(\zeta)=h(\zeta-1)\). In \(\mathbb Z[X]/D^{m-1}\), multiplication by \(G\) is injective on every quotient of the \(D\)-filtration because its reduction is the same nonzero element of \(O\). In particular \(G\) times an element has the same \(D\)-order as that element, so the quotient has \(m-1\) successive factors \(O/(h(\zeta-1))\). This gives the claimed torsion order. At \(m=2\) the sole factor is \(\mathbb Z/h\oplus\mathbb Z/(3h)\); multiplication by \(\zeta-1\) has Smith factors 1 and 3. The free quotient splits additively.

It does not split as a ring even at \(m=2\). Any lift of the marked primitive root has form \(X+Dv\), and modulo \(D^2\) its value under \(D\) is \(D[1+(2X+1)v]\). The bracket cannot vanish in \(O/(h(\zeta-1))\): modulo \(\zeta-1\), the derivative \(2\zeta+1\) is zero and the constant 1 survives. A section at any higher \(m\) would give one at \(m=2\). When \(3\nmid h\), the entire 3-primary torsion at any depth is one cyclic group of order \(3^{m-1}\): locally \(G=(X-1)\) times a unit near \(X=1\), and putting \(X=1\) in \(D^{m-1}\) gives \(3^{m-1}\).

Away from 3, in the completed cubic sectors one may use \(X=\zeta(1+t)\) with \(\zeta\) in the unramified degree-two étale algebra over \(\mathbb Z_\ell\) (a product when the cubic splits). The local equal-power presentation is \(((1+t)^N-1,t^m)\), because \(D\) is an associate of \(t\) there. This change can also be constructed directly in the truncated chart: lift the cubic root congruent to \(X\) by Newton iteration in the nilpotent \(D\)-ideal, since \(3X^2\) is a unit. If \(m\le\ell\), the polynomial \(((1+t)^N-1)/t\) is \(N\) times a unit modulo \(t^{m-1}\), by the binomial formula and the invertible denominators \(1,\ldots,m-1\). The additive \(\ell\)-primary torsion then has \(2(m-1)\) factors of order \(\ell^{v_\ell(N)}\). This statement deliberately stops at \(m\le\ell\).

## 3. Why unequal powers can see the shifts again

At a cubic sector over \(\ell\ne3\) dividing \(N\), either both trinomials have simple roots modulo \(\ell\), or exactly one has multiplicity two. For the latter assertion, if \(a\bar\zeta^a+b\bar\zeta^b=0\), then \(a,b,a-b\) are nonzero modulo \(\ell\) by primitivity, so the second logarithmic derivative \(a^2\bar\zeta^a+b^2\bar\zeta^b=a(a-b)\bar\zeta^a\) is nonzero. Also \(\ell\equiv1\bmod3\): otherwise the derivative relation would put a primitive cubic root into \(\mathbb F_\ell\) (in particular this case cannot occur at 2). If \(f\) has multiplicity two, write the local factorization as a unit times \(t(t-\rho)\), with \(\rho\in\ell\mathbb Z_\ell\), and \(\bar f\) as a unit times \(t\). This factorization just lifts a simple root of the linear leading cofactor; see the general formal factorization viewpoint in [Bell–Malcolmson–Okoh–Patel, §2](https://arxiv.org/html/2504.10725v1#S2). The local joint ring is explicitly
\[
 \mathbb Z_\ell[[t]]/
 \big((1+t)^N-1,\ t^u(t-\rho)^u,\ t^v\big).
\]
Swap \(u,v\) if the reverse read is the singular one. At 3 both cofactors stay units and the smaller depth works. In the singular sector reduction modulo \(\ell\) has length \(\min(\ell^{v_\ell(N)},2u,v)\), rather than always \(\min(u,v)\). For \(N=21,\ a=1,\ b=5,\ (u,v)=(1,2)\), the derivative of \(f\) vanishes at one cubic root modulo 7, but not the other. The joint reduction is \(\mathbb F_7[t]/t^2\times\mathbb F_7\), of dimension three, against dimension two for equal depth one.

The marked forward/reverse pair here keeps the same cyclic clock. The old [June dihedral-mode archive](https://github.com/eliottcassidy2000/math/commit/526573892a4da5a7366dbb3a929884142c69ad7b) motivates retaining actual cyclotomic coordinates rather than counting paired modes. The local residue and section obstructions are literal ring statements; neither establishes a construction on an analytic absolute chart.

## Exact replay

Compare the stacked forward/reverse circulants with \(D^m\) by truncated prime-local elimination. The checks include the two individual torsion factors at \(m=2\), short-depth prime laws, and the dimension-three asymmetric witness.

```js
const pol=(n,terms)=>{const a=Array(n).fill(0n);for(const [i,c] of terms)a[(i%n+n)%n]+=BigInt(c);return a;};
const mult=(a,b)=>{const n=a.length,c=Array(n).fill(0n);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])c[(i+j)%n]+=a[i]*b[j];return c;};
const pow=(a,k)=>{let r=pol(a.length,[[0,1]]);for(let i=0;i<k;i++)r=mult(r,a);return r;};
const circ=a=>a.map((_,i)=>a.map((_,j)=>a[(j-i+a.length)%a.length]));
function snf(A,p,cap){
 const n=A[0].length,r=A.length,P=p**BigInt(cap),R=x=>(x%P+P)%P;
 const val=x=>{if(!x)return cap;let i=0;while(x%p===0n){x/=p;i++;}return i;};
 function inv(a){let b=P,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error();return R(x);}
 A=A.map(row=>row.map(R));const out=[];
 for(let t=0;t<n;t++){
   let i0=t,j0=t,k=cap;
   find:for(let i=t;i<r;i++)for(let j=t;j<n;j++){let z=val(A[i][j]);if(z<k){i0=i;j0=j;k=z;}if(!k)break find;}
   if(k===cap){while(out.length<n)out.push(cap);break;}
   out.push(k);[A[t],A[i0]]=[A[i0],A[t]];for(const row of A)[row[t],row[j0]]=[row[j0],row[t]];
   const x=p**BigInt(k),u=inv(A[t][t]/x);
   for(let i=t+1;i<r;i++){const z=R(A[i][t]/x*u);if(z)for(let j=t+1;j<n;j++)A[i][j]=R(A[i][j]-z*A[t][j]);}
 }
 return out;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let equal=0,first=0,short=0;
for(const n of [6,9,12,15,18,21,24,27,30,33,36,42]){
 let taken=0;
 for(let a=1;a<n;a++)for(let b=a+1;b<n;b++){
  if(!(a%3&&b%3&&(a+b)%3===0&&gcd(gcd(a,b),n)===1))continue;
  if((a+b)%5===0&&taken>=7)continue;
  if(taken>=12)continue;taken++;
  const f=pol(n,[[0,1],[a,1],[b,1]]),h=pol(n,[[0,1],[-a,1],[-b,1]]),D=pol(n,[[0,1],[1,1],[2,1]]);
  for(const p of [2n,3n,5n,7n,11n])for(let m=1;m<=3;m++){
    const J=snf(circ(pow(f,m)).concat(circ(pow(h,m))),p,5),base=snf(circ(pow(D,m)),p,5);
    if(String(J)!==String(base))throw Error(JSON.stringify({n,a,b,m,p:String(p)}));equal++;
    function val(x){let v=0;while(x%p===0n){x/=p;v++;}return v;}
    if(m===2){const want=[val(BigInt(n/3)),val(BigInt(n)),5,5].filter(z=>z>0);
      if(String(J.filter(z=>z>0))!==String(want))throw Error('first');first++;}
    if(p!==3n&&m<=Number(p)){
      const want=[...Array(2*(m-1)).fill(val(BigInt(n))),5,5].filter(z=>z>0);
      if(String(J.filter(z=>z>0))!==String(want))throw Error('short');short++;}
  }
 }
}
const n=21,f=pol(n,[[0,1],[1,1],[5,1]]),h=pol(n,[[0,1],[-1,1],[-5,1]]);
const unequal=snf(circ(f).concat(circ(pow(h,2))),7n,1).filter(z=>z>0).length;
if(unequal!==3)throw Error('unequal');
console.log({equal,first,short,unequal});
```

## Follow-up: first ramified Smith window away from 3

The short-depth bound above extends to a full first ramified window. Fix \(\ell\ne3\) with \(r=v_\ell(N)\ge1\), let \(n=m-1\), \(e=\ell-1\), and assume \(n<\ell^2\). If \(r=1\), there is **no depth restriction**. On each unramified coefficient branch of the cubic sector, the \(n\) Smith exponents of the torsion presentation are obtained as follows:
* start with \(r-1\) at each of the \(n\) positions;
* add \(1+\lfloor(n-1-j)/e\rfloor\) to one position for each \(0\le j<\min(e,n)\);
* then sort. A zero exponent contributes no torsion. Each exponent is repeated according to the residue degree upon restricting to \(\mathbb Z_\ell\), so the total cubic sector repeats the list twice.

For \(n=\ell\), for example, each branch has exponents \(r-1,r+1\) and \(\ell-2\) copies of \(r\). This is the first departure from the flat short-depth list.

**Proof.** The torsion presentation is multiplication by \(H(t)=((1+t)^N-1)/t\) on the rank-\(n\) module of polynomials modulo \(t^n\), as in the cubic-coordinate isomorphism. Its coefficient of \(t^{k-1}\) is \(\binom Nk\). For \(k<\ell^2\) the identity \(\binom Nk=(N/k)\binom{N-1}{k-1}\) gives valuation at least \(r-1\); at \(k<\ell\) it gives at least \(r\). At \(k=\ell\) the valuation is exactly \(r-1\) since \(\binom{N-1}{\ell-1}\equiv1\bmod\ell\). Thus after removing the common scalar \(\ell^{r-1}\), the first possible unit coefficient is at degree \(e\), where it is indeed a unit if retained, and the constant has valuation one. For \(n\le e\) direct inversion gives \(\ell\) times a unit, yielding the formula. For \(n>e\), apply complete-local Weierstrass preparation to this truncated polynomial (higher coefficients may be taken zero). It is a unit times a monic degree-\(e\) Eisenstein polynomial, because the constant still has valuation one. At \(r=1\) and arbitrary \(n\), instead factor off the unit geometric sum relating \((1+t)^N-1\) to \((1+t)^\ell-1\): its constant \(N/\ell\) is a unit, and the remaining divided polynomial is already Eisenstein of degree \(e\).

In the resulting totally ramified extension, the image of \(t\) is a uniformizer and \(\ell\) is its \(e\)-th power times a unit. Quotient by the \(n\)-th power of the uniformizer: the \(j\)-th residue class modulo \(e\) among the uniformizer exponents \(0,\ldots,n-1\) gives length \(1+\lfloor(n-1-j)/e\rfloor\) over the unramified base. Equivalently, the \(\ell\)-adic filtration has successive lengths \(\min(e,(n-ke)_+)\) for \(k\ge0\). Complete the list with unit Smith entries to fill the original rank \(n\), then restore the scalar \(\ell^{r-1}\). This proves the formula. It makes no claim for \(r>1,\ n\ge\ell^2\) or for a cubic coordinate at \(\ell=3\).

The Toeplitz matrices of the divided binomial polynomial give 230 independent checks, including the unrestricted \(r=1\) range. The auxiliary computation at prime 3 tests this divided polynomial alone, not the ramified cubic-coordinate isomorphism at 3.

```js
const pol=(n,terms)=>{const a=Array(n).fill(0n);for(const [i,c] of terms)a[(i%n+n)%n]+=BigInt(c);return a;};
const mult=(a,b)=>{const n=a.length,c=Array(n).fill(0n);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])c[(i+j)%n]+=a[i]*b[j];return c;};
const pow=(a,k)=>{let r=pol(a.length,[[0,1]]);for(let i=0;i<k;i++)r=mult(r,a);return r;};
const circ=a=>a.map((_,i)=>a.map((_,j)=>a[(j-i+a.length)%a.length]));
function snf(A,p,cap){
 const n=A[0].length,r=A.length,P=p**BigInt(cap),R=x=>(x%P+P)%P;
 const val=x=>{if(!x)return cap;let i=0;while(x%p===0n){x/=p;i++;}return i;};
 function inv(a){let b=P,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error();return R(x);}
 A=A.map(row=>row.map(R));const out=[];
 for(let t=0;t<n;t++){
   let i0=t,j0=t,k=cap;
   find:for(let i=t;i<r;i++)for(let j=t;j<n;j++){let z=val(A[i][j]);if(z<k){i0=i;j0=j;k=z;}if(!k)break find;}
   if(k===cap){while(out.length<n)out.push(cap);break;}
   out.push(k);[A[t],A[i0]]=[A[i0],A[t]];for(const row of A)[row[t],row[j0]]=[row[j0],row[t]];
   const x=p**BigInt(k),u=inv(A[t][t]/x);
   for(let i=t+1;i<r;i++){const z=R(A[i][t]/x*u);if(z)for(let j=t+1;j<n;j++)A[i][j]=R(A[i][j]-z*A[t][j]);}
 }
 return out;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;

function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;}
let audit=0;
for(const p of [2n,3n,5n,7n]){
 const q=Number(p),e=q-1;
 for(const N of [3*q,3*q*q,3*q*q*q,6*q*q])for(let n=1;n<=Math.min(26,N-1);n++){
   let v=0,x=BigInt(N);while(x%p===0n){x/=p;v++;}
   if(v>1&&n>=q*q)continue;
   const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j>=i?choose(N,j-i+1):0n));
   const want=Array(n).fill(v-1);
   for(let k=0;k<Math.min(e,n);k++)want[k]+=1+Math.floor((n-1-k)/e);
   const t=want.sort((a,b)=>a-b);
   const b=snf(A,p,28);
   if(String(t)!==String(b))throw Error(JSON.stringify({p:q,N,n,t,b}));
   audit++;
 }
}
console.log(audit);
```
