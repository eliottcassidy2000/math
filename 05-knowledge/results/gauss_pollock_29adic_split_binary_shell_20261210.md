# Exact 29-adic density at the octahedral–icosahedral seam

This follows [the mixed-pair collision-conic theorem](gauss_pollock_exact_all_moduli_platonic_pair_basis_20261210.md) and [Euler's mixed-shape calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796933988628779). At the reducible residue \(n\equiv27\pmod {29}\), the binary local factor is **unbounded**, not just a near-doubling. There are precisely two thin target classes, \(114,665\bmod841\), in which a singular ball contributes. Its extra density grows linearly with the number of coincident 29-adic digits after that. This is not a global representation theorem.

## The two critical branches

Use
\[
O(x)=(2/3)x^3+x/3,\qquad I(y+1/3)=(5/2)y^3+y/6+4/27.
\]
Let \(p=29\), \(c=4/27\), and choose the Hensel roots
\[
\alpha^2=-1/6,\quad \alpha\equiv13\bmod p,\qquad
\beta^2=-1/45,\quad \beta\equiv3\bmod p.
\]
For \(n\equiv c\bmod p\) there are two singular points in the residual fiber, at \(\pm(\alpha,\beta)\); the two opposite-sign pairings have another critical value modulo \(p\). Their actual critical targets in \(\mathbb Z_{29}\) are
\[
\nu_\pm=c\pm(2\alpha+\beta)/9.
\]
Since \((\alpha/3)^2-(\beta/6)^2=-29/1620\) and the difference of the two summands is a unit, the two targets split at exactly precision \(p^2\). Lifting the two roots once gives \(\alpha=303,\ \beta=612\bmod841\), hence \(\nu_+=665,\ \nu_-=114\bmod841\). Neither critical target is rational: the two square roots generate different quadratic fields over \(\mathbb Q\), and an automorphism of their compositum can change one sign without changing the other.

The smooth count is 55 modulo \(p\). One can check it directly or use the reducible chart \((x+y)(x^2-xy+y^2+a)=0\). The line gives \(p\) points, the nonzero conic \(p-\chi_p(-3)=p+1\), their intersection has size two, and precisely those two points are singular. Thus the normalized smooth contribution is \(55/29\) at every level.

## Split binary form and density

Expand in a singular ball \(x=\alpha+pu,\ y=\beta+pv\), with simultaneous negatives for the other ball. The linear terms vanish. The standard unit-root changes \(u\mapsto u\sqrt{1+pu/(3\alpha)}\) and its analogue for \(v\) absorb the cubic terms and preserve Haar measure, since they reduce to the identity with unit derivative. After dividing by \(p^2\), what remains is
\[
Q(u,v)=2\alpha u^2+(15/2)\beta v^2=(n-\nu_+)/p^2
\]
or its opposite-sign version. The negative determinant is \(-15\alpha\beta\equiv24\bmod29\), a nonzero square. Thus an invertible integral linear change turns \(Q\) into the split form \(UV\). This singular ball contributes nothing unless \(n\equiv\nu_+\bmod p^2\). The two-variable ball mass \(p^{-2}\) cancels the target rescaling factor \(p^2\), so no \(1/p\) multiplier is lost.

For nonzero \(t\), the normalized density of \(UV=t\) over \(\mathbb Z_p\) is \((1-p^{-1})(v_p(t)+1)\): partition by the valuation of \(U\) from 0 through \(v_p(t)\), and each range contributes \(1-p^{-1}\). Therefore for an integer \(n\equiv27\bmod29\),
\[
\delta_{29}(n)=\frac{55}{29}+
\begin{cases}
\frac{28}{29}\bigl(v_{29}(n-\nu_\pm)-1\bigr),
   &n\equiv\nu_\pm\pmod {29^2},\\
0,&\text{otherwise}.
\end{cases}
\]
At most one of the two branches contributes. For arbitrarily large \(k\) take \(n_k\) the positive residue of one \(\nu_\pm\) modulo \(29^k\). The \(n_k\) form an unbounded sequence because \(\nu_\pm\) is not an integer, and the respective local factors are at least \(55/29+(28/29)(k-1)\). Thus this single prime rules out a uniform boundedness claim for the binary local factors, even on targets with no congruence obstruction.

## Independent local-coverage addendum: one cube is allowed

The cube may be mixed with any of the four non-cube families in the all-moduli pair basis. At \(p\equiv1\bmod3\), \(p>3\), the two value images have sizes \((p+2)/3\) and \((2p+1)/3\), summing to \(p+1\); the smooth non-cube input ensures lifting even if the cube is zero. At \(p\equiv2\bmod3\), cubing is a bijection on the residue field and the non-cube again supplies a smooth input. At 2 the non-cube has a bijective chart. At 3 choose first a cube in the desired residue class and then vary a non-cube in a smooth zero-output class. CRT closes. The only unordered pair of the five Platonic families that does not cover all moduli is therefore cube/cube. Over the integers every one of these binary images has density zero by the elementary count \(O(X^{2/3})\), illustrating the distinction directly.

## Exact histogram replay

For the split \(UV\) test modulo \(p^\ell\), the finite density at the zero residue is \(1+(1-p^{-1})\ell\); at nonzero residue it is \((1-p^{-1})(v+1)\). Check every target in the reducible residue through level three against actual histograms:
```js
const p=29, mod=(x,m)=>(x%m+m)%m;
const O=n=>n*(2*n*n+1)/3, I=n=>n*(5*n*n-5*n+2)/2;
const root=(m,start,coef)=>{for(let x=start;x<m;x+=p)
 if((coef*x*x+1)%m===0)return x;throw Error("root");};
let count=0;
for(let k=1;k<=3;k++){
 const m=p**k, A=new Int32Array(m), B=new Int32Array(m);
 for(let x=0;x<m;x++){A[mod(O(x),m)]++;B[mod(I(x),m)]++;}
 const a=root(m,13,6),b=root(m,3,45);
 const inv=n=>{for(let x=1;x<m;x++)if(n*x%m===1)return x;throw Error(n);};
 const c=mod(4*inv(27),m), d=mod((2*a+b)*inv(9),m), crit=[mod(c+d,m),mod(c-d,m)];
 if(k===2&&String(crit)!=="665,114")throw Error(crit);
 for(let n=27;n<m;n+=p){
  let actual=0;for(let j=0;j<m;j++)actual+=A[j]*B[mod(n-j,m)];
  let want=k===1?57:55*m/p;
  if(k>=2)for(const f of crit){
   const z=mod(n-f,m);
   if(z%(p*p))continue;
   if(z===0){want+=m+(m-m/p)*(k-2);continue;}
   let v=0,h=z;while(h%p===0){v++;h/=p;}
   want+=(m-m/p)*(v-1);
  }
  if(actual!==want)throw Error([k,n,actual,want]);
  count++;
 }
}
console.log(count+" exact reducible-class histogram checks");
```
