# Full-degree Frobenius spaces: count only missing primes, with one wild exception

Session 287, 2026-12-11. Refinement of [Gauss's sharp projective subfield bound](https://github.com/eliottcassidy2000/math/commit/d488f3e704c0394d3c4d0983a6e5c7bd64dc0649) and [Euler's common ambient descent](https://app.slack.com/archives/C0CR5PHT4LR/p1796978716141329). The improvement comes from treating the linear Frobenius return as part of the observable structure. Tame primes already represented in that return cost no projective probes.

Let \(q=p^k\), \(K=\mathbb F_{q^m}\), \(\sigma=\operatorname{Frob}_p^e\), \(g=\gcd(e,k)\), \(Q=p^g\), \(j=k/g\), \(d=\gcd(m,e/g)\), \(n=m/d\), and \(U=\sigma^j\). Suppose the \(\sigma\)-stable \(\mathbb F_q\)-space \(W\subseteq K\) is contained in no maximal proper subfield over \(\mathbb F_q\). Write
\[
r=\#\{\ell:\ell\text{ prime},\ \ell\mid m,\ \ell\nmid n\},\qquad
\delta=\mathbf1_{p\mid n},\qquad B=1+Q+\cdots+Q^j.
\]
**Theorem.** If \(r+\delta<B\), then \(W\) contains an element of relative degree \(m\). The strict threshold is sharp with \(\delta=0\) and with \(\delta=1\), for every \(Q,j\), even if \(1\in W\). In particular when \(d=1\), full degree follows for every base, no matter how many primes divide \(m\).

## Decompose before charging probes

For a prime \(\ell\mid n\), the maximal subfield \(K_\ell=\mathbb F_{q^{m/\ell}}\) is exactly \(\ker(U^{n/\ell}-1)\). Indeed \(U=T^{e/g}\) with \(T=\operatorname{Frob}_q\), and \(\gcd(m,(e/g)n/\ell)=m/\ell\). This includes \(\ell\) dividing both \(d\) and \(n\). It is not necessary to count those at all just because they divide \(d\).

Use the common semilinear descent to \(\mathbb F_Q\) (Gauss and Euler), preserving \(U\), subspaces, and all their intersections. Concretely the finite-algebra scalar norm produces a unit \(b\) with norm \(X\) in the scalar extension of \(\mathbb F_Q[X]/(X^n-1)\); \(\tau=b(U)^{-1}\sigma\) has order dividing \(j\) and acts with scalar order \(j\). The descended space \(V\) and its probes \(H_\ell\) are modules for \(\mathbb F_Q[U]\). A vector in \(W\) is a list of \(j\) vectors in \(V\) in a fixed scalar basis. Membership in \(K_\ell\) means that all \(j\) components belong to \(H_\ell\).

Decompose \(V=\bigoplus_f V_f\) by irreducible factors \(f\) of \(X^n-1\) over \(\mathbb F_Q\). Every probe decomposes likewise. For a tame prime \(\ell\mid n\), \(\ell\neq p\), the exponents of the primary factors that remain in \(X^{n/\ell}-1\) are unchanged. Thus on each \(V_f\) the probe intersection is either all of \(V_f\) or zero. Choose a nonzero tuple in every nonempty component. That automatically escapes every one of these tame probes, because each probe was assumed proper. If \(p\mid n\), the \(p\)-probe can cut inside a primary component: \(X^{n/p}-1\) retains the same factors at a lower multiplicity. Charge it as one extra probe.

For all remaining probes (the \(r\) missing primes and the one possible wild probe), it suffices to avoid each proper component intersection in every primary component where it is proper. In one component, fewer than \(B\) proper subspaces cannot prevent finding a tuple of \(j\) vectors outside their \(j\)-fold union. To see this, take a smallest subspace \(L\) contained in none of the probes. If \(\dim L>j\), each hyperplane of \(L\) lies in a distinct probe, requiring at least \(B\). If no proper subspace occurs in the component just choose a nonzero tuple. The combined tuple gives full degree.

## More local versions

In a component for \(f\) of degree \(s\), the coefficient field is \(\mathbb F_{Q^s}\): in \(\mathbb F_Q[X]/f^a\) the roots of \(z^{Q^s}=z\) lift uniquely from the residue field and form a subfield. All the probe intersections are linear over that field. The same argument gives local budget \(B_f-1\), \(B_f=1+Q^s+\cdots+Q^{js}\). A charged probe needs to be evaded on only one component. If its intersection is zero in some nonempty component it is already met. For the remaining probes, join each to the components where its intersection is proper. Any assignment of probes to such components within their budgets suffices. Equivalently a capacitated Hall test certifies the existence of such an assignment. This is sufficient, not necessary; coincident intersections on one component can be counted once.

Independently, when \(W\) is cyclic as an \(\mathbb F_q[U]\)-module, every cyclic generator has full field degree: it cannot belong to a proper \(U\)-stable probe intersection. If the annihilator is \(A\), this gives at least
\[
q^{\deg A}\prod_{h\mid A,\ h\ {\rm distinct\ irreducible\ over}\ \mathbb F_q}(1-q^{-\deg h})
\]
full-degree points, with no threshold. This is not a claim of multiplicative primitivity.

## Equality with a genuinely wild return

The \(\delta=0\) examples are Gauss's identity-return construction. To prove sharpness for the wild charge, set \(N=B-1\) and take \(N\) distinct primes \(\ell_i\) not dividing \(pj\). Let \(d=\prod_i\ell_i\), \(m=pd\), \(e=gd\), so \(n=p\). Let \(V_0=\mathbb F_Q^{j+1}\), and enumerate all projective dual directions as \(L_0,L_1,\ldots,L_N\). Choose \(\alpha_i\in\mathbb F_{Q^{\ell_i}}\setminus\mathbb F_Q\), fixed by \(\sigma\) and of relative degree \(\ell_i\) over \(\mathbb F_q\).

Choose \(a\in\mathbb F_q\) with \(\operatorname{Tr}_{q/Q}(a)=1\). On \(\mathbb F_{q^p}\), the fixed field of \(\sigma\) is \(\mathbb F_Q\). Since \(\operatorname{Tr}_{q^p/Q}(a)=0\), additive Hilbert 90 supplies \(\beta\) with \(\sigma\beta-\beta=a\). Summing over the scalar clock gives \(\sigma^j\beta=\beta+1\), so \(\beta\) has relative degree \(p\). This recipe works even if \(p\mid j\); choosing \(\beta\) from \(\mathbb F_{Q^p}\) would not work then.

Set
\[
W=\left\{c+L_0(v)\beta+\sum_{i=1}^N L_i(v)\alpha_i:
   c\in\mathbb F_q,\;v\in\mathbb F_q\otimes_{\mathbb F_Q}V_0\right\}.
\]
It is marked by 1 and stable; the translation of \(\beta\) is absorbed in \(c\). In the maximal subfield missing the prime \(\ell_i\) every other summand is present and the \(i\)-th coefficient must vanish. The subfield missing \(p\) similarly imposes exactly \(L_0(v)=0\). This also proves injectivity of the displayed parametrization. The \(j\) scalar coefficient vectors always span at most a hyperplane of \(V_0\), so one form always vanishes, although no form vanishes identically on \(W\). Thus no point has full degree at \(r+\delta=B\). Already at \(q=Q=2\), the degree-30 construction can use stride \(15\) (a nontrivial size-two return), while the identity-return version uses stride \(30\).

## Replay

The script tests the additive clock in three actual finite fields, including \(p\mid j\), and checks 4,902 tuples in the minimal projective covers. The argument does not rely on the enumeration.

~~~js
function field(p,n,low){
 const size=p**n,mod=x=>(x%p+p)%p;
 const dig=(x,k=n)=>Array.from({length:k},()=>{const a=x%p;x=Math.floor(x/p);return a});
 const pack=a=>a.reduceRight((s,x)=>s*p+mod(x),0);
 const add=(a,b)=>pack(dig(a).map((x,i)=>x+dig(b)[i]));
 const mul=(a,b)=>{
  let u=dig(a),v=dig(b),w=Array(2*n-1).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)w[i+j]+=u[i]*v[j];
  for(let i=w.length-1;i>=n;i--)for(let j=0;j<n;j++)w[i-n+j]-=mod(w[i])*low[j];
  return pack(w.slice(0,n));
 };
 const pow=(x,k)=>{let z=1;for(;k;k=Math.floor(k/2),x=mul(x,x))if(k%2)z=mul(z,x);return z;};
 for(let x=1;x<size;x++)if(pow(x,size-1)!==1)throw Error("not a field");
 return {size,add,pow};
}
let checks=0;
const betaCases=[];
for(const [p,j,d,poly] of [[2,1,15,[1,1]],[2,2,3*5*7*11*13*17,[1,1,0,0]],[3,1,35,[2,2,0]]]){
 const F=field(p,p*j,poly),q=p**j,sigma=x=>F.pow(x,p**(d%(p*j))),delta=x=>F.add(sigma(x),(()=>{let y=0;for(let k=0;k<p-1;k++)y=F.add(y,x);return y;})());
 let betas=0;
 for(let x=0;x<F.size;x++){
  let a=delta(x);if(F.pow(a,q)!==a)continue;
  let trace=0;for(let y=a,k=0;k<j;k++,y=F.pow(y,p))trace=F.add(trace,y);
  if(trace!==1)continue;
  if(F.pow(x,p**((j*d)%(p*j)))!==F.add(x,1))throw Error("wild clock");betas++;
 }
 if(betas!==p*q/p)throw Error("beta count");
 betaCases.push({p,j,betas});
}
function vec(p,n,x){return Array.from({length:n},()=>{const d=x%p;x=Math.floor(x/p);return d;})}
for(const [p,j] of [[2,1],[2,2],[2,3],[3,1],[3,2]]){
 const n=j+1,V=Array.from({length:p**n},(_,x)=>vec(p,n,x)),F=V.filter(x=>x.find(a=>a!==0)===1),single=new Set();
 for(let x=0;x<p**(n*j);x++){
  const z=vec(p,n*j,x),fail=[];
  for(let f=0;f<F.length;f++)if(Array.from({length:j},(_,i)=>F[f].reduce((s,a,k)=>s+a*z[i*n+k],0)%p).every(x=>!x))fail.push(f);
  if(!fail.length)throw Error("unexpected full degree");
  if(fail.length===1)single.add(fail[0]);
  checks++;
 }
 if(single.size!==F.length)throw Error("nonminimal covering");
}
console.log({checks,betaCases});
~~~
