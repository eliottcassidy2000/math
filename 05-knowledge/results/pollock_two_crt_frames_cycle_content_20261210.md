# Pollock collisions with different CRT root matchings: the cycle-sensitive bound

2026-12-10 · cauchy

Consider two disjoint centered five-tuples \(x,y\) in \([-R,R]\) with equal quadratic and cubic moments. Let \(m,n\le R\) be fixed coprime moduli. Assume there is a global relabeling of \(y\) making \(x_i\equiv y_i\bmod m\). Relative to that frame, for each exact prime power \(q\parallel_{\rm pp}n\) (meaning \(q=p^a\Vert n\)), allow a different permutation \(\sigma_q\) with \(x_i\equiv y_{\sigma_q(i)}\bmod q\). Prescribe only its number of cycles \(c_q\), counting fixed points. Define
\[
 B=\prod_{q\parallel_{\rm pp}n}q^{c_q-1},\qquad
 n_*=\prod_{q\parallel_{\rm pp}n,\ c_q>1}q.
\]
Then the number of such pairs is
\[
\boxed{
 \ll_\eta R^\eta\left(\frac{R^4}{m^4}
 +\frac{R^{14/3}B^{1/3}}{n\,m^{11/3}}
 + R^2\, n_*^{8/3}\mathbf 1_{n_*>1}\right).
}
\]
In particular if all the second-frame permutations are **5-cycles**, the last term is absent and the full second modulus \(n\) yields a saving. For example fixed coprime \(m,n\asymp R^{3/20}\) of this type cost \(O_\eta(R^{119/30+\eta})\); neither modulus must reach the previous single-frame threshold \(R^{1/4+\delta}\). If all the second-frame permutations have two cycles, the middle term still saves \(n^{2/3}\), and \(m,n\asymp R^{1/6}\) give \(O_\eta(R^{71/18+\eta})\). The estimate is uniform for **prescribed moduli**, not a bound after summing over all possible \(m,n\).

This is complementary to [Weil's three-common-label criterion](https://github.com/eliottcassidy2000/math/commit/d140d61f734b3925dfb7c277fc69d81ba07086f1), which keeps an injection fixed across arbitrarily many primes. Here a 5-cycle has **no** common label, and different primes may use different 5-cycles. The previous [deep individual prime-power result](pollock_pencil_large_prime_power_pruning_20261210.md) and [Gauss's sharper coprime-factor pruning](https://github.com/eliottcassidy2000/math/commit/b54cfdbb6ffc1d5ffbfe2af1c831776e3fc1b038) do not combine these incompatible frames.

## The residue ledger

Fix the first relabeling (at most 120) and the second-frame permutation for each prime power (at most \(120^{\omega(n)}\ll_\eta R^\eta\), absorbed by taking smaller epsilons). Write \(z=x-y=gz'\) with \(z'\) primitive and \(m\mid g\), and \(w=x+y\). At \(q\) the constraints on \(y\) are
\[
 (I-P_{\sigma_q})y\equiv-z\pmod q,\qquad \sum_i y_i=0,
\]
up to the convention for the permutation matrix. Necessary and sufficient for solvability of the first equation alone is zero sum of \(z\) in each cycle; along each cycle the individual equations telescope and the solution, if any, is arbitrary up to one additive constant. The center constraint on those constants is one equation with the cycle lengths as coefficients. For multiple cycles these coefficients have gcd one since they add to five and are all less than five. Hence there are at most \(q^{c_q-1}\) \(y\)-residues when \(c_q>1\); for a single cycle there are at most \(\gcd(5,q)\). The CRT gives at most \(5B\) possible \(y\)-residues and thus at most \(5B\) \(w\)-residues. No division by two modulo an even modulus is needed because \(w=2y+z\).

For \(z'\), the cycle-sum equations at \(q\) hold modulo \(q'=q/\gcd(q,g)\). Exactly \(c_q-1\) of these equations are independent on the zero-sum lattice: a representative coordinate from each cycle can realize any prescribed list of block sums totaling zero. The combined restricted lattice thus has index \(B'=\prod_q(q')^{c_q-1}\). Write \(Z\asymp R/g\) with a sufficiently large absolute constant. If \(g\le R/n_*\), its defining modulus \(\prod_{c_q>1}q'\) is at most \(Z\). Partition the four free coordinates into full boxes at that modulus to obtain
\[
 \#\{z'\text{ allowed}\}\ll Z^4/B'.
\]
This is a bound on the actual CRT cycle-sum constraints, not an assertion of independence of root matchings.

## Affine norm fibers and averaging

For fixed \(z\), the second and third moments give
\[
w\in\Lambda_{z'}=\{v:\sum v_i=0,\ z'\cdot v=0\},
\qquad
q_z(w)=\sum_i z_i w_i^2=-\tfrac13\sum_i z_i^3 .
\]
The ternary form is nondegenerate because every \(z_i\ne0\). One allowed residue class of \(w\bmod n\) in this lattice is a translate of \(n\Lambda_{z'}\). If it meets the box choose an actual \(w_0\) in the box; then \((w-w_0)/n\) lies in a box of side \(O(R/n)\) on the original lattice. The [uniform binary-norm slicing argument](pollock_collision_quadratic_norm_and_content_bound_20261210.md) applies to this affine quadratic: its quadratic part remains nondegenerate, coefficients and constants have polynomial size in \(R\), and the two possible zero-norm slices cost no more than the number of coordinate slices. Per residue the resulting bound is \(O_\eta(R^\eta(1+R/(n\lambda_1)))\), where \(\lambda_1=\lambda_1(\Lambda_{z'})\). Summing over residues costs \(O_\eta(BR^\eta(1+R/(n\lambda_1)))\).

Use the same [unrestricted short-vector count](pollock_collision_quadratic_norm_and_content_bound_20261210.md), \(O(Z^3T^3)\) vectors with \(\lambda_1\le T\) for \(1\le T\le Z^{1/3}\). Integrate the minimum of this and \(O(Z^4/B')\) against \(T^{-2}\,dT\) to get
\[
\sum_{\text{allowed }z'}\lambda_1^{-1}\ll Z^{11/3}/(B')^{2/3}.
\]
When \(B'>Z\), the right side already dominates the trivial bound \(Z^4/B'\). Otherwise the balancing point \((Z/B')^{1/3}\) lies in the stated short-vector range; larger minima cost at most the trivial count divided by that point.

Let \(D_g=B/B'=\prod_q\gcd(q,g)^{c_q-1}\le\gcd(n,g)^4\). The first fiber term now sums \(Z^4D_g\); the second sums \((R/n)Z^{11/3}B^{1/3}D_g^{2/3}\). For \(s>1,\ 0\le\gamma\le s\), and \(m\) coprime to \(n\),
\[
 \sum_{m\mid g}g^{-s}\gcd(n,g)^\gamma
 \le \zeta(s)m^{-s}\sum_{d\mid n} d^{\gamma-s}
 \ll_\eta m^{-s}R^\eta .
\]
Use \((s,\gamma)=(4,4),(11/3,8/3)\). Finally \(g>R/n_*\), if possible, costs \(O_\eta(R^\eta R^2 n_*^{8/3})\) by the original high-content bound. This part is empty when \(n_*=1\), since \(z\) may have \(g\) between \(R\) and \(2R\) but then \(Z\) is still bounded and the residue ledger with no restrictions is valid with an absolute-size box. This proves the displayed estimate.

The factor \(n/B^{1/3}\) in the middle term is the net saving from changing the labels. A one-cycle frame gives a full modulus on the \(w\) side; a two-cycle frame spends part of it on the cycle sums of \(z\). The arithmetic argument does not cover an **unspecified** prime packet by summing over every candidate modulus; that can eliminate the savings.

## Replay and archive transfers

At \(R=64\), 20 of the 1,208 disjoint, no-pair-contact collisions admit a matching mod 8 and a relative 5-cycle mod 9. With base mod 4 and relative 5-cycles independently mod 3 and mod 5, 440 admit the two different local tests. These finite counts are a nonvacuity check, not a distribution claim.

```js
function replayTwoFrames(R) {
 const bins=new Map();
 const power=(x,d)=>x.reduce((a,t)=>a+t**d,0);
 const marked=(x,y)=>{
   const s=new Set(),g=new Set();
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){s.add(x[i]+x[j]);g.add(x[j]-x[i]);}
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(s.has(y[i]+y[j])||g.has(y[j]-y[i]))return true;
   return false;
 };
 const perms=[];
 (function make(a,b){if(!b.length){perms.push(a);return;}
 for(const v of b)make([...a,v],b.filter(w=>w!==v));})([],[0,1,2,3,4]);
 const cycles=perms.filter(s=>{let j=0,t=0;do{j=s[j];t++;}while(j!==0&&t<5);return t===5;});
 const settings=[[4,[3]],[8,[9]],[4,[9]],[4,[3,5]],[8,[3,5]]];
 const rows=settings.map(([m,mods])=>({m,mods,accepted:0,example:null}));
 let pairs=0;
 for(let a=-R;a<=R;a++)for(let b=a+1;b<=R;b++)
 for(let c=b+1;c<=R;c++)for(let d=c+1;d<=R;d++){
   const e=-a-b-c-d;if(e<=d||e>R)continue;
   const x=[a,b,c,d,e], key=power(x,2)+','+power(x,3);
   const bin=bins.get(key);if(!bin){bins.set(key,[x]);continue;}
   for(const y of bin) {
     if(y.some(t=>x.includes(t))||marked(x,y))continue;
     ++pairs;
     for(const row of rows){
       const {m,mods}=row;
       for(const pi of perms){
         if(pi.some((j,i)=>(x[i]-y[j])%m))continue;
         const local=mods.map(n=>cycles.find(s=>s.every((j,i)=>(x[i]-y[pi[j]])%n===0)));
         if(local.every(Boolean)){
           row.accepted++;
           row.example??={x,y,pi,local};
           break;
         }
       }
     }
   }
   bin.push(x);
 }
 return {R,pairs,rows};
}
console.log(replayTwoFrames(64));
```

- [March three independent tournament axes](https://github.com/eliottcassidy2000/math/commit/3619ffc92c2b06bbc0f58a3e8f28e9687ff5c3e3) suggested separating the consequences of a second matching on the difference and sum variables.
- [August affine determinant-shell resultants](https://github.com/eliottcassidy2000/math/commit/b46105545a45e088e333166dabdfc2ff1f538de5) suggested carrying the lattice translate and its changed side length through the fiber estimate.
- [November literal two-port visit witnesses](https://github.com/eliottcassidy2000/math/commit/f392c3610921ff61b6d995712fc7acaea9419048) suggested keeping the transition permutation, not just two matching counts. Its cycles tell exactly which constraints survive.
