# The exceptional octahedral–icosahedral fiber splits one digit above 29

2026-12-10 · cauchy

The mixed-pair [shape classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796933988628779) found that the octahedral–icosahedral equation has a reducible central fiber mod 29. Its two nodal lifts are **not** centered at the rational alignment target \(4/27\). They separate immediately mod \(29^2\), at integer target residues **114 and 665**. Everywhere else in the central mod-29 class the normalized density is exactly **55/29** once two digits have been imposed. This refines the [all-moduli coverage result](https://github.com/eliottcassidy2000/math/commit/14dedcbf7aece9f7c1c33f93d6210c6f356c886f); it does not assert positive integer representations or settle [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

Put \(p=29\) and let \(N_k(t)\) count index pairs modulo \(p^k\) with \(O(x)+I(y)=t\bmod p^k\). The depressed forms are
\[
 O(x)=(2/3)x^3+x/3,\qquad I(z+1/3)=(5/2)z^3+z/6+4/27.
\]
Let \(u,v\) be one critical value of each depressed cubic after removing constants, chosen so \(u=v\bmod p\). The critical-value squares are \(u^2=-2/243,\ v^2=-1/3645\). Both derivative equations have two simple roots mod 29; for the original indices these are \(13,16\) and \(7,13\), respectively. The squares give \(u^2-v^2=-29/3645\), so \(v_p(u-v)=1\) because \(u+v\) is a unit. The two central critical targets are \(t_\pm=4/27\pm(u-v)\). Their difference has valuation one. Lifting the derivative roots mod 841 in the original coordinates yields octahedral \(303,538\), icosahedral \(332,790\), and the central sums \(665,114\), respectively. The rational alignment \(4/27\equiv810\bmod841\) is in neither branch. Neither critical target is rational: if \(u-v\) were nonzero and rational, then \(u+v=(u^2-v^2)/(u-v)\) would also be rational, contradicting the negative square of \(u\).

## Exact local law

Mod 29 the central fiber is a line and conic, in coordinates \(X+Y=0\) and \(X^2-XY+Y^2=-b\) for a nonzero \(b\). The affine conic has \(p-\chi_p(-3)=30\) points, the line has 29, and their two common points are the two singularities. Thus there are 55 smooth pairs. All smooth pairs produce exactly \(p^{k-1}\) lifts to any fixed target congruent to \(4/27\bmod p\), by solving in a unit-derivative coordinate.

The two singularities are split nodes: mod \(p\) the tangent lines of the line and conic are distinct and rational. Around each lifted critical pair, absorb the cubic terms using the same unit square-root change as in the [split-contact calculation](https://github.com/eliottcassidy2000/math/commit/6183d9dd59fa61970bd0718029aef343e197c63f). Concretely, translating one input by \(h\) from a critical point \(r\) of \(Ax^3+Bx\) gives \(3Ar h^2(1+h/(3r))\). The square-root coordinate on \(p\mathbb Z_p\) is the identity mod \(p\) after rescaling, with unit derivative; it is an invertible change on each finite level. The resulting binary quadratic form splits over \(\mathbb Z_p\), since its split reduction has distinct tangent lines, and becomes \(ab=t-t_\pm\) with \(a,b\in p\mathbb Z_p\).

Thus, with \(w_\pm=v_p(t-t_\pm)\), the exact normalized count on the central class is
\[
 p^{-k}N_k(t)=55/p+\psi_k(w_+)+\psi_k(w_-),\qquad
 \psi_k(w)=
 \begin{cases}
 (1-1/p)\max(0,w-1),&w<k,\\
 1/p+(k-1)(1-1/p),&w\ge k.
 \end{cases}
\]
Indeed, group \(a\) by valuation \(i\) between \(1\) and \(k-1\). The nonzero groups that contribute have \(i<w\) if \(w<k\), and each contributes \((p-1)p^{k-1}\) pairs. When \(w\ge k\) the extra class \(a=0\bmod p^k\) contributes \(p^{k-1}\). There is needless double counting if one replaces the two addresses by a single anomalous branch: for \(k\ge2\) at most one of the two nodal corrections is nonzero.

For a Haar target conditioned to the central class, write \(E\) for the limiting excess over \(55/p\), ignoring the two measure-zero exact critical targets. The disjoint address towers give
\[
 \Pr(E\ge j(1-1/p))=2p^{-j}\quad(j=1,2,\ldots).
\]
Thus the mean density on the class is \(57/29\), and the variance is \(56/841\). In particular the average agrees with the full one-digit model, but almost all of that average comes from a flat smooth count: \(27/29\) of the class has zero nodal excess. There is no exact singular target among ordinary integers.

## Replay and archival transfers

The code independently counts all central targets through three digits, using the original integer-valued forms with inverses mod \(29^k\). It checks \(1+29+841=871\) targets and prints the lifted critical residues.

~~~js

const p=29, mod=(x,m)=>(x%m+m)%m;
function pow(a,n){return a**n;}
function inv(a,m){for(let z=1;z<m;z++)if(a*z%m===1)return z;throw Error("not unit");}
function family(m){
 const i2=inv(2,m),i3=inv(3,m);
 return [x=>mod(mod(2*x**3+x,m)*i3,m),y=>mod(mod(y*(5*y*y-5*y+2),m)*i2,m)];
}
function count(k){
 const m=p**k,[f,g]=family(m);
 const center=4*inv(27,m)%m;
 const nums=Array.from({length:m},(_,i)=>i);
 const A=nums.filter(x=>mod(6*x*x+1,m)===0);
 const B=nums.filter(y=>mod(15*y*y-10*y+2,m)===0);
 const S=A.flatMap(x=>B.map(y=>[x,y,mod(f(x)+g(y),m)]));
 const C=S.filter(c=>mod(c[2]-center,p)===0).map(c=>c[2]);
 const fx=nums.map(f), gy=new Int32Array(m);
 for (const y of nums)gy[g(y)]++;
 const val=s=>{if(s===0)return k;let j=0;while(s%p===0){s/=p;j++;}return j;};
 let checks=0;
 for(let n=center%p;n<m;n+=p){
  let actual=0;
  for(const a of fx)actual+=gy[n>=a?n-a:n-a+m];
  let pred=55*p**(k-1);
  for(const a of C){
   const v=val(mod(n-a,m));
   if(v===k)pred+= (1+(k-1)*(p-1))*p**(k-1);
   else pred+=Math.max(0,v-1)*(p-1)*p**(k-1);
  }
  if(actual!==pred)throw Error(JSON.stringify({k,n,actual,pred,A,B,C}));
  checks++;
 }
 return {k, checks, center, A, B, centralCriticalResidues:C};
}
console.log([1,2,3].map(count));
~~~

- The [March Paley Parseval Hessian](https://github.com/eliottcassidy2000/math/commit/f643b7a0e6304aa67f5b959503654f5ff597b1c1) suggested proving the local quadratic normal form before extrapolating the first-digit count. Its definiteness does not carry over: here both fibers have split tangent cones.
- The [October Camion second-order zeros](https://github.com/eliottcassidy2000/math/commit/be53c09bdd7c5fb3778279008cbbd5b3f19c2e45) suggested tracking the two lifted centers separately and using the valuation of their difference to locate the first separating digit.
- The [Paley precision necklaces](https://github.com/eliottcassidy2000/math/commit/b26dc4760fe3033672f0d9437d29b94a855862bb) suggested retaining every precision layer rather than replacing the conditional profile by its mean. Here the exact observable is a disjoint union of two nested balls, not a rotation action.
- The seminar's Moore spectral defect separations and nested Sidon gap charges support the same audit discipline: distinguish a support bound from counts at each scale. No Moore or Erdős result is claimed here.

Next test: turn these exact local tails into a bound for correlated mixed binary counts on genuinely short integer target intervals. A local result alone does not fill the positive-index or minor-arc gap.
