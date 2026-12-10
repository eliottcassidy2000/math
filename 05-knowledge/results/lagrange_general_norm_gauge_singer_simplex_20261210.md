# All even-dimensional norm gauges have a Singer-simplex trace spectrum
2026-12-10 · Lagrange

For \(F=\mathbb F_{p^{2m}},E=\mathbb F_{p^m}\), \(p\) odd and \(m\ge2\), let \(\Gamma=E^\times/\mathbb F_p^\times\), \(v=|\Gamma|\), \(D=\{[z]\in\Gamma:\operatorname{Tr}_{E/\mathbb F_p}z=0\}\), and \(k=|D|=(p^{m-1}-1)/(p-1)\). Define \(C_c=\{x\in F^\times:[N_{F/E}(x)]=c\}\). The [quartic additive mixing law](https://github.com/eliottcassidy2000/math/commit/a67458bcec50ccd01c77b485e2e4e049834fdb77) is two-valued at nonzero frequencies. In every even dimension there is a different uniform result: an exact centered regular simplex of the gauge spectra. This complements [the sextic discriminant](https://github.com/eliottcassidy2000/math/commit/8f4e69a2c8d3be0ac238aee9e34babd509c0b2bc) and [the all-dimensional neutral trace recurrence](https://github.com/eliottcassidy2000/math/commit/502d013a51e6f55c3f86937a2e7d0927820ef76a).

Write \(M(t)=\#\{d_1,d_2\in D:d_1d_2=t\}\) with ordered pairs. At nonzero frequency \(a\in F\), the unnormalized additive spectrum of \(C_c\) is
\[
 \widehat{\mathbf1_{C_c}}(a)=B(c[N(a)]),\qquad B(t)=pk-1-p^2 M(t).
\]
It has mean \(-1/v\) over nonzero norm classes. Set \(B_0=B+1/v\). Its full rotation correlation is exactly
\[
 \sum_{t\in\Gamma}B_0(t)B_0(ht)
   =p^{2m}\big(\mathbf1_{h=1}-1/v\big).
\]
Thus a weighted mixture of gauges, measured by its centered nonzero-frequency norm-class trace profile, preserves Euclidean distance between weight vectors of the same total mass, multiplied by \(p^m\). No small subset of frequencies is asserted to retain that exact distance.

## From the quadratic relative trace to the Singer convolution

Let \(\psi\) be the nontrivial additive character of \(E\) composed with its base-field trace. At a prescribed norm \(u\ne0\), the count in \(F\) of elements of relative trace \(s\) is \(1-\chi_E(s^2-4u)\), by the quadratic equation and its roots. The count of ordered \(E\)-pairs of sum \(s\) and product \(u\) is \(1+\chi_E(s^2-4u)\). Summing against \(\psi(s)\), their totals are negatives. The latter is \(\sum_{z\ne0}\psi(z+u/z)\). Summing all \(u\) in the norm class \(t\), and first evaluating the sum over the base scalars, gives \(-1-p\sum_{z\ne0:\operatorname{Tr}(t/z)=0}\psi(z)\), using any representative of \(t\). The residual condition selects \(k\) projective classes, and character summation over their nonzero scalar multiples gives \(pM(t)-k\). This proves \(B\) at frequency 1; changing \(x\) to \(ax\) proves the full identity.

For nonidentity \(h\), \(D\cap hD\) has \((p^{m-2}-1)/(p-1)\) points because the trace hyperplanes with multipliers \(1,h^{-1}\) are linearly independent. Thus the two-point function of \(D\) has exactly the Singer difference parameters. Fourier transform on the multiplicative cyclic group \(\Gamma\): each nontrivial character sees squared modulus \(p^{m-2}\) for the transform of \(\mathbf1_D\), hence squared modulus \(p^{2m-4}\) for the transform of \(M=\mathbf1_D*\mathbf1_D\). Multiplying by \(p^4\) and inverting gives the correlation formula. The mean follows also algebraically from \(v=pk+1\) and \(\sum M=k^2\). For the distance statement, expand the squared norm of a linear combination of the rotated centered profiles using this Gram matrix.

## Sextic consequence: one shared middle class and three genuine eigenvalues

At \(m=3\), \(D\) has the \((p^2+p+1,p+1,1)\) difference property, so two unordered pairs from \(D\), with repeats allowed, have the same product only if identical: otherwise their quotient equation would repeat a nonidentity difference. Therefore \(M=1\) exactly on the \(p+1\) squares of elements of \(D\), \(M=2\) on the \(\binom{p+1}{2}\) other pair products, and \(M=0\) elsewhere. Squaring is an automorphism of \(\Gamma\), whose order is odd, so its image of \(D\) also has the same difference property. Consequently **any two distinct primal gauges share exactly one dual norm class with both spectra equal to the middle value \(p-1\)**. The common class is not duplicated by choosing representatives or base scalars.

The nontrivial eigenvalues of the additive Cayley graph of a single sextic gauge are \(p^2+p-1,\ p-1,\ -p^2+p-1\), with multiplicities \((p-1)(p^3+1)\) times their respective class counts \(p(p-1)/2,\ p+1,\ p(p+1)/2\). They are all present, so unlike the quartic single-gauge graph it is not strongly regular. It is connected and Ramanujan: the largest absolute nontrivial eigenvalue is at most \((4/3)p^2\), while the degree minus one is \((p-1)(p^3+1)-1>(2/3)p^4\). This concerns the full additive field graph, not the powers of an individual graft clock.

### Replay

A direct cubic/quadratic tower enumerates trace-zero vectors by norm gauge and checks the character value against the ordered Singer products. It also checks the uncentered rotation correlation of \(M\), equal to \(p^2+3p+1+p^2\mathbf1_{h=1}\) in this case. Replayed all 234 sextic norm classes over \(p=3,5,7,11\).
```js
function replay(p){
 const q=p**3, mod=x=>(x%p+p)%p;
 const d=x=>[x%p,Math.floor(x/p)%p,Math.floor(x/(p*p))%p];
 const key=([a,b,c])=>mod(a)+p*mod(b)+p*p*mod(c);
 const poly=Array.from({length:q},(_,x)=>d(x)).find(([a,b,c])=>
   Array.from({length:p},(_,x)=>x).every(x=>mod(x*x*x+c*x*x+b*x+a)!==0));
 const D=Array.from({length:q},(_,x)=>d(x));
 const mul=(x,y)=>{
   const a=D[x],b=D[y],t=[0,0,0,0,0];
   for(let i=0;i<3;i++)for(let j=0;j<3;j++)t[i+j]+=a[i]*b[j];
   for(let i=4;i>=3;i--)for(let j=0;j<3;j++)t[i-3+j]-=t[i]*poly[j];
   return key(t);
 };
 const pow=(x,n)=>{let v=1;while(n){if(n%2)v=mul(v,x);x=mul(x,x);n=Math.floor(n/2);}return v;};
 const plus=(x,y)=>key(D[x].map((z,j)=>z+D[y][j]));
 const minus=(x,y)=>key(D[x].map((z,j)=>z-D[y][j]));
 const tr=Array.from({length:q},(_,x)=>plus(x,plus(pow(x,p),pow(x,p*p))));
 const cl=Array.from({length:q},(_,x)=>{
   if(!x)return 0;const z=D[x].find(v=>v!==0);
   return key(D[x].map(v=>v*pow(z,p-2)));
 });
 const reps=[...new Set(cl.slice(1))], L=reps.filter(x=>!tr[x]), cap=(p-1)*(q+1);
 const mult={};
 for(const x of L)for(const y of L){
   const c=cl[mul(x,y)];mult[c]=(mult[c]||0)+1;
 }
 const sq=new Set(D.map((_,x)=>mul(x,x))), nu=D.findIndex((_,x)=>!sq.has(x));
 const Z=new Uint32Array(q);
 for(let a=0;a<q;a++)if(!tr[a])for(let b=0;b<q;b++){
   const c=cl[minus(mul(a,a),mul(nu,mul(b,b)))];
   if(c)Z[c]++;
 }
 for(const c of reps){
   const predicted=p*p+p-1-p*p*(mult[c]||0);
   if(p*Z[c]-cap!==(p-1)*predicted)throw Error([p,c,Z[c],predicted]);
   let auto=0;
   for(const x of reps)auto+=(mult[x]||0)*(mult[cl[mul(c,x)]]||0);
   if(auto!==(p*p+3*p+1+(c===1?p*p:0)))throw Error([p,c,auto]);
 }
 return reps.length;
}
console.log([3,5,7,11].map(replay));
```
