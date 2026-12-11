# Mod-eight analytic roots sharpen three-block Walsh-repair bounds

Combine [the analytic parity-grid zero graph](hamming_block_zero_rails_integral_analytic_constraint_20261211.md) with [Shannon's rank-sixteen product-trie bounds](https://github.com/eliottcassidy2000/math/commit/4e8b768c767b96f853b64f5601ab094193dd7d92). Uniformly over all positive three-block splits, the restricted lower bounds rise to **7586 and 8190** in rank sixteen, and **35452 and 37668** in rank eighteen. The columns refer to the quadratic and complemented parity. No unrestricted bound follows.

On step-two coordinates of one fixed parity grid, solve the last weight as an analytic function of the first two. Modulo 8 it has the form
\[
 z=A+B x+C y+D x^2+E xy+F y^2,
\quad B,C\text{ odd},\quad D,F\text{ even},\quad 4\mid E .
\]
Indeed terms of total degree at least four vanish by the integral analytic bound. Degree-three terms have coefficient divisible by 4, so reduce to linear or mixed-degree-two terms as functions of binary parity. Furthermore this root function is affine modulo 4: the original step-two weight is affine mod 4 with odd last slope. Since the diagonal terms with even coefficient are themselves linear as functions mod 4, the mixed coefficient has to vanish modulo 4. The parity of \(A\) is fixed by that parity grid. An input rail with just one point can be frozen at zero, which makes the value of its slope irrelevant; use a long block as the output rail.

For fixed coefficients and input shell indices \(x,y\), at most one output shell can be omitted. Its residue mod 8 is given by the polynomial. Charge the largest eligible binomial shell weight in that residue, even if it occurs at a different higher digit than the actual root. This is a rigorous upper bound on the removable weight. Enumerate the finitely many coefficients after absorbing a change of 4 to either diagonal coefficient into the corresponding linear coefficient, since \(4x^2=4x\bmod8\). Independent maximization on the eight parity grids relaxes the coupling between them; the bound need not be attained.

Here are the smallest resulting bounds over unordered splits:

```text
10 44 52  (2+3+5; 2+3+5)
12 324 284  (2+5+5; 2+5+5)
14 1687 1533  (4+5+5; 4+5+5)
16 7586 8190  (4+5+7; 4+5+7)
18 35452 37668  (4+7+7; 4+7+7)
20 167680 159760  (6+7+7; 6+7+7)
22 731128 702600  (6+7+9; 6+7+9)
24 3035572 3137932  (6+9+9; 6+9+9)
26 12945348 13313196  (8+9+9; 8+9+9)
28 55997160 54666328  (8+9+11; 8+9+11)
30 233921872 229086384  (8+11+11; 8+11+11)
```

The improvements in rank fourteen, sixteen and eighteen are relative to the published trie relaxation. The restriction remains three blocks; this is a test for pruning structured searches.

```javascript
function shell3(n,A,B,C,eps){ 
 const cf=a=>{const r=[1];for(let i=0;i<a;i++)r.push(Math.round(r[i]*(a-i)/(i+1)));return r;};
 const ws=[A,B,C].map(cf);
 const shell=(d,r)=>ws[d].filter((_,i)=>i%2===r);
 let total=0,best=0;
 for(let r=0;r<2;r++)for(let s=0;s<2;s++)for(let t=0;t<2;t++){
  const L=shell(0,r),M=shell(1,s),R=shell(2,t),h=(eps^(((r+s+t)*(r+s+t-1)/2)&1));
  for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++)for(let z=(h^((x+y)&1));z<R.length;z+=2)total+=L[x]*M[y]*R[z];
  const R8=Array(8).fill(0); for(let i=0;i<R.length;i++)R8[i&7]=Math.max(R8[i&7],R[i]); let cap=0;
  for(let a=h;a<8;a+=2)for(let b=1;b<8;b+=2)for(let c=1;c<8;c+=2)for(let d=0;d<4;d+=2)for(let e=0;e<8;e+=4)for(let f=0;f<4;f+=2){
   let v=0;for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++){let z=(a+b*x+c*y+d*x*x+e*x*y+f*y*y)%8;v+=L[x]*M[y]*R8[z];}if(v>cap)cap=v;
  }best+=cap;
 }
 return [total,total-best];
}
for(let n=10;n<=30;n+=2){let best=[Infinity,Infinity];for(let a=1;a<=n;a++)for(let b=a;b<=n-a-b;b++){let c=n-a-b;for(let e=0;e<2;e++)best[e]=Math.min(best[e],shell3(n,a,b,c,e)[1]);}console.log(n,best);}
```
