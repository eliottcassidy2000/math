# One or two extra lattice steps do not shorten the exact six-zero filter

This extends [Parmenides's degree-12 lattice test](https://app.slack.com/archives/C0CR5PHT4LR/p1796908883645179) on [Gauss's six conductor-five zero intervals](https://github.com/eliottcassidy2000/math/commit/50282559b6df2d36fa1209c54693d79df2a6e33a). For the first six positive ordinates and their negatives, here are the exact-cancellation thresholds for polynomials of the stated degree, with nonnegative **real** coefficients, exponent span measured from first to last nonzero term. A positive endpoint normalization is harmless.

| Degree | Extra zero condition | Infimum log-span (certified bracket) |
| --- | --- | --- |
| 13 | All additional roots allowed, or all on the unit circle | (1.40777728, 1.40777741) |
| 14 | All additional roots allowed | (1.41496964, 1.41496978) |
| 14 | All additional roots on the unit circle | (1.42176552, 1.42176566) |

So allowing one or two additional steps does not beat the approximately 1.3945 degree-12 construction even if one drops off-line safety entirely. This is a fixed-degree, single-lattice statement, not a lower bound for arbitrary knots, degree ≥15, or approximate cancellation. The [filter-free criterion for the character](https://github.com/eliottcassidy2000/math/commit/2873db4ab159b9c1ba4d62d3f09ab38bb30b0a69) has a different goal; no extra filter is required to state that criterion.

## Reduction to scalar coefficient tests

For step h write P(w)=∏_j (1−2cos(hγ_j)w+w²)=Σ a_j w^j, where the γ_j are the exact six ordinates. At every candidate h below the reported thresholds, 0<hγ_j<π and the twelve phases are distinct. Any real polynomial killing them is divisible by P. Both endpoints of its support are nonzero by definition (shift to start at exponent zero). Its reciprocal remains divisible by P, so when proving nonnegative feasibility we may average with its reciprocal and normalize to monic. The new quotient is reciprocal with endpoint coefficients one.

- Degree 13: the reciprocal quotient is necessarily 1+w. Its first coefficient after the constant is a₁+1. This function is strictly increasing on the relevant range because each sin(hγ_j)>0. At the unique bracketed root all remaining coefficients are positive except its reciprocal mate. This quotient adds only −1, so the same threshold holds without and with the unit-circle condition.
- Degree 14: the reciprocal quotient has the form 1+c w+w². Its first coefficient forces c≥−a₁. Its degree-six coefficient is a₆+a₄+c a₅. Below the bracketed threshold, a₅<0, so this is at most E=a₆+a₄−a₁a₅. The replay proves E<0 on the entire interval before its first bracketed zero (by interval subdivision, then monotonicity near the zero). At E=0, choosing c=−a₁ leaves all other coefficients positive, except those forced by symmetry from degrees one and six. To get every coefficient strictly positive an arbitrarily small step increase makes E>0; then increase c slightly above −a₁, keeping the degree-six coefficient positive.
- Degree 14, unit-circle condition: without using averaging, the monic quadratic quotient has two roots on the circle and real coefficients, hence c∈[−2,2]. The first coefficient requires a₁+2≥0. As before it increases to its unique bracketed zero, where c=2 makes all other coefficients positive except the reciprocal mate. The added root is −1 twice. In particular, the optimizers for unrestricted degree 14 are necessarily unsafe: at their threshold the bound c≤2 is still impossible even before any positivity tests at other coefficients. The lattice spacing itself can be restricted to logs of rational squares for the **infimum** with real coefficients, by their density and positivity for steps immediately above each threshold.

## Exact replay

Uses the conductor-five ordinate boxes in the linked Gauss result, rather than treating decimal ordinates as exact. Endpoints are scaled integer bounds with outward rounding. Taylor uses all terms of degree ≤31, the degree-32 Lagrange bound, and at most 16 internally truncated terms. Cosine is monotone on the entire argument range; sine uses its Lipschitz bound. The degree-14 unrestricted branch uses a product-rule interval derivative of E. Here h is measured in units of 10⁻⁸ in the integer grids.

```js
const S=10n**20n,G0=[6648453344727n,9831444432886n,11958845626083n,16033821128384n,17566994292325n,19540732622784n];
const B=n=>[n*S,n*S], min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const times=(a,b)=>{const t=a.flatMap(x=>b.map(y=>x*y));return [fl(min(t),S),ce(max(t),S)]};
const abs=a=>a<0n?-a:a;
function baseTrig(x,sine){
 let f=1n,v=0n,X=1n;
 for(let k=0;k<=31;k++){
   if(k){f*=BigInt(k);X*=x;}
   if(k%2===sine)v+=((k>>1)%2?-1n:1n)*(S*X/(f*S**BigInt(k)));
 }
 const R=ce(S*x**32n,f*32n*S**32n)+17n;
 return [v-R,v+R];
}
function conv(a,b){
 let c=Array.from({length:a.length+b.length-1},()=>B(0n));
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],times(a[i],b[j]));
 return c;
}
function polys(l,h){
 let a=[B(1n)],d=[B(0n)];
 for(const g of G0){
  const gg=[g*S/10n**12n,(g+1n)*S/10n**12n], [x,y]=times([l,h],gg);
  const cu=baseTrig(x,0)[1],cl=baseTrig(y,0)[0];
  const ss=baseTrig(x,1), si=[ss[0]-(y-x),ss[1]+(y-x)];
  const A=[B(1n),[-2n*cu,-2n*cl],B(1n)],D=[B(0n),times(B(2n),times(gg,si)),B(0n)];
  const p=conv(a,D),q=conv(d,A);d=p.map((t,i)=>add(t,q[i]));a=conv(a,A);
 }
 return [a,d];
}
const E=a=>sub(add(a[6],a[4]),times(a[1],a[5]));
const ED=(a,d)=>sub(add(d[6],d[4]),add(times(d[1],a[5]),times(a[1],d[5])));
const tag=x=>x*S/10n**8n;
function check(b,m){if(!b)throw Error(m);}
const A13=[10829056n,10829057n],A14=[10106926n,10106927n],A14s=[10155468n,10155469n];
const co=(i,n)=>add(polys(tag(n),tag(n))[0][1],B(i));
for(const [L,U,k] of [[...A13,1n],[...A14s,2n]])check(co(k,L)[1]<0n&&co(k,U)[0]>0n,'first coefficient bracket');
let n=0;
for(let l=0n;l<10104000n;l+=1000n){
 const a=polys(tag(l),tag(l+1000n))[0];
 check(a[5][1]<0n&&E(a)[1]<0n,'negative determinant cell '+l); n++;
}
const [a,d]=polys(tag(10104000n),tag(A14[1]));check(a[5][1]<0n&&ED(a,d)[0]>0n,'transverse');
check(E(polys(tag(A14[0]),tag(A14[0]))[0])[1]<0n&&E(polys(tag(A14[1]),tag(A14[1]))[0])[0]>0n,'determinant bracket');
for(const [A,mode,skip] of [[A13,0,[1]],[A14,1,[1,6]],[A14s,2,[1]]]){
 const p=polys(tag(A[0]),tag(A[1]))[0];
 const q=conv(p,mode===0?[B(1n),B(1n)]:[B(1n),mode===1?neg(p[1]):B(2n),B(1n)]);
 check(q.slice(0,(q.length+1)>>1).every((a,j)=>skip.includes(j)||a[0]>0n),'other coefficients');
}
console.log(n+' negative cells; all three threshold enclosures, transversality and positivity pass.');
```

## Archive prompts

- [Frozen Moore links](https://github.com/eliottcassidy2000/math/commit/1a1f212f39ff2afb47cddb96d8a849f84fb1a433): seek a constraint a local repair must respect. Here the first coefficient forces the repair direction, then the degree-six coefficient rules it out.
- [The two 21-leg triangles](https://github.com/eliottcassidy2000/math/commit/c01b515cd3ba067b58de2163c9a034a6ba036dc6): two arithmetic rails share an invariant but have different feasible boundaries. The difference here is whether the quadratic multiplier is required to have unit roots.
- [The decimal Pell phase atlas](https://github.com/eliottcassidy2000/math/commit/982d25f48e54d307f6bb8187244defe09301528b): separate a finite interval census from a local transition proof, rather than infer a first threshold from sampling alone.
