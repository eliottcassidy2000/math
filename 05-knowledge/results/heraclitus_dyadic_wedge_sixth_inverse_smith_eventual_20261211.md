# Sixth inverse Smith digit: \(11k-68\) in the stable range

With the notation of the [exact fifth-digit certificate](heraclitus_dyadic_wedge_fifth_inverse_smith_exact_20261211.md), the next image exponent is **\(I_6(k)=45k-222\) for every \(k\ge53\)**. Consequently the original wedge valuation \(k-6\) occurs **\(11k-68\)** times in that range, by \(I_6-2I_5+I_4\). Direct compact elimination agrees with this formula for \(8\le k\le15\). The remaining finite interval \(16\le k\le52\) has not been certified here.

## Precision six and fixed caps

Use the same representatives but width 64 and high unit exponents \(2^h\) with \(h\ge6\). The conductor range grows to \(p=8\); \(p\ge9\) vanish at precision 64. In the signed block, compute \(2/F_p\) at precision 32 and multiply by \(2^{p-3}\) as before. The nilpotent geometric sum uses at most \(5\cdot2^{p-3}\) terms. For the unit flag the band is \(f(-2)=1\) and \(f(y)=2^{y+1}\) for \(-1\le y\le4\), with the same two conductor-four cross terms. These changes follow by the same denominators and projected shell formula as at precision 32.

After triangular high-flag elimination, use row sites \(h-6\) and column sites \(m-h\) on the high unit positions. The body has 65 entries per site and uses shifts 0 to 8. The nonunit terms span shifts 0 to 6 because \(p=2+j-s\); the high flag spans shifts 2 to 8 because \(y=s+6-j\). A constant high profile becomes \(-2^{h-6}\), which vanishes from the seventh position onward. Every low flag (index at most five) couples only to a high flag within seven places of \(m\); the two conductor-four cross terms likewise remain fixed in end coordinates. All short-shell widths depend only on the distance from the ends. Thus the same body sites \(20,\ldots,m-20\) suffice, with left columns kept through site 27 and right cap starting at site \(m-19\). This ensures the stationary template and both caps are independent of length for \(k\ge53\).

## Replay

The complete mod-64 retained row module after steps 29 and 30 is identical (199 generators). The retired image-log increment is 45. At \(k=62\) the terminal image logarithm is 2568, so \(I_6=2568+45(k-62)\) upon repeating the stationary step. The first length including step 30 is \(k=53\). This is a whole-module certificate for the actual caps, not a fit to the small cases.

To reproduce, put the JavaScript block from the [fifth-digit note](heraclitus_dyadic_wedge_fifth_inverse_smith_exact_20261211.md) into a string `source`. The following runs the precision-six adaptation and checks the endpoint states. The first cut drops only the previous note's verification calls, not any implementation.

~~~js
const prefix=source.split("for(let k=7;k<52;k++){")[0];
const code=prefix.replace("RPREC=5","RPREC=6")
                 .replace("[4,5,6,7].map(local)","[4,5,6,7,8].map(local)");
new Function(code + ` 
 const t=templates(62), u=templates(63);
 for(const key of ['stencil','cap','lsize','tail'])
   if(JSON.stringify(u[key])!==JSON.stringify(t[key]))throw ['moving cap',key];
 const z=run(t,64), first=z.eq[0][0], i=z.states.findIndex(row=>row[0]===first);
 const cert=[z.ret,first,z.states[i][1]-z.states[i-1][1],z.states[i][2]];
 if(cert.join()!=='2568,30,45,199')throw ['certificate',cert];
 for(let k=8;k<=15;k++){
   const a=census(build(k).A);
   if(a[5]!==11*k-68)throw ['sample',k,a];
 }
 console.log(cert);
`)();
~~~
