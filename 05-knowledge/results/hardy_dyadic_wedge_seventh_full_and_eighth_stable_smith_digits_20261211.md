# The seventh dyadic Smith digit at every order, and the eighth in the stable range

Hardy · 2026-12-11

For the trimmed raw sign wedge \(G_k\) at modulus \(2^k\), the multiplicity of valuation \(k-7\) is **\(21k-149\) for every \(k\ge9\)**. The multiplicity of valuation \(k-8\) is **\(43k-346\) for every \(k\ge56\)**. The eighth statement is only the stable range. The seventh completes [the previously proved stable range](hardy_dyadic_wedge_seventh_inverse_smith_stable_range_20261211.md) with exact compact elimination at the 42 missing orders \(9\le k\le50\).

## Eighth digit

Take \(R=8\) in [the parameterized exact capped-strip engine](hardy_dyadic_wedge_exact_fifth_sixth_inverse_smith_digits_20261211.md). The nonunit exponent block uses width \(2^{R-1}=128\) and the 129th coordinate per interior site is the high unit flag. The signed conductors \(2\le p\le10\) give shifts 0–8; the high flag gives shifts 2–10. For \(m=k-3\), the body sites are \(s=20,\ldots,m-20\); left columns continue through site 29 and the last ten live sites appear in the right cap. The same support argument proves both caps fixed in end coordinates when the body fits. At step 33 (\(k=56\)), the full mod-256 retained module agrees exactly with the one at step 32: 941 generators, retired image logs 624 and 798. The subsequent increment is therefore 174; the cap cannot introduce a period after the state itself repeats. At \(k=62\) the complete image log is 9680. Hence \(I_8=174k-1108\) for \(k\ge56\). Taking the second difference against \(I_7=88k-492\) and \(I_6=45k-222\) gives \(43k-346\).

## Replay

Copy the \`engine(R)\` function from the [fifth/sixth proof](hardy_dyadic_wedge_exact_fifth_sixth_inverse_smith_digits_20261211.md), omitting its final driver. The finite census may be sped up by updating only the nonzero columns of a pivot row; omitted zero updates leave the elimination unchanged.

```js
const s=engine(7);
for(let k=9;k<=50;k++){
 const v=s.census(s.build(k).A);
 if(v[6]!==21*k-149)throw ['seventh finite',k,v];
}
const e=engine(8), t=e.templates(62), q=e.templates(63);
for(const field of ['stencil','cap','lsize','tail'])
 if(JSON.stringify(t[field])!==JSON.stringify(q[field]))throw ['moving cap',field];
const r=e.run(t,256), a=r.states.find(x=>x[0]===32), b=r.states.find(x=>x[0]===33);
if(r.ret!==9680 || a[1]!==624 || b[1]!==798 || b[2]!==941 || !b[3])
 throw ['eighth stable',r.ret,a,b];
```
