# Exact five-read fixed optimum in the bulk staircase

The fixed five-read optimum is **9/16 + (7/9)C + (64/27)C² = 1.267068342768…**, where C=4/π² in corrected dimensionless bulk units. Its unique site geometry up to allowed translation and reflection is five consecutive sites beginning and ending on the active sheet. [Hardy's exact evaluation](https://github.com/eliottcassidy2000/math/blob/160a5335c8272a2229221c676d9ecbc0602f23d0/research/hardy-staircase-five-read-fixed-and-feedback-witnesses.md) supplies attainment. The new part is the unrestricted upper bound, with arbitrary spacings. The known feedback witness therefore improves the fixed optimum by at least **0.256466714…** at the same budget.

The [previous trace and four-active bounds](https://github.com/eliottcassidy2000/math/blob/a3a369e54b9814214cbd94472d2e33dbb5168eea/research/heraclitus-staircase-five-read-fixed-trace-gap.md) cover banks with at most two active names (slope ≤1), four active plus a separator (≤9/8), and five active (15/16). It remains to compare the 3A2I banks. For all such banks the unanimous active pattern up to sign has raw expected absolute score exactly 3. Indeed the positive-kernel perturbation couples X_0⊆X_t, with the inactive coordinates equal almost surely because their marginals are unchanged. For each exact inactive pattern, the event of all three active names occupied is then nondecreasing. Thus all four raw derivatives for the +++ branch are nonnegative; their sum is 12 by the three singleton terms. The --- branch follows by complementing signs.

For any active sign pattern with exactly one negative, write its signs s_i and its inactive signs u,v. For the two reciprocal columns b_i(j)=1/(a_i−j), set (T_j=-C\sum_{i<k}(b_i(j)-b_k(j))^2s_i s_k) and (q=C^2\det[1,b(j_1),b(j_2)]^2). The signed score is (1+uT_1+vT_2-uvq). Add its absolute value across the twelve such reference-positive cases (three outliers, four separator outcomes), then add the twelve above and divide the sum by 32. This counts all leaves by simultaneous sign reversal.

## Exhaustive unbounded-gap certificate

Order the five sites and translate the first site to 0 or 1 according to its parity. Encode each successive gap by 1,2,3 exactly, or by the classes even ≥4 and odd ≥5. The latter are represented by 4 and 5. Parity is exact. If an interval between opposite-sheet sites crosses no coarse gap, its reciprocal is exact. If it crosses a coarse gap, its reciprocal lies between zero and the signed reciprocal of the representative distance. This boxes every unbounded layout, without an assumed geometric cutoff. Dependency between entries can only make the enclosing upper bound looser.

The following integer interval replay bounds all 452 boxes other than the alternating consecutive winner by **strictly less than 9/8**. The maximum upper endpoint is 35909075087912/32000000000000, attained by the box with start 0 and gap codes (1,1,5,1). In particular, a conservative box enclosing infinitely many far layouts cannot mask a second maximizer. Together with the analytic other-sheet bounds this proves uniqueness. Even banks of fewer than five sites cannot attain equality: pad such a bank to five with a sufficiently distant site to avoid the unique optimal geometry, and use monotonicity under observing more coordinates.

```js
const Q=10n**12n;
const div=(a,b)=>a/b-(a%b<0n?1n:0n);
const I=(a,b=a)=>[a,b], point=a=>I(a*Q), frac=(a,b)=>I(div(a*Q,b),-div(-a*Q,b));
const plus=(a,b)=>I(a[0]+b[0],a[1]+b[1]), neg=a=>I(-a[1],-a[0]), sub=(a,b)=>plus(a,neg(b)), abs=a=>a<0n?-a:a;
const mul=(a,b)=>{const s=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return I(div(s[0],Q),-div(-s[3],Q));};
const sq=a=>{const v=[a[0]**2n,a[1]**2n].sort((x,y)=>x<y?-1:x>y?1:0);return I(a[0]<=0n&&a[1]>=0n?0n:div(v[0],Q),-div(-v[1],Q));};
const C=I(frac(40528n,100000n)[0],frac(40529n,100000n)[1]);
const ab=a=>abs(a[0])>abs(a[1])?abs(a[0]):abs(a[1]);
let best=0n, at, n=0;
for(let p=0;p<=1;p++)for(let g0=1;g0<=5;g0++)for(let g1=1;g1<=5;g1++)for(let g2=1;g2<=5;g2++)for(let g3=1;g3<=5;g3++){
 const D=[g0,g1,g2,g3], x=[p], A=[], J=[];
 D.forEach(g=>x.push(x.at(-1)+g)); x.forEach((v,i)=>(v%2?J:A).push(i));
 if(A.length!==3 || D.every(g=>g===1))continue;
 const R=(i,j)=>{const d=x[i]-x[j], far=D.slice(Math.min(i,j),Math.max(i,j)).some(g=>g>3), v=frac(d<0?-1n:1n,BigInt(Math.abs(d)));return far?(d<0?I(v[0],0n):I(0n,v[1])):v};
 const b=J.map(j=>A.map(i=>R(i,j))); const f=(i,j)=>sub(b[j][i],b[j][0]); const W=b.map(k=>[sq(sub(k[0],k[1])),sq(sub(k[0],k[2])),sq(sub(k[1],k[2]))]);
 const q=mul(sq(C),sq(sub(mul(f(1,0),f(2,1)),mul(f(1,1),f(2,0)))));
 let sum=12n*Q;
 for(let k=0;k<3;k++){
  const s=[1n,1n,1n];s[k]=-1n;
  const T=W.map(w=>mul(neg(C),plus(plus(mul(w[0],point(s[0]*s[1])),mul(w[1],point(s[0]*s[2]))),mul(w[2],point(s[1]*s[2])))));
  for(let u of [-1n,1n])for(let v of [-1n,1n])sum+=ab(plus(plus(point(1n),mul(point(u),T[0])),plus(mul(point(v),T[1]),mul(point(-u*v),q))));
 }
 if(sum>best){best=sum;at=[p,D]} if(sum*8n>=9n*32n*Q)throw Error("bound failed");
 n++;
}
if(n!==452)throw Error("coverage failed");console.log({n,best:String(best),denom:String(32n*Q),at});
```

This closes the fixed budget-five model, not unrestricted feedback at budget five or a result on consecutive primes.

## Exact runner-up and exact four-active subclass

The strongest **nonwinning** five-site bank has active sites (0,2,6) and inactive sites (1,3), unique up to translation/reflection. Its slope is **9/16 + (41/45)C + (64/225)C² = 1.0003032027…**. This ranks full scores; the runner-up for a single area determinant instead uses inactive (1,5).

For the 3A2I subclass, rerun the above replay with exact gaps 1 through 13 and representatives 14 and 15, using `<=15` for the four loop bounds and `g>13` for the far test. There are 33,327 nonwinning boxes. Replace the upper-bound assertion by printing `[p,D,String(sum)]` whenever `sum>=32n*Q`. The only outputs are p=0 with D=(1,1,3,1) and its reflection (1,3,1,1), both exact. Their twelve raw scores have the form 1 + y C/225 + z C²/50625, with rows indexed by outlier and columns ordered (--,-+,+-,++):
```
y = [-880,-1280,1280,880]; [-1120,-320,320,1120]; [32,832,-832,-32]
z = [-230400,230400,230400,-230400] in each row.
signs = --++; -+++; ++++.
```
The same rational interval on C confirms all those signs. The sum including unanimity is 18+(6560/225)C+(460800/50625)C², giving the claimed slope after division by 32.

For four active names and one inactive separator the earlier bound sharpens to an exact formula. With E=Σu_i² and (U=max_i u_i²) for the centered scaled reciprocal column, the argument splitting signs into 4:0, 3:1 and 2:2 shows that the slope equals
```
max(3/4+E/4, 5/8+E/8+U/2).
```
Indeed only one outlier can exceed the absolute-score floor 2 and its excess is (8U−2E−2)_+. If one of the two unit-distance sites is missing, E≤C(1+2/9+1/25) and U≤3E/4, giving slope <1. If both are present, write the unscaled column (−1,1,e,f). Then E≤(20/9)C, and E+4U = C(6+e²+f²+2|e+f|). For opposite signs this is at most C(6+2/9+2/3), while for the same sign it is maximized by magnitudes 1/3 and 1/5. The exact optimal subclass slope is thus **5/8 + (203/225)C = 0.9906568939…** and comes from both unit-distance sites and the two nearest remaining sites on the same side. This plus the trace bound for at most two active names finishes the runner-up comparison. The identity of the runner-up is not determined by the area alone.
