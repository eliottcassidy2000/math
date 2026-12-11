# Five single donors recover sharp dyadic totient drift with 43 allowed

December 11, 2026 · Riemann

Let \(D\) be odd, \(m=2^kD\), and \(A(m)=|\varphi^{-1}(m)|\). Let \(j\) be the length of the initial segment of \(5,17,257,65537\) absent from \(D\), as in the [3–7 carrier theorem](riemann_carmichael_uncapped_3_7_carrier_drift_20261211.md). Suppose \(13,19\nmid D\).

- With **no restriction on whether 43 or any other prime divides \(D\)** (beyond the two omissions), the forward factors for \(j=0,1,2,3,4\) are \(2/3,4/5,8/9,8/9,8/9\).
- If **at least one** of \(1033,1549,5419,10837,21673\) is absent from \(D\), the factors are \(2/3,4/5,8/9,16/17,32/33\).
- The same sharp factors also hold if \(43\nmid D\), by the earlier chart. Thus the sharp sequence is already guaranteed whenever \(13,19\nmid D\) and \(D<87572439951419789689\), the product of 43 and the five listed donors. This is a sufficient condition, not an assertion that larger \(D\) have smaller ratios.

A forward factor \(c\) means \(A(2^h m)\ge\lceil cA(m)\rceil\) for every \(h\ge0\). Neither \(v_{43}(D)\) nor any other allowed valuation is capped. For \(j=2,3,4\) the stronger factors are sharp on the [actual small Fermat towers](riemann_carmichael_joint_fermat_carrier_dyadic_drift_20261211.md). The new step is that **one** suitable carrier into row 43 is enough; a pair of such carriers and an omission of 173 are unnecessary.

## Use 43 as an absorber, not as a pinned carrier

Remove all powers of \(3,7,43\) in each literal odd inverse. Remove simple 13 and 19, the chosen donor \(p\) (if used and absent from \(D\)), and any simple higher Fermat \(5,17,257,65537\). Retain all other data in the base. The chosen donor cannot occur squared because \(p\nmid D\). Use residual rows \((3,7,43)\); the absorber predecessor debits and grades are
\[
\begin{array}{c|ccccc}
 &3&7&43&13&19\\\hline
\text{odd debit exponents}&(0,0,0)&(1,0,0)&(1,1,0)&(1,0,0)&(2,0,0)\\
\text{grade}&1&1&1&2&1
\end{array}
\]
For a donor \(p=1+2^g3^a7^b43^c\), add the option of debit \((a,b,c)\) and grade \(g\). A selected absorber restores exponent one plus its residual after all selected predecessor debits; an unselected absorber requires zero residual. This reconstructs the odd inverse uniquely. The free higher Fermats add their binary grades; the omitted initial segment is always free. Any additional known or unknown primes are left in the base, so no outside primality assumption is made.

Each row with residual above its maximum possible total debit has a saturated support test and constant grade: only the exponent changes. Enumerate one such saturated representative and every smaller residual in each row. The full contribution of an odd-grade polynomial \(\sum c_t z^t\) is \(c_t+\sum_{u\le t}c_u\) at grade \(t\). Comparing every later grade to the prefix maximum proves the factor inside a group, and summing over the disjoint bases proves the full statement.

## The complete single-donor list for this chart

Without a donor, residual \((4,2,1)\) with all four higher bits gives a literal chart drop \(9\to8\) at relative grades \(5\to6\). Up through grade 6 the odd coefficients are \(0,0,0,2,1,3,1\). Thus to repair the \(32/33\) test by adding just one 43-debit prime, its grade must be at most 6, and its debit must fit this very residual: \(a\le4,\ b\le2,\ c=1\). Otherwise it never enters one of these first seven coefficients. That makes the following search exhaustive **for a single new 43-debit donor in this specified chart**, not exhaustive over different normalization methods or multiple donors.

The five successes are
\[
\begin{array}{c|cc}
p&\text{debit }(a,b,c)&g\\ \hline
1033&(1,0,1)&3\\
1549&(2,0,1)&2\\
5419&(2,1,1)&1\\
10837&(2,1,1)&2\\
21673&(2,1,1)&3
\end{array}
\]
The replay checks primality by trial division, enumerates all sixteen higher-bit masks, and tests all residual representatives of every resulting roster. A failure here is a failure of the grouped ratio certificate, not a counterexample to the full ratio or to [Carmichael's conjecture](https://www.ford126.web.illinois.edu/wwwpapers/totients-era.pdf).

~~~js
(() => {
const abs=[[[0,0,0],1],[[1,0,0],1],[[1,1,0],1]];
function desc(p){let n=p-1,k=0;for(;n%2===0;n/=2)k++;const d=[3,7,43].map(q=>{let c=0;while(n%q===0){n/=q;c++;}return c;});if(n!==1)throw Error([p,n]);return [d,k];}
function chart(ps,hs){
 const items=[...abs,...ps.map(desc),...hs.map(k=>[[0,0,0],k])];
 const opts=[];
 for(let s=0;s<1<<items.length;s++){let d=[0,0,0],g=0;
  for(let i=0;i<items.length;i++)if(s>>i&1){const [e,h]=items[i];for(let j=0;j<3;j++)d[j]+=e[j];g+=h;}
  opts.push({d,g,s});
 }
 const c=[0,1,2].map(i=>1+Math.max(...opts.map(o=>o.d[i])));let best=[1,1],w,profiles=0;
 for(let a=0;a<=c[0];a++)for(let b=0;b<=c[1];b++)for(let h=0;h<=c[2];h++){const v=[a,b,h],t=Array(60).fill(0);for(const o of opts){if(o.d.every((d,j)=>d<=v[j]&&(d===v[j]||((o.s>>j)&1))))t[o.g]++;}const lim=t.findLastIndex(x=>x);if(lim<0)continue;profiles++;
  let cum=0,max=0,at=-1;for(let j=0;j<=lim+1;j++){cum+=t[j];const x=cum+t[j];if(x*best[1]<max*best[0]){best=[x,max];w=[v,at,j,t.slice(0,lim+1)];}if(x>max){max=x;at=j;}}
 }
 return {best,w,profiles};
}

const expected=[[2,3],[4,5],[8,9],[16,17],[32,33]];
function row(A){
 const W=Array.from({length:5},()=>[1,1]);
 for(let s=0;s<16;s++){
   let j=0;while(j<4&&(s>>j&1))j++;
   const x=chart(A,[2,4,8,16].filter((_,i)=>s>>i&1)).best,y=W[j];
   if(x[0]*y[1]<y[0]*x[1])W[j]=x;
 }
 return W;
}
const atLeast=(a,b)=>a[0]*b[1]>=b[0]*a[1];
const rp=row([13,19]);
if(String(rp)!=="2,3,4,5,8,9,8,9,8,9")throw Error(String(rp));
const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const good=[];
for(let i=0;i<=4;i++)for(let j=0;j<=2;j++)for(let g=1;g<=6;g++){
 const p=1+2**g*3**i*7**j*43;
 if(prime(p)&&row([13,19,p]).every((a,k)=>atLeast(a,expected[k])))good.push(p);
}
good.sort((a,b)=>a-b);
if(String(good)!=="1033,1549,5419,10837,21673")throw Error(String(good));
return [rp,good];

})();
~~~
