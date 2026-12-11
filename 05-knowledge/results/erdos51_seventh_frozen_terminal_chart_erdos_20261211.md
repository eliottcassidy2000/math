# Inverse totients: a seventh frozen-terminal chart

**Proved, with exact finite certificate.** The five dyadic retention ratios hold for every odd \(D\) with \(v_3(D)\le7\), without a restriction on its other valuations. This adds one stage to the [six-stage frozen-terminal ladder](https://github.com/eliottcassidy2000/math/blob/fc7c453bbbad4055dc13be106048ff4173d22635/05-knowledge/results/kaczynski_dyadic_totient_frozen_terminal_ladder_20261211.md). It is about inverse **multiplicity**, not a solution of [Erdős #51](https://conjectures.io/problems/erdos51-erdos-51) on the least inverse ratio or of Carmichael's conjecture.

Let \(A(m)=|\varphi^{-1}(m)|\), and let \(j\) be the length of the initial absent prefix of \(5,17,257,65537\) in \(D\). For all integers \(k,h\ge0\) we obtain
\[
 A(2^{k+h}D)\ \ge\ \left\lceil c_j A(2^kD)\right\rceil,
 \qquad (c_0,c_1,c_2,c_3,c_4)=(2/3,4/5,8/9,16/17,32/33).
\]

## The new chart and the reason it can be appended

Use absorbers \(3,7,43,1033,13,19\) and terminals \(37,109,229,547,2029,3613\). An absorber can occur to arbitrary exponent; terminals in this chart occur at most simply. The terminal odd debits and dyadic grades are:
    
| terminal | odd part of \(p-1\) | \(v_2(p-1)\) |
|--:|--:|--:|
| 37 | \(3^2\) | 2 |
| 109 | \(3^3\) | 2 |
| 229 | \(3\cdot19\) | 2 |
| 547 | \(3\cdot7\cdot13\) | 1 |
| 2029 | \(3\cdot13^2\) | 2 |
| 3613 | \(3\cdot7\cdot43\) | 2 |

All six terminals are new relative to the **specific** six-stage ladder (not its catalogue of alternative banks). Each pays at least one \(3\)-valuation on being frozen. The simple-terminal chart passes every residual with \(v_3\le7\) and all 16 free Fermat masks. The saturation axes in absorber order are \((7,4,3,1,4,2)\), inclusive. There are 4800 residual rows and 76800 row-mask pairs. Caps after the first axis are one above the largest possible sum of debits: at and above such a cap the absorber must be selected and the excess merely fixes its power. The first axis needs only the actual bound 7.

Partition the odd roots by the set of new terminals occurring to exponent at least two, and by those exact powers. In the all-simple piece use the new chart after fixing the external odd base. In each other piece remove the fixed terminal prime powers, lowering \(v_3\) to at most 6 and shifting the dyadic grade by a fixed amount. Apply the previous ladder to the reduced problem. All six new terminals are outside every old ladder's moving variables and outside the Fermat switches; the removed ones stay excluded, and the remaining ones' simplicity constraints can be held in the external base. The lower chart never changes those constraints. The originally absent Fermat prefix stays absent in a divisor of \(D\), so the lower piece keeps at least the required \(c_j\). Sum before taking a ceiling. A negative shifted starting grade has zero starting count.

## Exact replay

For a subset of chart primes, add the \(p-1\) debits. At a residual coordinate \(i\), a debit smaller than the residual is allowed precisely when absorber \(i\) is selected, in which case the surplus gives its unique additional exponent. Every feasible subset thus contributes one odd root at its grade. The Fermat mask is the independent simple-switch convolution. If \(a_g\) counts odd roots of grade \(g\), the full inverse count at grade \(g\) is \(a_g+\sum_{i\le g}a_i\): an odd root gives its odd and twice-odd versions at the same grade and one version at each later grade. Compare each full count with the maximum at all earlier grades; beyond the support the count is constant. The replay checks the exact worst ratio for each initial absent-prefix length.

~~~javascript
const absorb=[3,7,43,1033,13,19];
const terminals=[37,109,229,547,2029,3613];
const usedBelow=new Set([
  3,7,43,1033,13,19,73,6553,1093,79,6199,4903,457,157,24793,127,
  5,17,257,65537
]);
const gcd=(x,y)=>y?gcd(y,x%y):x;
const ck=b=>{if(!b)throw Error("certificate failed")};
function row(p){
  ck(p>1);
  for(let q=2;q*q<=p;q++)ck(p%q!==0);
  let u=p-1,g=0;
  while(u%2===0){u/=2;g++}
  const d=absorb.map(q=>{let v=0;while(u%q===0){u/=q;v++}return v});
  ck(u===1);
  return [g,d];
}
terminals.forEach(p=>ck(!usedBelow.has(p)&&(p-1)%3===0));
const rows=[...absorb,...terminals].map(row);
const cap=absorb.map((_,i)=>1+rows.reduce((s,[g,d])=>s+d[i],0));
cap[0]=7;
ck(String(cap)==="7,4,3,1,4,2");
const top=rows.reduce((s,[g])=>s+g,0), plans=[];
for(let m=0;m<2**rows.length;m++){
  let g=0,d=absorb.map(()=>0);
  for(let i=0;i<rows.length;i++)if(m>>i&1){
    g+=rows[i][0]; rows[i][1].forEach((v,k)=>d[k]+=v);
  }
  plans.push([m,g,d]);
}
const masks=Array.from({length:16},(_,m)=>{
  let j=0,s=[0];
  while(j<4&&(m>>j&1))j++;
  for(let i=0;i<4;i++)if(m>>i&1)s.push(...s.map(g=>g+(2<<i)));
  return [j,s];
});
const best=Array.from({length:5},()=>[1,1]), a=absorb.map(()=>0);
let visited=0;
function visit(i){
  if(i<cap.length){
    for(a[i]=0;a[i]<=cap[i];a[i]++)visit(i+1);
    return;
  }
  visited++;
  const P=new Uint32Array(top+1);
  for(const [m,g,d] of plans)if(d.every((x,j)=>
    x<=a[j]&&(x===a[j]||((m>>j)&1))))P[g]++;
  for(const [j,s] of masks){
    const C=new Uint32Array(top+32);
    for(let g=0;g<P.length;g++)if(P[g])for(let u of s)C[g+u]+=P[g];
    let sum=0,peak=0;
    for(let k of C){
      sum+=k; const v=sum+k;
      if(v*best[j][1]<peak*best[j][0])best[j]=[v,peak];
      peak=Math.max(peak,v);
    }
  }
}
visit(0);
ck(visited===4800);
const out=best.map(([a,b])=>{const d=gcd(a,b);return [a/d,b/d]});
ck(String(out)==="2,3,4,5,8,9,16,17,32,33");
~~~

Search heuristic, not used as proof: first score candidate primes on small residual boxes. Then keep the exact failed profiles at saturated caps as the next search bank, so adding a prime must actually repair a witnessed deficit. In this search the last two repairs were \(109\) and \(2029\); deleting the provisional \(313\) leaves the six-term bank above. The next rung requires a compatible alternative terminal bank or a uniform new transition, not just a larger valuation cap in this replay.
