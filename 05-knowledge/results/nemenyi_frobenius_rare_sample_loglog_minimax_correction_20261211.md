# The rare-sample Frobenius observer has a log-log correction

The [marked Poisson minimax window](https://github.com/eliottcassidy2000/math/blob/f23d19746eb2370cc13ec948e0f3d2bd577b6c1b/05-knowledge/results/kaczynski_frobenius_rare_sample_poisson_minimax_20261211.md) gives success asymptotic to \(1/\log_p(1/\rho)\) when \(\rho\) is small. The next correction is exact up to a bounded additive term in the reciprocal success:
\[
 \boxed{\quad
 \frac1{S}=L-\log_p L+O(1),\qquad L=\log_p(1/\rho).
 \quad}
\]
In fact the \(O(1)\) term is at most two in absolute value for \(L\ge4\), uniformly over odd \(p\). The **same inequalities hold for the actual finite experiment**, with \(B+1\) stages, \(n\ge1\) exact fiber-size samples, and \(\rho=n/p^B\). No Poisson limit is needed for the finite version.

The inputs are the common low pure atoms and the smallest doubled marker of the source. The improvement comes from keeping a different ambiguity bound for each stage, instead of treating all of the first \(J+1\) stages as equally near the last one.

## Upper bound on minimax success: sum a geometric tail

Let \(P_j\) be the sample-record distribution at reverse stage \(j\), under either experiment. Between \(P_0\) and \(P_j\) all marks smaller than \(p^{-j}\) carry identical information. The retained mark probability in a finite draw is \(p^{j-B}\) for each stage, and conditional on seeing none the discarded record has the same law. Consequently
\[
 \|P_j-P_0\|_{\mathrm{TV}}\le1-(1-p^{j-B})^n\le\rho p^j .
\]
For the Poisson experiment the same argument gives \(1-e^{-\rho p^j}\le\rho p^j\) (the independent low pure marks are common).

For any randomized rule let \(f_j\) be its probability of choosing \(j\) on a given record, so \(\sum_{j\le J} f_j\le1\). Its worst success \(S_{\rm rule}\) satisfies
\[
 (J+1)S_{\rm rule}
 \le\sum_{j=0}^J{\mathbb E}_{P_j}f_j
 \le1+\sum_{j=1}^J\|P_j-P_0\|_{\rm TV}
 \le1+\rho\,p^{J+1}/(p-1).
\]
Take \(J=\lfloor L-\log_p L\rfloor\). The last excess is at most \(p/[(p-1)L]\). Since \(p/(p-1)\le3/2\), \(J+1\le L+1\) and \(L\ge4\), division gives \(1/S\ge L-\log_p L-2\).

## Matching observer

Now take \(J=\lceil L-\log_p L\rceil\). If a doubled marker reports an index beyond \(J\), output the largest such index; otherwise guess uniformly among \(0,\ldots,J\). No earlier stage can report a marker beyond \(J\). For a true stage \(j>J\), its own smallest doubled marker, if present, reports exactly \(j\). Its one-draw probability is \(a p^{j-B}\) with \(a=1-1/p\) in the finite experiment, and its Poisson intensity is \(a\rho p^j\) in the limit. Thus success at every later stage is at least
\[
 1-e^{-a\rho p^{J+1}}\ \ge\ 1-e^{-(p-1)/L}\ \ge\ 1/(J+1).
\]
For the last inequality use \(p-1\ge2\), \(L\ge4\), \(\log_p L\le L/3\), and \(1-e^{-2/L}\ge 2/L-2/L^2\ge3/(2L)\). At all earlier stages success is exactly \(1/(J+1)\). Hence \(1/S\le J+1\le L-\log_p L+2\). Both cutoffs are valid in the finite experiment since \(L\le B\) and \(J\le B\).

As a sample-cost reading, in the Poisson-scaled experiment the intensity needed for a small worst-case success target \(\delta\) is \(\Theta_p(\delta\,p^{-1/\delta})\), not just \(p^{-1/\delta+o(1/\delta)}\). This follows by inverting the two bounded reciprocal inequalities; monotonicity in intensity also follows by thinning. The inverse statement for finite samples requires that this scale is above the one-draw floor; the success inequalities themselves do not.

## Replay

The code checks the one-draw total-variation and marker bounds using exact integer histograms, then the two cutoff inequalities at 25,200 settings. It is a check of the bounds, not a numerical solution of the whole minimax problem.

```js
console.log((()=>{
function law(B,j,p){
 p=BigInt(p);
 const m=new Map(), put=(k,x)=>m.set(k,(m.get(k)??0n)+x);
 for(let h=j+1;h<=B;h++)put("pure"+h,(p-1n)*p**BigInt(h-1));
 put("pure"+Math.ceil(j/2),p**BigInt(Math.floor(j/2)));
 for(let h=j;h>Math.floor(j/2);h--)put("double"+h,(p-1n)*p**BigInt(h-1));
 return m;
}
const abs=x=>x<0n?-x:x;
let tv=0,round=0;
for(const p of [3,5,7,11,17,31])for(let B=4;B<=45;B++){
 const base=law(B,0,p);
 for(let j=0;j<=B;j++){
  const v=law(B,j,p),keys=new Set([...base.keys(),...v.keys()]);
  let d=0n;for(const x of keys)d+=abs((base.get(x)??0n)-(v.get(x)??0n));
  if(d>2n*BigInt(p)**BigInt(j))throw Error("one-draw TV");
  if(v.get("double"+j)!==(j?(BigInt(p)-1n)*BigInt(p)**BigInt(j-1):undefined))throw Error("marker");
  tv++;
 }
 for(let i=0;i<100;i++){
  const L=4+i*(B-4)/100,a=(p-1)/p,x=L-Math.log(L)/Math.log(p);
  const J0=Math.floor(x),J1=Math.ceil(x);
  const upperRec=J1+1, lowerRec=(J0+1)/(1+p**(J0+1-L)/(p-1));
  const later=-Math.expm1(-a*p**(J1+1-L));
  if(later+1e-12<1/upperRec||lowerRec+1e-12<x-2||upperRec>x+2+1e-12)throw Error("rounding");
  round++;
 }
}
return {tv,round};
})());
```
