# Erdős #25: bounded co-live overlap components keep the logarithmic startup saving

**PROVED for structured finite banks.** Start with \(M\ge1\) tests \(n\equiv a_i\bmod q_i\), choose a core modulus \(D\), and for each \(t\bmod D\) look at tests that are live on \(n=t+Dm\). Put \(c_i=q_i/(q_i,D)\). In each chart, connect the live tests with \(c_i>1\) whenever their \(c_i\)'s have a common prime. Suppose its connected components have at most \(b\) vertices, uniformly over charts, with \(1\le b=o(\log j)\) (in particular, any fixed \(b\) works). Internal overlaps and reuse of primes between disjoint charts are unrestricted. If the Haar mass of at least \(j\) matches is \(\mu\ge e^{-(I_0+o(1))j}\) for fixed \(I_0\ge0\), then every interval of length
\[
 X\ge D\exp\!\left(C b j+(I_0+\varepsilon)\frac{j\log(M+1)}{\log j}\right)
\]
has \((1+o(1))\mu X\) hits, uniformly in phases and origin, for any fixed \(\varepsilon>0\) and sufficient \(C=C(I_0,\varepsilon)\). When all \(c_i>1\), the \(Cbj\) term can be dropped by an arbitrarily small increase in the coefficient of \(j\log M/\log j\). This extends the [coprime-private result](erdos25_coprime_private_core_split_startup_erdos_20261211.md) and [Weil's chart-local separation](https://github.com/eliottcassidy2000/math/commit/dba78db772f9011c5f59b5d44102acfc8d61d7c2). It does not find an affordable core for arbitrary Erdős #25 inputs.

## 1. On the quotient, whole components are independent

Writing \(g_i=(q_i,D)\), liveness means \(t\equiv a_i\bmod g_i\). In a live chart divide by \(g_i\):
\[
 (D/g_i)m\equiv (a_i-t)/g_i\bmod c_i .
\]
The coefficient is a unit modulo \(c_i\), even if \(D\) and \(c_i\) share a prime. A live \(c_i=1\) is always matched; count such tests deterministically and subtract them from the target. A nonpositive remaining target means the whole chart is a hit.

For each nontrivial overlap component let \(Y_\nu\) be its number of live matches (at most \(b\)) and \(p_\nu=\Pr(Y_\nu>0)\) under quotient Haar. Different components have coprime joint periods, so their complete states are independent. A local state is just a Boolean function of at most \(b\) indicator bits, with a multilinear expansion of coefficient mass at most \(3^b\): expand the satisfying bit patterns as products of indicators and complements. Multiplying these expansions does not require independence inside a block. Each product of individual residue indicators is one residue modulo its lcm or the empty set; both have count error at most one on a quotient interval.

## 2. Split by the cheapest private modulus in a block

Use \(Y=\max\{(b+1)^2,\exp(\log(M+1)/(\log j)^2)\}\). Put a component into the head if any of its live private moduli is at most \(Y\). There are at most \(Y\) such components, since representatives with the same nontrivial private modulus would be in one component. For the tail, assign a prime divisor to each private modulus. No prime can be assigned more than \(b\) times in a chart. For factors \(>Y\) with assigned prime \(\le Y\) the reciprocal charge is at most \(b\); for prime between \(Y\) and \(M^2\) use its reciprocal at most \(b\) times; larger primes contribute at most \(1/M\) altogether. By [Mertens](https://geodesic.mathdoc.fr/item/JRAM_1874__78_148244/), this yields
\[
 \delta:=\sum_{\rm tail}p_\nu\le\sum_{\rm tail}\sum_{i\in\nu}1/c_i
 =O(b\log\log j).
\]
If \(Y>M^2\), use \(M/Y\le1/M\) directly. Every tail component has \(p_\nu\le b/Y\le1/4\). Only the **number of selected components**, not the number of matched tests inside them, will be truncated at the expensive tail scale.

## 3. Bracket the event by its active component sets

Call a component active when \(Y_\nu>0\), and write \(\lambda_A\) for the sum of head active probabilities. For a chart with \(\lambda_A\le C_0j+1\), discard for the lower bound, and cover for the upper bound, the overflow of at least \(R_A=K_A j\) active head blocks or at least
\[
 R_L=\left\lceil (I_0+\varepsilon/3)j/\log j\right\rceil
\]
active tail blocks. Round \(R_A\) to an integer. The covering polynomials are the corresponding binomial moments. Their Haar costs are bounded respectively by \((e\lambda_A/R_A)^{R_A}\) and \((e\delta/R_L)^{R_L}\). Choose \(K_A\) large enough for the former to be \(o(e^{-(I_0+1)j})\); the latter is \(o(\mu)\).

For each remaining possible exact active set \(S_A,S_L\), specify its nonzero **component states**, retaining those combinations whose total reaches the chart quota. It remains only to enforce avoidance of unselected blocks. For \(z\) active unselected components, use even-order Bonferroni for \(1_{z=0}\), and its adjacent odd-order lower bound. Their difference is \(\binom z d\) at an even upper order \(d\), and the upper is nonnegative. Use orders \(d_A=K'_A j\) (rounded even) and \(d_L=2\lceil(\log j)^2\rceil\). Combine these two brackets by upper product and lower
\[
 U_A^+U_L^+-(U_A^+-U_A^-)U_L^+-U_A^+(U_L^+-U_L^-).
\]
This avoids multiplying signed lower polynomials. Attached to the exact selected states, the sum brackets the event after the indicated overflow correction.

Under the quotient Haar law, conditioning on selected states leaves the unselected components independent and unchanged. For the tail, the avoidance probability is at least \(e^{-2\delta}\), and its bracket width at most \(\delta^{d_L}/d_L!\); the relative error is \(o(1)\). For the head, the width is at most \(\lambda_A^{d_A}/d_A!\) **in absolute terms**: some unselected component could be certainly active, so there is no uniform relative denominator here. The sum of probabilities of the selected positive-state tuples, before charging their avoidance, is at most \(\prod_\nu(1+p_\nu)\le e^{\lambda_A+\delta}\). Choose \(K'_A\) sufficiently large that this multiplier times the head width is \(o(e^{-(I_0+1)j})\). The other error is \(o(1)\) times the true truncated hit probability, since the tail width is relative and we can separate the exact head avoidance from its absolute error. This proves a Haar gap \(o(\mu)+o(1)\mu_t\) in each chart, with \(\mu_t\) its exact hit probability.

For an overloaded chart \(\lambda_A>C_0j+1\), trim head components to active mean in \([C_0j,C_0j+1]\). The probability of fewer than \(j\) active blocks in this subbank is at most \(2^je^{-C_0j/2}\); choose \(C_0>2(I_0+2+\log2)\). Use constant 1 above and a signed lower bracket for at least \(j\) active blocks in the trimmed head below. Its Haar width at even excess order \(m\) is at most \(2^{j+m}(e(C_0j+1)/(j+m))^{j+m}\) by the [signed moment formula](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md), so \(m=Kj\) sufficiently large makes the gap \(o(\mu)\). This treatment does not assume that a chart's full head load is bounded.

## 4. Count terms, not private products

The selected blocks and avoidance polynomials use a total of \(O(j)\) head components and at most \(R_L+d_L\) tail components per term. At each selected block there are at most \(2^b\) original bit patterns and expansion cost \(3^b\). Therefore the total Boolean coefficient mass in one chart is at most
\[
 E=\exp(O(bj))(Y+1)^{O(j)}(M+1)^{R_L+d_L}.
\]
CRT gives arithmetic error at most \(DE\) over all quotient intervals; rounding their lengths relative to \(X/D\) costs at most \(D\). The logarithm of the error per chart is \(O(bj)+(I_0+\varepsilon/3+o(1))j\log(M+1)/\log j\). The claimed interval length absorbs this even relative to \(\mu\), with the extra \(Cbj\) paying absolute factors if a chart can already hit from deterministic marks. Averaging the Haar errors proves the theorem.

If no residual is deterministic, some chart has hit mass at least \(\mu\) and must hit at least \(k=\lceil j/b\rceil\) active blocks. Its total active load is at least \((k/e)\mu^{1/k}=j^{1-o(1)}\) by the factorial tail. Its total reciprocal load is at most \(b\sum_{p\le M^2}1/p+1/M\) by the prime-witness argument. Hence \(\log\log M\ge j^{1-o(1)}\), and \(bj\) is negligible compared with \(j\log M/\log j\). The result in particular retains the original exponent for fixed-size overlap components.

The raw upper estimate can be used in the previous [activated saturation criterion](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md) if actual fine-rule moduli reach the structured startup and the bank masses are summable. The raw lower estimate is not an activated lower estimate.

## Exact finite replay

The toy banks include inconsistent residue intersections within a block and a private quotient sharing a prime with \(D\). The replay checks the exact core quotient and direct finite counts against the expanded block brackets and CRT error in two core models, with negative as well as positive window starts.

```js
const ck=(x,s)=>{if(!x)throw Error(s);};
const mod=(x,q)=>(x%q+q)%q;
const pop=m=>m?1+pop(m&(m-1)):0;
const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
const cut=(u,k)=>{let z=0n;for(let i=0;i<=k;i++)z+=(i%2?-1n:1n)*C(u,i);return z;};
const c=[4,6,7,49,11],d=[5,1,5,1,5],a=[1,2,0,14,6],D=5,Q=12*49*11;
const gcd=(x,y)=>y?gcd(y,x%y):x;
function polynomial(m,j,RA,RL,upp,A,L){
 const H=A.map(g=>pop(m&g)).filter(Boolean),T=L.map(g=>pop(m&g)).filter(Boolean);
 let ans=upp?C(H.length,RA)+C(T.length,RL):0n;
 for(let h=0;h<1<<H.length;h++)for(let t=0;t<1<<T.length;t++){
  if(pop(h)>=RA||pop(t)>=RL)continue;
  const sum=H.reduce((z,x,i)=>z+((h>>i&1)?x:0),0)+T.reduce((z,x,i)=>z+((t>>i&1)?x:0),0);
  if(sum<j)continue;
  const x=H.length-pop(h),y=T.length-pop(t),B=cut(x,4),C0=cut(y,2);
  ans+=B*C0-(upp?0n:(B-cut(x,3))*C0+B*(C0-cut(y,1)));
 }
 return ans;
}
let charts=0,windows=0,incompatible=0;
for(let t=0;t<D;t++){
 let live=0;const r=[];
 for(let i=0;i<c.length;i++)if(mod(t-a[i],d[i])===0){
  live|=1<<i;for(let z=0;z<c[i];z++)if(mod(t+D*z-a[i],c[i])===0){r[i]=z;break;}
 }
 const A=[3&live],L=[12&live,16&live];
 const mon=Array(32).fill(0n);
 for(let m=live;;m=live&(m-1)){
  let ok=true,q=1;
  for(let i=0;i<c.length;i++)if(m>>i&1){
   q=q*c[i]/gcd(q,c[i]);for(let k=0;k<i;k++)if(m>>k&1)ok&&=mod(r[i]-r[k],gcd(c[i],c[k]))===0;
  }
  if(!ok)incompatible++;
  if(ok)mon[m]=BigInt(Q/q);
  if(!m)break;
 }
 for(const u of [-31,0,14])for(const X of [1,93,311])for(let j=1;j<=5;j++)for(let R=1;R<=2;R++)for(const upp of [false,true]){
  let l1=0n,mean=0n,actual=0n,npts=0;
  const vals=Array.from({length:32},(_,m)=>polynomial(m,j,2,R,upp,A,L));
  for(let m=live;;m=live&(m-1)){
   let z=0n;for(let k=m;;k=m&(k-1)){z+=((pop(m)-pop(k))%2?-1n:1n)*vals[k];if(!k)break;}
   mean+=z*mon[m];l1+=z<0n?-z:z;if(!m)break;
  }
  for(let n=u;n<u+X;n++)if(mod(n,D)===t){
   let m=0;
   for(let i=0;i<c.length;i++){
    const x=mod(n-a[i],c[i]*d[i])===0,y=!!(live>>i&1)&&mod((n-t)/D-r[i],c[i])===0;
    ck(x===y,"chart residue");if(x)m|=1<<i;charts++;
   }
   const w=vals[m],h=BigInt(pop(m)>=j);ck(upp?w>=h:w<=h,"bracket");
   npts++;actual+=w;
  }
  const E=actual*BigInt(Q)-mean*BigInt(npts);
  ck(E<=l1*BigInt(Q)&&-E<=l1*BigInt(Q),"CRT discrepancy");windows++;
 }
}
console.log({charts,windows,incompatible});

```

For the second core model replace the declaration of \(c,d,a,D,Q\) by

```js
const c=[4,6,7,49,11],d=[2,2,5,1,5],a=[1,2,0,15,6],D=10,Q=12*49*11;
```

and use the general quotient formula in the phase line, `mod((t-a[i])/d[i]+(D/d[i])*z,c[i])===0`.
