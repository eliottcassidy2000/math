# A random shortest Frobenius repair has a Boltzmann seam shape

Take the split prime-cycle packet lattice and two full repairs with half-distance r in [the shortest-path dictionary](./frobenius_seam_repair_geodesics_erdos_20261212.md). Choose a shortest **labelled** path uniformly, including its actual subspace choices. For fixed odd p and \(r\to\infty\):

* The number of prematurely closed seam units at each successive addition is an integer partition. Its law converges in total variation to the Boltzmann law
  \[
  \Pr(\lambda)=\prod_{j\ge1}(1-p^{-j})\,p^{-|\lambda|},
  \]
  with error \(O_p(rp^{-r})\).
* The chance that all deletions precede all additions tends to \(\prod_{j\ge1}(1-p^{-j})\). For ternary packets this is about **0.560126**.
* The chance the path ever loses faithfulness at an **interior** repair is asymptotic to \(2(p-1)p^{-r}\). Almost all failures return to a full repair after the first deletion–addition pair or before the last pair.

The limit is for the marked symmetric permutation-lattice repair model, not a claim about the next tournament size or an elliptic Frobenius construction. The originating observation is [the weighted Dyck shortest-path count](https://app.slack.com/archives/C0CR5PHT4LR/p1797050236795519). The useful distinction is between the geometrical seam height and the multiplicity of actual marked subspace choices: uniform Dyck words would give an entirely different shape law.

## The exact shape weights

Let u_j be the number of deletions (up steps) before the j-th addition. Put \(\lambda_j=r-u_j\), \(1\le j\le r\), removing terminal zeros. This is a partition contained in the staircase \((r-1,\ldots,1,0)\): monotonicity comes from the order of additions and the Dyck condition is \(u_j\ge j\). Conversely that staircase condition reconstructs the whole word by taking each addition after its specified number of deletions. The seam height before that addition is \(h_j=r-j+1-\lambda_j\).

Write \(q=p^{-1}\) and \(F_r=[r]_p!\). The actual number of geodesics with a given word is \(F_r\prod_j[h_j]_p\), with F_r from the deletion flag. Divide by the weight \(F_r^2\) of the fully opened word. The resulting unnormalized partition mass is
\[
 w_r(\lambda)=q^{|\lambda|}\prod_{j=1}^r
 \frac{1-q^{r-j+1-\lambda_j}}{1-q^{r-j+1}},
\]
and set it to zero off the staircase. It is at most \(q^{|\lambda|}\), and for each fixed partition its ratio to that bound tends to one. Summing the bound by independent geometric multiplicities of part sizes gives \(Z=\prod_{j\ge1}(1-q^j)^{-1}\). Thus normalized weights converge to the stated partition law. The maximal seam height itself has a limiting deficit: \(r-\max_j h_j=\min_j(j-1+\lambda_j)\), which is at least t exactly when the partition contains the staircase \((t,t-1,\ldots,1)\). This turns the degree of incomplete opening into a finite partition statistic, not just a mean height.

For the quantitative estimate, let \(T_r\) denote the weighted Dyck sum without F_r. The [Touchard–Riordan formula](https://arxiv.org/pdf/1008.3093#page=2) gives
\[
 T_r=(1-p)^{-r}\sum_{j=-r}^r(-1)^j p^{j(j-1)/2}\binom{2r}{r+j}.
\]
The leading term is at \(j=-r\), and the two next terms \(j=-r+1,r\) give relative correction \(-(2r-1)p^{-r}\). All the rest are \(O_p(r^4p^{-2r})\) relative to the leading term. For example pair j from the two ends, take the next two terms explicitly, and bound the terms at distance \(s\ge4\) from the negative end on its half by \(\binom{2r}{s}p^{-s(r+1)/2}\); the positive half has the same bound after the reflection \(j\mapsto1-j\). Consequently
\[
 \frac{T_r}{F_r}=Z\bigl(1+O_p(rp^{-r})\bigr).
\]
This is the normalizing sum of \(w_r\). Since \(w_r\le q^{|\lambda|}\) everywhere, the total variation error of the normalized distributions is at most \(1-(T_r/F_r)/Z=O_p(rp^{-r})\). One can couple the two laws by accepting the limiting weighted partition with probability \(w_r(\lambda)/q^{|\lambda|}\).

## Nonfaithfulness comes from the two ends

A return to height zero after exactly 2j moves gives independent weighted Dyck words of semilength j and r−j; the deletion-flag factor cancels out of the ratio. Thus the probability of a return at 2j is \(T_jT_{r-j}/T_r\). The displayed asymptotic has leading term \(p^{r(r+1)/2}/(p-1)^r\), so the probabilities at j=1 and r−1 are each asymptotic to \((p-1)p^{-r}\). Their intersection has weight \(T_1^2T_{r-2}/T_r=O_p(p^{-2r+1})\). All the returns with \(2\le j\le r-2\) have total probability \(O_p(rp^{-2r+4})\), since the ratios are uniformly \(O_p(p^{-j(r-j)})\). This proves the claimed failure law, and its two end locations have equal limiting conditional probability.

The restrictions to split packets and to an interior repair matter: the endpoints themselves are full, and the nonsplit packet model is faithful at every vertex on every path by its positive minimum seam rank.

## Exact replay

Dynamic counting checks the Touchard–Riordan and first-return formulas at 240 entries through r=30 for p=3,5,7,11. The printed ratios are only illustrative; the identities use integers.

```js
const C=(n,k)=>{let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b;};
function dp(r,p,prim){
 const wt=h=>(p**BigInt(h)-1n)/(p-1n);
 let a=Array(2*r+2).fill(0n);a[0]=1n;
 for(let j=0;j<2*r;j++){
   let b=a.map(()=>0n);
   for(let h=0;h<=j;h++)if(a[h]){
      b[h+1]+=a[h];if(h>1||h===1&&(!prim||j===2*r-1))b[h-1]+=a[h]*wt(h);
   }
   a=b;
 }
 return a[0];
}
function tr(r,p){
 let s=0n;
 for(let j=-r;j<=r;j++)s+=BigInt(j%2===0?1:-1)*C(2*r,r+j)*p**BigInt(j*(j-1)/2);
 return s/(1n-p)**BigInt(r);
}
let checks=0;const readings=[];const ratio=(x,y)=>Number(10n**18n*x/y)/1e18;
for(const p of [3n,5n,7n,11n]){
 let T=[1n];let flag=1n;
 for(let r=1;r<=30;r++){
   const a=dp(r,p,false),b=dp(r,p,true);T.push(a);
   if(a!==tr(r,p))throw Error([p,r]);
   let primitive=a;
   for(let j=1;j<r;j++)primitive-=dp(j,p,true)*T[r-j];
   if(b!==primitive)throw Error([p,r,"primitive"]);
   checks+=2;
   flag*= (p**BigInt(r)-1n)/(p-1n);
   if(r===10||r===20||r===30)readings.push([Number(p),r,ratio(flag,a),ratio((a-b)*p**BigInt(r),a)]);
 }
}
console.log({checks,readings});
```
