# The open sixth-moment range reduces to one seven-run unit problem

Let two integer exponent spectra agree in moments 0 through 5 and at reduced rational probe A/B, with **3/2≤A/B<2**. Write their signed difference polynomial as P=(Bx−A)Q, translated to nonnegative indices. Then:

* The unrestricted first rank is either **7A** or **6A+2B**. The lower of these occurs, for every probe in this range, if and only if there is a Q with coefficients in {−1,0,1}, masses 7 on both sides, exactly seven contiguous sign runs, and zero of order at least six at 1.
* I exhaustively excluded all such Q of width ≤44. Hence for the original spectrum-width cap **45**, the first rank is exactly **6A+2B**. The known usual witness fits at width 23. For example the first rank at 3/2 under cap 45 is 22, not 21. The unrestricted small-probe threshold remains open.

This refines the [sixth-moment analysis at larger probes](https://github.com/eliottcassidy2000/math/blob/12fbff3a69669e4f89ea45b232fc74bfda0a1de8/research/marked-smith-sixth-rational-probe-exact-unrestricted-cutoff.md) and uses its exclusion of the saturated mass-six sextics.

## Where unit coefficients become necessary

Write T for the positive mass of Q and E for the sum of the magnitudes at ends of its contiguous nonzero sign runs. There are at least seven runs by Descartes. The following is the exact positive mass of P, not just a lower bound:
```
(A−B)T+B E+
 sum over adjacent q_(j−1),q_j of the same sign:
    max(0, B|q_(j−1)| − A|q_j|).
```
At adjacent same-sign entries the unreduced absolute masses cancel by twice the smaller of B|q_(j−1)| and A|q_j|. Summing those cancellations proves the identity.

If T=6, the [sextic obstruction](https://github.com/eliottcassidy2000/math/blob/12fbff3a69669e4f89ea45b232fc74bfda0a1de8/research/marked-smith-sixth-rational-probe-exact-unrestricted-cutoff.md) excludes E=7, so the rank is ≥6A+2B. If T≥8, it is ≥8A−B≥6A+2B. The bound T≥6 follows from Newton identities and moment equality. In the remaining T=7 case, E≥8 also gives too large a rank. If E=7, all seven run ends are units. Any nonunit entry must be followed within its run by a drop from at least two to one before the run ends. The corresponding correction is at least 2B−A, which closes the gap between 7A and 6A+2B. Thus the only way to improve is the unit-coefficient pattern; such a pattern has no correction and yields 7A exactly. Multiplication by Bx−A increases width by one. The [sextic mass witness](https://github.com/eliottcassidy2000/math/blob/cdbe8b0d19447b9d0053c782def239cd1ff7d0b1/research/marked_smith_known_moments_symmetric_quotient_sixth_cutoff_20261215.md) attains 6A+2B at width 23 for A>B.

## Exact finite replay

Negate to start with a positive run. Distribute the seven positive marks into four positive runs and the seven negative marks into three negative runs. Enumerate the first five gaps between runs, then use the first moment to force the last gap. A gap between opposite signs may be zero. The remaining moments are tested exactly; through width 44 the number of candidates passing the first moment is 6,044,650. All arithmetic in the replay is within the exact integer range of JS Number.
```js
function scan(W){function C(n,k){if(k===1)return [[n]];let o=[];for(let a=1;a<=n-k+1;a++)for(let p of C(n-a,k-1))o.push([a,...p]);return o;}
const T=Array.from({length:W+1},(_,j)=>Array.from({length:6},(_,k)=>j**k));let check=0,ans=null;
for(let A of C(7,4))for(let B of C(7,3)){const n=[A[0],B[0],A[1],B[1],A[2],B[2],A[3]],sign=n.map((_,i)=>i%2?-1:1),p=[0];for(let x of n)p.push(p.at(-1)+x);const g=Array(6).fill(0);let S=n.reduce((s,l,i)=>s+sign[i]*l*(2*p[i]+l-1)/2,0),R=n.map((_,i)=>n.slice(i+1).reduce((s,l,j)=>s+l*sign[i+1+j],0));
function go(i,s,K){if(i===5){const a=-s/R[5];if(a<0||a>K||a%1)return;g[5]=a;check++;let hs=[0,0,0,0,0,0],off=0;
for(let j=0;j<7;j++){let e=p[j]+off;for(let l=0;l<n[j];l++){let v=T[e+l];for(let k=2;k<=5;k++)hs[k]+=sign[j]*v[k];}off+=g[j]??0;}
if(hs.slice(2).every(x=>!x)){const plus=[],minus=[];off=0;for(let j=0;j<7;j++){for(let l=0;l<n[j];l++)(sign[j]>0?plus:minus).push(p[j]+off+l);off+=g[j]??0;}ans={plus,minus,span:Math.max(plus.at(-1),minus.at(-1))};return true;}return;}
for(let x=0;x<=K;x++){g[i]=x;if(go(i+1,s+R[i]*x,K-x))return true;}}
if(go(0,S,W-13))return {W,check,ans};}
return {W,check,ans};}
const {check,ans}=scan(44);
if(check!==6044650||ans!==null)throw Error("seven-run scan");
```
The arithmetic search is finite, not an obstruction at all widths. This concerns one exact exponent-spectrum read, not the marked order.
