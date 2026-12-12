# Gaussian testing limit at the first anonymous residue-tree distinction

For the first-distinguishing anonymous \(k\)-probe experiment (\(k=2,4,8,\ldots\)), start from [Littlewood's posterior recursion](https://github.com/eliottcassidy2000/math/blob/d558cdb481caf24e3e507e6e000c063809be55cb/05-knowledge/results/littlewood_anonymous_residue_first_distinction_batch_complexity_20261212.md). This gives the exact limiting error after many independent first-size batches, not just the scale \(\Theta(1/I_k)\). We also obtain the leading prefactor of \(I_k\) beyond the two logarithmic terms. This is a statement about independent minimal batches, not a lower bound for arbitrary addressed or adaptive queries.

Use \(P_k,Q_k\) for the two single-batch laws, \(M_k=(P_k+Q_k)/2\), and \(h=(dP_k-dQ_k)/(dP_k+dQ_k)\) under \(M_k\). Write \(I_k=\mathbb E h^2\), \(J_k=\mathbb E|h|^3\), and \(B_k=\binom{2k}{k}p^{-4k}\).

**Results.** There is \(c>0\) for the fixed base chart such that \(J_k/I_k\le e^{-ck}\) for all sufficiently large \(k\). If \(n_k I_k\to\lambda\in(0,\infty)\), then
\[
       \operatorname{TV}(P_k^{\otimes n_k},Q_k^{\otimes n_k})
                       \longrightarrow 2\Phi(\sqrt\lambda)-1 .
\]
Here \(\Phi\) is the standard normal cdf. Thus the optimal equal-prior error tends to \(\Phi(-\sqrt\lambda)\). With \(\chi=2\log p-\log2\) and Littlewood's base-dependent linear constant \(L\), the sharper asymptotic is
\[
 I_k=\frac{\sqrt{2\pi}}{3}\sqrt{k}\,
       \exp[-\chi k\log_2 k-Lk]\,(1+O(k^{-1})).
\]

## 1. The unit posterior atoms lose their size-biased mass

The new imbalance has sibling value \(R=h_1h_2\) with weight \(2 B_k\), opposite-parent value \(-R/(2-R)\) with weight \(4B_k(1-R/2)\), and zero on the remaining stratum. Here \(h_1,h_2\) are independent midpoint copies. Define \(a_\pm=M_k(h=\pm1)\), \(a=a_++a_-\), and \(s=(a_+-a_-)/a\) if \(a>0\). If \(a=0\), all later unit masses are zero. Otherwise the exact update is
\[
 a'_+=2B_k(a_+^2+a_-^2),\qquad a'_- =2B_k a^2 .
\]
The first expression is from the sibling event \(R=1\). The negative units include sibling \(R=-1\) and the reweighted opposite event \(R=1\). Thus \(s'=(s^2-1)/(s^2+3)\in[-1/3,0]\). In particular at every later stage the unit–unit sign match probability \(p_+=(1+s^2)/2\) lies in \([1/2,5/9]\).

Let \(x=a/I_k\) be the unit mass under square-size-bias. Under the unit pairs the second moment coefficient divided by \(2B_k a^2\) is \(1+p_++(1-p_+)/3\): opposite \(R=-1\) contributes size-biased mass \(1/3\) relative to its sibling mass, though it is no longer a unit atom. On other pairs the same coefficient is at least \(4/3\). With \(u=1+p_+\) and \(\delta=(1-p_+)/3\),
\[
    x'\le\frac{ux^2}{(u+\delta)x^2+(4/3)(1-x^2)}
        \le\frac{21}{23}x .
\]
For the last inequality the ratio of the middle expression to \(x\) is increasing on \([0,1]\) (its denominator is \(4/3+c x^2\) with \(c<4/3\)), so its maximum is at 1, where \(u\le14/9,\ \delta\ge4/27\). Hence the unit atoms cannot dominate the second moment, even though they never disappear exactly.

## 2. The entire size-biased law collapses toward zero

The fixed two-probe base has finitely many posterior values: on differing strata the probes occupy distinct slots, and pooling a post-split tail within one local type does not change its posterior. All equal strata can be pooled at zero. Thus the absolute values of the nonunit atoms are at most some fixed \(\rho<1\), enlarged to at least \(1/3\). This remains true thereafter: both nonzero posterior maps have magnitude \(\le |h_1h_2|\), and the only nonunit magnitude produced by two unit inputs is \(1/3\).

The square-size-biased output law is obtained by sampling two independent square-size-biased inputs and reweighting by \(1+(2-R)^{-1}\in[4/3,2]\), then choosing the corresponding route. Therefore the joint input law is dominated by \(3/2\) times its product version. Iterate a fixed depth \(q\), where the total domination factor is finite, at most \((3/2)^{2^q-1}\). Unless some leaf of that depth-\(q\) expression is a unit, the output magnitude is at most \(\rho^{2^q}\). The probability of such a leaf goes to zero at fixed \(q\) by §1. Letting \(q\) grow shows that the square-size-biased magnitude tends to zero in probability. In particular its mean \(J_k/I_k\) tends to zero. The posterior moment recursion then gives
\[
 J_{2k}/I_{2k}\le (3/2)(J_k/I_k)^2,
\]
using the uniform coefficient upper bound 2 for the third moment and lower bound \(4/3\) for the second. Once the ratio is below \(2/3\), iteration gives the claimed exponential decrease in \(k\).

## 3. Exact threshold experiment and information prefactor

Under the product midpoint law the \(n_k\) imbalances are independent, centered, and have total variance \(n_k I_k\). The third-moment criterion gives a normal limit \(Z\sim N(0,\lambda)\) for their sum, while \(\sum h_i^2\to\lambda\) in probability (its variance is bounded by \(n_k J_k\)). Also \(\max_i|h_i|\to0\) in probability by the same third-moment bound. Expanding the two product likelihoods relative to the midpoint gives convergence to \(\exp(\pm Z-\lambda/2)\); Taylor remainders tend to zero since \(n_k J_k\to0\). Their second moments under the midpoint are \((1+I_k)^{n_k}\), bounded, so they are uniformly integrable. Half the mean absolute difference of their limits is exactly \(2\Phi(\sqrt\lambda)-1\) (the two tilted normals have means \(\pm\lambda\) and variance \(\lambda\)). This also explains why the rare singular atoms do not affect the limiting error.

Finally the size-biased law gives \(I_{2k}=3 B_k I_k^2(1+O(e^{-ck}))\): the coefficient \(1+(2-R)^{-1}\) tends to \(3/2\) with error \(O(\mathbb E|R|)\) under the biased product. Stirling yields
\[
 (-\log I_{2k})-2(-\log I_k)
     =2\chi k+\tfrac12\log k+\tfrac12\log\pi-\log3+O(k^{-1}).
\]
Set \(g(k)=-\log I_k-\chi k\log_2 k+\tfrac12\log k\). Then \(g(2k)-2g(k)=\tfrac12\log(2\pi)-\log3+O(k^{-1})\). Summing the dyadic tail using \(g(k)/k\to L\) gives \(g(k)=Lk-\tfrac12\log(2\pi)+\log3+O(k^{-1})\), proving the prefactor.

## Exact finite replay

For the base \(p=2,\ (a,b,c)=(0,1,2)\) this checks the unit-atom and moment recursions for 281 pairs of exact rational posterior atoms, up to \(k=8\). It does not substitute for the limit proof.

```js
// Node.js exact rational posterior replay on p=2, (a,b,c)=(0,1,2).
const gcd=(a,b)=>b?gcd(b,a%b):a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0){a=-a;b=-b}let d=gcd(a<0?-a:a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>Q(a*d+c*b,b*d);
const sub=(a,[c,d])=>add(a,[-c,d]);
const mul=([a,b],[c,d])=>Q(a*c,b*d);
const div=(a,[c,d])=>mul(a,[d,c]);
const pow=([a,b],n)=>Q(a**BigInt(n),b**BigInt(n));
const cmp=(a,b)=>sub(a,b)[0];
const check=x=>{if(!x)throw Error("replay failed")};
const C=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
let a=[[Q(0),Q(34,64)],[Q(1),Q(3,64)],[Q(1,3),Q(15,64)],[Q(-1,5),Q(5,64)],[Q(-1),Q(7,64)]];
const stat=(a,n)=>a.reduce((s,[[h,b],w])=>add(s,mul(w,pow([h<0?-h:h,b],n))),Q(0));
const unit=(a,h)=>a.find(([x])=>cmp(x,Q(h))===0n)?.[1]??Q(0);
let pair=0;const out=[];
for(let k=2;k<=8;k*=2){
 const V=stat(a,2),J=stat(a,3),up=unit(a,1),um=unit(a,-1),u=add(up,um);
 check(cmp(stat(a,0),Q(1))===0n);
 out.push([k,a.length,Number(V[0])/Number(V[1]),Number(J[0])/Number(J[1])]);
 if(k===8)break;
 const B=Q(C(2*k,k),2n**BigInt(4*k)),d=new Map([["0,1",[Q(0),sub(Q(1),mul(Q(6),B))]]]);
 const put=(h,w)=>{const v=d.get(h.join(","))?.[1]??Q(0);d.set(h.join(","),[h,add(v,w)])};
 for(const [x,l] of a)for(const [y,m] of a){const r=mul(x,y),f=mul(B,mul(l,m));pair++;
  put(r,mul(Q(2),f));put(div(mul(Q(-1),r),sub(Q(2),r)),mul(mul(Q(4),f),sub(Q(1),div(r,Q(2)))));
 }
 a=[...d.values()];
 check(cmp(unit(a,1),mul(mul(Q(2),B),add(pow(up,2),pow(um,2))))===0n);
 check(cmp(unit(a,-1),mul(mul(Q(2),B),pow(u,2)))===0n);
 check(cmp(div(stat(a,3),stat(a,2)),mul(Q(3,2),pow(div(J,V),2)))<=0n);
}
console.log({pair,out});
```
