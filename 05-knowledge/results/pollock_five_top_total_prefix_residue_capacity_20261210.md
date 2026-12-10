# A modular capacity bound excludes the eight highest Pollock totals

Write $F(u)=(u^3-u)/6$ for $u\ge1$. For the quadratic target window $5F(C)+D$, $1\le D\le \lfloor C^2/2\rfloor$, at least **$0.68\% - o(1)$** of the targets cannot use **any** index total $5C,5C-1,\ldots,5C-7$, uniformly over $C$. If $C\equiv941\bmod945$, at least **$0.019\% - o(1)$** cannot use even the top nine totals (through $5C-8$).

There is also a stronger depth bound in every upper-subquadratic window $C^{3/2}\ll Y$ in the sense $Y/C^{3/2}\to\infty$, $Y=o(C^2)$. Uniformly in $C$, at least $2.1\cdot10^{-5}-o(1)$ of $1\le D\le Y$ cannot use the top nine totals. For $C\equiv13\bmod945$, at least $1.1\cdot10^{-4}-o(1)$ cannot use the top ten. All fractions here are fractions of the indicated windows, not fractions among already represented targets. The targets **may** be representable at lower totals; this does not settle [Pollock's five-tetrahedral conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The difference from the [maximal-total lattice cap](https://github.com/eliottcassidy2000/math/blob/1e0a37ecd1e72321510dfeaa178ec94f1e2f1263/05-knowledge/results/cauchy_pollock_maximal_center_quadratic_cap_and_pinned_asymptotic_20261210.md) is to cap the lattice supply separately in the incompatible target residues **after summing over the allowed totals**. For the top eight totals the unrestricted supply bound is already more than twice the whole window size; it would give no obstruction. The modulus $315=9\cdot5\cdot7$ leaves residues underfilled even while other residues are heavily overbudget.

## 1. The annular tuple bound at a fixed total

Fix a bounded deficit $h\ge0$ and set $u_i=C+d_i$, $\sum d_i=-h$. Then
$$
 D=-h(3C^2-1)/6+CK+J,\qquad
 K=\tfrac12\sum d_i^2,\qquad J=\tfrac16\sum d_i^3.
$$
Since $d_i\ge1-C$, one has $J\ge-(C-1)K/3$, so $1\le D\le Y\le C^2/2$ forces $K=O_h(C)$. Thus $J=O_h(C^{3/2})$, and every contributing point lies in the enlarged norm annulus
$$
       hC/2-O_h(\sqrt C)\ \le K\le\
       hC/2+Y/C+O_h(\sqrt C).
$$
For $h=0$ interpret the inner radius as zero. In the affine plane $\sum d_i=-h$ the orthogonal center differs from the origin by a fixed vector. This changes the squared radii only by $O_h(1)$. Each modulo-$P$ coordinate pattern on that plane is a translate of $P A_4$, the scaled zero-sum lattice, with covolume $P^4\sqrt5$. A ball count by the bounded fundamental domain has an error $O_{h,P}(C^{3/2})$ because the outer radius is $O_h(\sqrt C)$; the changes in the annulus endpoints just made have the same error. Tuples with repeated coordinates also cost $O_h(C^{3/2})$. On all distinct coordinates each multiset gives $120$ orderings, so one can divide by $120$ without losing the upper bound, then add back the repeated-coordinate contribution.

Put $t=Y/C^2$. Summing the affine cosets belonging to a given residue of $D$ gives
$$
 \#\{\text{unordered tuples at deficit }h,\ D\le Y,\ D\equiv r\bmod q\}
 \le Y\,\frac{\pi^2}{60\sqrt5}(h+t)\,P_h(C,r)
      +O_{h,P}(C^{3/2}).
$$
Here $P_h(C,r)$ is the proportion of coordinate residues modulo $P$ giving $\sum u_i=5C-h\bmod P$ that have $\sum F(u_i)=5F(C)+r\bmod q$. There are exactly $P^4$ residue tuples satisfying the sum. The radial coefficient follows from subtracting the two four-ball volumes: $(hC/2+Y/C)^2-(hC/2)^2=Y(h+t)$ after scaling the common volume factors. Necessarily $P$ is a period of $F\bmod q$.

Balancing integer indices minimizes the sum of $F$ at fixed total, since its successive differences increase. At total $5C+1$ the minimum increase is $F(C+1)-F(C)=C(C+1)/2>C^2/2$. Thus totals larger than $5C$ cannot affect any conclusion.

## 2. Residue capacity, not just the supply of tuples

At residue $r\bmod q$ at most $Y/q+O(1)$ distinct targets are available. Separately, the number of represented targets cannot exceed the sum of the tuple supplies of all permitted deficits. Set
$$
 B=\frac{\pi^2}{120\sqrt5},\qquad
 \mathcal U_{q,H,t}(C)=\frac1q\sum_{r\bmod q}
 \left(1-2Bq\sum_{h=0}^H(h+t)P_h(C,r)\right)_+ .
$$
The fraction of targets that do not use any deficit $0\le h\le H$ is at least $\mathcal U_{q,H,t}(C)-O_{H,P}(C^{3/2}/Y)$. In particular no Vinogradov or collision estimate is needed. The bound deliberately overcounts represented targets in every residue; it is an obstruction, not a prediction that the remaining capacity is attained.

Take $q=315$, $P=27\cdot5\cdot7=945$. The periods for $F\bmod9,5,7$ can be taken as $27,5,7$, respectively. For example $F(x+27)-F(x)=(9/2)[3x(x+27)+728]$ is divisible by nine. CRT makes $P_h(C,r)$ the product of three local probabilities. For each $(q_0,P_0)=(9,27),(5,5),(7,7)$, a fivefold discrete convolution of the point list $(u,F(u))$ on $\mathbb Z/P_0\times\mathbb Z/q_0$ counts the ordered residue patterns; its relevant entry is at $(5C-h,5F(C)+r)$ and its conditional probability is that entry divided by $P_0^4$. This is before reducing any target-level multiplicity.

For exact certification replace $B$ by the rational upper bound $36782/10^6$ (use $\pi<355/113$, $\sqrt5>2236067/10^6$). This can only decrease $\mathcal U$. The following are certified strict lower bounds with that replacement:
$$
\begin{array}{c|c|c|c}
 H&t& C\bmod945 & \mathcal U \text{ exceeds}\\ \hline
 7&1/2&\text{all}&0.0068\\
 8&1/2&941&0.00019\\
 8&0&\text{all}&0.000021\\
 9&0&13&0.00011
\end{array}
$$
For $t=o(1)$ the same limits apply because the finite residue expression is uniformly continuous in $t$ with fixed $H$ and $P$. The annulus error vanishes in all the stated windows. One could optimize the modulus or use more than residue capacity, but these are the bounds certified here.

## Exact arithmetic replay

The integer certificate computes all 945 center classes where indicated. Float arrays below store exact integers (the convolution counts and the joined weighted counts are within the exact integer range); comparison with the rational bound is done with BigInt. The finite part is small because each local distribution is tabulated only once, before the CRT join.

```js
const mod=(x,m)=>(x%m+m)%m;
function make(q,P){
 let d=new Float64Array(P*q);d[0]=1;
 const F=Array.from({length:P},(_,x)=>mod(x*(x-1)*(x+1)/6,q));
 for(let k=0;k<5;k++){
  let n=new Float64Array(P*q);
  for(let a=0;a<P;a++)for(let b=0;b<q;b++){let v=d[a*q+b];if(!v)continue;for(let j=0;j<P;j++)n[((a+j)%P)*q+(b+F[j])%q]+=v}
  d=n;
 }
 return {q,P,d,F};
}

const local=[[9,27],[5,5],[7,7]].map(([q,P])=>make(q,P)),Q=315,P=945,DP=BigInt(P)**4n;
function certificate(J,tn,td,centers) {
 const M=1_000_000n*BigInt(td)*DP, coef=2n*36782n*BigInt(Q);
 let best=M*BigInt(Q),worst=0n,bC=-1,wC=-1;
 const weight=Array.from({length:J+1},(_,l)=>td*l+tn);
 for(const C of centers) {
  const base=local.map(({q,P,F,d})=>({q,off:5*F[C%P],rows:weight.map((_,l)=>mod(5*C-l,P)*q),d}));
  let z=0n;
  for(let D=0;D<Q;D++){
    const j0=mod(D+base[0].off,9),j1=mod(D+base[1].off,5),j2=mod(D+base[2].off,7);
    let s=0;for(let l=0;l<=J;l++)s+=weight[l]*base[0].d[base[0].rows[l]+j0]*base[1].d[base[1].rows[l]+j1]*base[2].d[base[2].rows[l]+j2];
    if(!Number.isSafeInteger(s))throw Error('rounding');
    const d=M-coef*BigInt(s);if(d>0n)z+=d;
  }
  if(z<best){best=z;bC=C}if(z>worst){worst=z;wC=C}
 }
 return {J,tn,td,best,bC,worst,wC,den:M*BigInt(Q)};
}
const all=Array.from({length:P},(_,i)=>i);

if(355n**2n*1_000_000n**2n>=36782n*113n**2n*120n*2236067n)throw Error("constant");
const a=certificate(7,1,2,all), b=certificate(8,1,2,[941]);
const c=certificate(8,0,1,all), d=certificate(9,0,1,[13]);
if(a.best*10000n<=68n*a.den || b.best*100000n<=19n*b.den)throw Error("quadratic");
if(c.best*1000000n<=21n*c.den || d.best*100000n<=11n*d.den)throw Error("subquadratic");
console.log("Four exact residue barriers verified.");
```
