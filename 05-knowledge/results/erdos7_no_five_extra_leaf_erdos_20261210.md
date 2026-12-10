# Erdős #7: no live ternary leaf has only five extras at depth two

**PROVED.** In a hypothetical finite distinct odd covering system with moduli greater than one and $v_3(Q)\le2$, every full 3-adic leaf not hit by a pure power of 3 has **at least six extra labels**, after merging identical projected labels and keeping one per distinct 3-free cofactor. In particular the entire exceptional five-label leaf, not just the cases with few secondary families, is impossible. There is no restriction on the 5- or 7-adic depths. This is a necessary condition in the shallow regime, not a solution to [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## 1. Remove the pure 5 and 7 strips before running the late distortion

By the [five-label classification](erdos7_shallow_ternary_five_label_classification_20261210.md), already at least five extras are needed, and the two candidate patterns at exactly five are $(5,5,7,7,q)$ and $(5,5,7,35,35)$, with $q\ne5,7$. Work on one such leaf. As in the [surviving-grid argument](erdos7_surviving_grid_collision_families_erdos_20261210.md), delete every first-digit residue of the pure modulus 5 and pure modulus 7 rules. Their exact complements $C_5,C_7$ have absolute Haar masses $c_5=2/5$, and $c_7=4/7$ or $5/7$, respectively.

**Do not fix a full $5,7$-adic chart.** Instead begin with the product of the two conditional uniform laws on $C_5,C_7$ and keep those two coordinates throughout. The two coordinates have conditional class caps
$$
\mathbb P(a\bmod 5^e)\le (5/2)/5^e,\qquad
\mathbb P(b\bmod 7^e)\le (7/4)/7^e
$$
in the first pattern, replacing $7/4$ by $7/5$ in the second. The second cap also holds after specifying the preceding full 5-coordinate, by the initial product structure. Subsequent distortions preserve this joint marginal.

For every distinct **original** 3-free cofactor with a prime factor $\ge11$, keep just one primary label. Process primes $p\ge11$ in order and distort only with these primaries. In particular this keeps one per distinct original cofactor, not one per projected cofactor after removing 5 and 7; the projection would introduce the secondary collisions that obstructed the earlier approach.

## 2. Late primary bound with the new reference caps

Use the sequential conditional comparison of [Dai–Li–Li–Yi, Lemma 2.1 and Theorem 2.6](https://arxiv.org/html/2611.15110v1#S2) with comparison multipliers for 5 and 7 as just specified. For all other primes keep the [previous primary-only thresholds](erdos7_weighted_ternary_collision_debt_erdos_20261210.md): $0.30$ through 23, $0.33$ from 29 through 97, $0.40$ up to $10^5$, and $0.50$ above that. As before the comparison in a late stage has hinge at $\delta_p$ applied to $V/(p-1)$ for $V=\prod_{\ell<p}(1+T_\ell)$, the independent exponent product from those caps. There is no charge at 5 or 7, because their joint distribution is supplied as reference; all higher smooth rules will be charged separately.

The exact replay uses $1000/571>7/4$ and $1000/714>7/5$, so no rounding understates a reference cap. It gives late primary masses respectively at most
$$
0.455166012031676803280668 < 0.456,\qquad
0.392804075013613254653591 < 0.393 .
$$
The Rosser tail is the [same tail inequality](https://arxiv.org/html/2611.15110v1#S2.SS3) as before, now with the larger third moment from the reference caps. All bounds are uniform in the labels and the (finite) period.

## 3. All three budgets leave uncovered mass

In the original Haar grid $C_5\times C_7$, the pure deeper smooth rules, one per cofactor, remove at most $1/20$ on the 5-axis and $1/42$ on the 7-axis. The remaining smooth mixed primaries cost at most $1/24$ in absolute Haar measure. Thus their joint uncovered mass is at least
$$
(c_5-1/20)(c_7-1/42)-1/24
$$
before the extra smooth labels. Divide by $c_5c_7$ to get the corresponding conditional reference mass; this remains the actual early-coordinate marginal after distortion.

* **First pattern, nonsmooth $q$:** The smooth rules leave at least $(3/20)/(8/35)=21/32$ of the reference grid. All extras at 5 and 7 have already been removed from its support. The lone nonsmooth extra has mass at most $10/77$: discard its early-coordinate conditions and use the late conditional density cap on its remaining modulus, which has a prime $\ge11$. The total possible covered fraction is less than $11/32+0.456+10/77<1$.
* **First pattern, smooth $q$:** If $q$ is mixed, the extra smooth label costs at most $1/35$ in absolute Haar. If $q$ is pure, take that extra out of its corresponding axis before multiplying; the further loss is at most $(4/7-1/42)/25$ or $(2/5-1/20)/49$, also below $1/35$. Thus the smooth rules leave at least $(3/20-1/35)/(8/35)=17/32$ of the reference grid. There is no nonsmooth extra. Total possible coverage is less than $15/32+0.456<1$.
* **Second pattern:** Subtract two further mixed labels at modulus 35 from the absolute Haar budget, leaving at least $1/7$ out of $10/35$. Hence total possible coverage is less than $1/2+0.393<1$.

So neither pattern can occur. The argument does not need to bound the number of secondary collision families: keeping both early coordinates avoids making those families in the first place.

## Exact replay

This is the fixed-point moment replay from the primary-only bound with the two reference-stage multipliers changed. At the two reference stages we advance the exponent product but do not add to the loss. All sums are in units of $10^{-24}$, with the finite-state weights rounded down and omitted mass priced by the first- and third-moment bounds.

```js
function run(G7){
const Y=100000,M=4096,E=10,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++) if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const J=primes.length,b=BigInt(J-1);
if(J!==9592||11n**9n>=b*4n**9n)throw Error('prime count or log bound');
const cd=(n,d)=>(n+d-1n)/d;
const hfun=p=>p===5?250:p<25?300:p<100?330:400;
let V=new Map([[1,W]]),m1=W,m3=W,total=0n;
for(const pp of primes) if(pp>=5){
 const p=BigInt(pp), h=BigInt(hfun(pp)), lossC=1000n-h, c=pp===5?400n:pp===7?G7:lossC, s=p-1n;
 let k1=0n,k3=0n,sc=0n;
 for(const [d,w] of V){const x=BigInt(d),v=1000n*x-h*s;
   k1+=x*w;k3+=x*x*x*w;if(v>0n)sc+=v*w;
 }
 if(k1>m1||k3>m3)throw Error('moments');
 const a=cd((m1-k1)*1000n,c*s),
       z=cd((m3-k3)*4000000000n,27n*c*h*h*s**3n);
 if(pp>=11) total+=cd(sc,c*s)+(a<z?a:z);
 const D=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map();
 for(const [d,w] of V)for(let j=0;j<=E;j++){
   const k=d*(1+j);if(k<=M)N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,v])=>v>=D).map(([k,v])=>[k,v/D]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return total+tail;
}
const first=run(571n),second=run(714n);
if(first!==455166012031676803280668n||second!==392804075013613254653591n)
 throw Error('unexpected bound');
if(1000n*first>=456n*10n**24n||1000n*second>=393n*10n**24n)throw Error('bounds');
if(456n*32n*77n+11n*1000n*77n+10n*1000n*32n>=1000n*32n*77n)throw Error('nonsmooth comparison');
if(456n*32n+15n*1000n>=32n*1000n||393n*2n+1000n>=2000n)throw Error('smooth comparison');


```
