# Erdős #7: the surviving 5-by-7 grid forces six to eight collision families

**PROVED necessary conditions** in the [exceptional five-label ternary leaf](erdos7_five_label_exception_primary_switch_erdos_20261210.md), with $v_3(Q)\le2$. A secondary collision family is a $d>1$ coprime to 210 for which two distinct original 3-free cofactors stripping to $d$ have live labels on a full 5,7 chart not hit by any smooth rule; this is [Gauss's family definition](erdos7_exception_distinct_secondary_families_20261210.md). The required number of distinct families is at least:

| Extra-label pattern | Further restriction | Minimum |
|---|---|---:|
| $(5,5,7,7,q)$ | $q=11,13$ | 6 |
| $(5,5,7,7,q)$ | $q=175,245$ | 8 |
| $(5,5,7,7,q)$ | all other previously admissible $q$ | 7 |
| $(5,5,7,35,35)$ | none | 7 |

At exactly six families for $q=11$, the projected prime families $11,13,17,19$ are forced. For $q=13$ with six families, or for $(5,5,7,35,35)$ with seven, all of $11,13,17,19,23$ are forced. This is a restricted necessary-condition screen, not a resolution of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7); no cap on the 5- or 7-adic depths is used.

## 1. Price the smooth axes on the surviving grid

Let $E_0=C_5\times C_7$ be the complement of all original mod-5 and mod-7 strips on the given ternary leaf. Write $c_p=\mu(C_p)$. Here $c_5=2/5$, and $c_7=4/7$ in the $q$-pattern or $5/7$ in the $35,35$-pattern. The covered rows and columns are distinct because the respective extra counts used distinct labels. The set $E$ of full charts not hit by any smooth rule lies inside this grid. Put $u=\mu(E)$.

Among the remaining smooth rules keep one representative per cofactor. The pure $5^e$ rules at $e\ge2$ remove at most $1/20$ from the 5-axis, and the pure $7^f$ rules at $f\ge2$ remove at most $1/42$ from the 7-axis. These exclusions leave a product of two survivor sets. The total weight of the mixed smooth rules with both exponents positive is at most $1/24$. Thus before the remaining smooth repeats, the surviving mass is at least
$$
(c_5-1/20)(c_7-1/42)-1/24.
$$
This is $3/20$ in the $q$-pattern, and $1/7+2/35$ in the $35,35$-pattern. In the latter subtract two additional $1/35$'s, giving $u\ge1/7$.

In the $q$-pattern there is no further charge when $q$ is nonsmooth. If $q=5^a7^b$ is smooth and mixed, subtract $1/q$; if $q=5^a$ with $a\ge2$, subtract $(c_7-1/42)/q$ by including the extra pure rule on the 5-axis before the product, and symmetrically subtract $(c_5-1/20)/q$ if $q=7^b$. Denote the resulting lower bound by $u_0$.

## 2. Compress only the rectangles that can survive

For fixed $d$, let $S_d$ count one chosen representative per original $5^e7^f d$ with $e+f>0$. Use the positive-part argument of Gauss, but **compress inside $E_0$**. A positive-depth cylinder is either outside the surviving first-digit set or wholly inside it. Discard the former; move each remaining 5-cylinder to the same chosen surviving 5-branch, preserving its measure there. For each fixed 7-coordinate this maximizes the integral of $(S_d-1)_+$: among subsets of prescribed measure, nested cylinders attain all simultaneous overlap bounds $\min(v,\mu(\text{cylinder}))$; taking the supremum over those subsets of the integral of $S_d-1$ yields its positive part. Then align in the 7-coordinate in the same way. Depth zero continues to mean the whole surviving axis. Adding all possible multipliers now bounds the compressed count by $G=(A+1)(B+1)-1$, where $A,B$ are the valuations about the two alignment centers.

The computation uses **absolute Haar mass within $E_0$**. There, $\int A=c_7/4$, $\int B=c_5/6$, $\int AB=1/24$. The mass of $\{G\ge1\}$ is $c_7/5+c_5/7-1/35$. Hence
$$
\int_E S_d \le u+\int_{E_0}(G-1)_+
=u+c_7/20+c_5/42+1/24+1/35.
$$
The final four terms sum to $13/120$ or $97/840$, respectively. Thus the ordinary family charge divided by $u$ is at most $Cw(d)$ with $C=1+(13/120)/u_0$ or $1+(97/840)/u_0$, where $w$ is the previously certified cap for one projected label.

The only non-ordinary bonus is one repeated original nonsmooth $q=5^a7^b d$ in the first pattern. Its second representative can contribute only in its own 5,7 rectangle. On the grid this has mass at most $R=\min(5^{-a},c_5)\min(7^{-b},c_7)$. Thus its bonus is at most $w(d)\min(1,R/u_0)$. A family without any simultaneous, distinct original cofactors contributes no ordinary charge; the bonus is allowed whether or not its projected $d$ is in the family list.

## 3. Rational screen

By the secondary distortion bound of the [previous projection](erdos7_five_label_exception_primary_switch_erdos_20261210.md), on every chart in $E$ the total projected extra-label caps exceed $9837/10000$. Integrate, then apply the bounds above to the distinct secondary families and bonus.

The eight strongest legal caps come from the primes $11,13,17,19,23,29,31,37$, in that order. Prime caps are decreasing through the cuts in the established schedule. All composite $d$ satisfy $d\ge121$ and $w(d)\le d^{-3/4}$, already below $w(37)$. To forbid a named family at the threshold, use the next largest distinct cap instead, still retaining the full permissible bonus. The following replay verifies the table and the forced-name assertions with integer arithmetic.

```js
const F=(n,d=1)=>[BigInt(n),BigInt(d)];
const add=([a,b],[c,d])=>[a*d+c*b,b*d], neg=([a,b])=>[-a,b];
const sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>[a*c,b*d];
const div=([a,b],[c,d])=>[a*d,b*c], lt=([a,b],[c,d])=>a*d<b*c;
const min=(a,b)=>lt(a,b)?a:b, sum=A=>A.reduce(add,F(0));
const qs=[11,13,17,19,23,29,31,37,41,43,47,53,25,55,65,85,95,115,145,49,77,91,119,35,175,245];
const top=[11,13,17,19,23,29,31].map(p=>p<25?F(10,7*p):F(100,67*p));
const delta=F(9837,10000);
const w=p=>p<25?F(10,7*p):F(100,67*p);
for(const q of qs){
 let d=q,a=1,b=1;
 while(d%5===0){d/=5;a*=5;}
 while(d%7===0){d/=7;b*=7;}
 let u=F(3,20), bonus=F(0);
 if(d===1){
   const loss=a===1?mul(F(7,20),F(1,b)):
              b===1?mul(F(23,42),F(1,a)):F(1,a*b);
   u=sub(u,loss);
 }else{
   const R=mul(min(F(1,a),F(2,5)),min(F(1,b),F(4,7)));
   bonus=mul(w(d),min(F(1),div(R,u)));
 }
 const C=add(F(1),div(F(13,120),u));
 const need=q===11||q===13?6:q===175||q===245?8:7;
 if(!lt(add(mul(C,sum(top.slice(0,need-1))),bonus),delta))throw Error('q='+q);
}
const C2=add(F(1),div(F(97,840),F(1,7)));
if(!lt(mul(C2,sum(top.slice(0,6))),delta))throw Error('35,35');

const B=add(F(1),div(F(13,120),F(3,20)));
const next=F(100,67*37), exclude=(L,i)=>L.filter((_,k)=>k!==i);
for(const [q,r] of [[11,4],[13,5]]){
 for(let i=0;i<r;i++){
  if(!lt(add(mul(B,sum(exclude(top,i))),w(q)),delta))throw Error('missing core '+q+','+i);
 }
}
for(let i=0;i<5;i++)
 if(!lt(mul(C2,sum(exclude([...top,next],i))),delta))throw Error('missing 35 core '+i);

```

**Next test:** couple the surviving families' cylinder placements across more than one ternary leaf; this proof charges each family separately once within the fixed exceptional leaf.
