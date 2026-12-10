# Erdős #7: the secondary survival product forces 12–15 families

**PROVED, conditional on the exceptional five-label ternary leaf** of a hypothetical finite distinct odd cover. The 3-adic depth is at most two; 5- and 7-adic depths are unrestricted. Let secondary collision families be as in the [surviving-grid screen](erdos7_surviving_grid_collision_families_erdos_20261210.md). That additive screen gave 6–8 families. The joint survival product gives:

| Pattern or values of $q$ | Required distinct secondary families |
|---|---:|
| $(5,5,7,7,11)$ | 12 |
| $q=13,25,35,55,65,77$ | 13 |
| $q=17,19,23,29,31,85,91,95,115$ | 14 |
| $q=37,41,43,47,49,53,119,145,175,245$ | 15 |
| $(5,5,7,35,35)$ | 14 |

This **rules out**, in particular, the six-family $q=13$ case that was [previously narrowed to two literal lift lists](erdos7_forced_secondary_lifts_erdos_20261210.md). It does not rule out a five-label leaf with more families, or resolve [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## 1. Survival at a full chart

Use the preceding grid $E\subset E_0=C_5\times C_7$, where $E$ avoids all smooth rules, $u=\mu(E)\ge u_0$, $c_5=2/5$ and $c_7=4/7$ or $5/7$. On each full chart in $E$ there is a projected problem on primes at least 11. Apply [primary-only distortion](erdos7_weighted_ternary_collision_debt_erdos_20261210.md) with one primary per distinct projected cofactor, making the primary union have mass at most $0.01627016<\alpha=1/60$. The later prime-stage distortions retain the earlier marginals; conditional on all previous prime coordinates, each residue at the current prime has probability at most $w(p)$ under this measure.

For each projected **prime** $p$, let $k_p$ count its extras after duplicate labels are merged, and put $x_p=k_p w(p)$. The union of those extras occupies at most $x_p$, conditionally on the earlier full coordinates. Thus the probability of missing every prime extra is at least $\prod_p(1-x_p)_+$; this does not require independence. The composite extra union has mass at most $W_c=\sum_{d\ {\rm composite}}k_d w(d)$. Full coverage therefore requires
$$
\prod_p(1-x_p)_+\le\alpha+W_c .
$$
Every contributing prime outside the family list is absent except possibly the projection of the repeated nonsmooth original $q$, which contributes at most one bonus and always projects to a prime in the admissible list.

## 2. Discard the heavy charts, then use convexity

Fix a rational $0<\tau<1$. For any prime family $p$, recall $k_p\le S_p+1_{\{p=q'\}}$, where $q'$ is the prime projection of the repeated nonsmooth $q$, if present. A chart with $x_p>\tau$ has $S_p\ge n_p=\lfloor\tau/w(p)\rfloor+1-1_{\{p=q'\}}$. If the bonus is outside the family list, it cannot make a chart heavy for our $\tau\ge .40$, since a single prime cap is at most $10/77$.

Write $G=(A+1)(B+1)-1$ for the aligned grid score. The [same positive-part compression](erdos7_surviving_grid_collision_families_erdos_20261210.md#2-compress-only-the-rectangles-that-can-survive) bounds the heavy measure from family $p$ by
$$
L(n_p)=\min_{0\le j<n_p}\frac{\int_{E_0}(G-j)_+}{n_p-j},
$$
also capped by $\mu(E_0)$. These are finite rational numbers: use the exact mean of $G$, subtract $j\mu(E_0)$, and add $\sum_{G<j}(j-G)\mu_{E_0}(A=a,B=b)$ over finitely many pairs. The measures on the restricted axes are unnormalized, with masses $c_5-1/5,\ c_7-1/7$ at depth 0 and $(1-1/p)p^{-a}$ at positive depth $a$.

Let $F\subset E$ be the charts that are not heavy for any prime. Write $f=\mu(F)/u$; the union bound gives $f\ge f_0=1-\sum_p L(n_p)/u_0$. For $0\le x\le\tau$, concavity of $\log(1-x)$ gives $1-x\ge(1-\tau)^{x/\tau}$. Hence on $F$,
$$
(1-\tau)^{W_p/\tau}\le\alpha+W_c,
\qquad W_p=\sum_p x_p.
$$
Let $P_0,C_0$ be upper bounds for the averages of $W_p,W_c$ on **all** of $E$, using the previous family charge $Cw(d)$, $C=1+K/u_0$, and the bonus $B_q$ in the prime ledger. If $f_0>0$, Jensen on $F$ and nonnegativity give the necessary inequality
$$
(1-\tau)^{P_0/(\tau f_0)}
\ \le\ \alpha+\frac{C_0}{f_0}.
\tag{*}
$$
Indeed dividing the total budgets by $f$ bounds the conditional budgets on $F$; decreasing $f$ weakens both sides of the necessary inequality. This keeps the substantial gap between the additive cap and the prime survival product without assuming that the same chart simultaneously maximizes all the separate families.

## 3. Exact audit of the prime/composite splits

For a given number of prime and composite families, the strongest prime options separately maximize the sum of their caps and the heavy bounds: $L(n)$ is nonincreasing and $n_p$ decreases as $w(p)$ increases. Separate the two cases where $q'$ is or is not among the prime families. Fill the ordinary slots with the highest available prime caps, and the composite slots with the highest composite caps. The cap bank through 4096 suffices because outside it $w(d)<1/512$, while the 15th retained weight of either type exceeds $1/512$.

The following finite replay checks every split with total one below the displayed lower bound. The same exclusion covers smaller totals by padding the composite budget, which increases only the right side of (*). On a split either the additive test already contradicts coverage or a $\tau$ on the hundredth grid contradicts (*). For the comparison, an upward rounding of $1000P_0/(\tau f_0)$ gives a rational power whose lower bound is no larger than the actual left side of (*); raising to the thousandth power makes the comparison exact. No logarithmic approximation is used.

```js
const z=0n, abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a;}
const F=(a,b=1)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g];};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d), sub=([a,b],[c,d])=>add([a,b],[-c,d]);
const mul=([a,b],[c,d])=>F(a*c,b*d), div=([a,b],[c,d])=>F(a*d,b*c);
const lt=([a,b],[c,d])=>a*d<b*c, min=(a,b)=>lt(a,b)?a:b;
const sum=A=>A.reduce(add,F(0)), floor=([a,b])=>Number(a/b), ceil=([a,b])=>(a+b-1n)/b;
const delta=F(9837,10000), alpha=F(1,60), one=F(1);
function weight(d){
 let x=d,r=F(1,d);
 for(let p=11;p<=x;p++)if(x%p===0){
   r=mul(r,p<25?F(10,7):p<100?F(100,67):F(5,3));
   while(x%p===0)x/=p;
 }
 return r;
}
function wPrime(p){return p<25?F(10,7*p):p<100?F(100,67*p):F(5,3*p)}
function isPrime(x){for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;}
const P=[],Q=[];
for(let d=11;d<=4096;d+=2)if(d%3&&d%5&&d%7)(isPrime(d)?P:Q).push([d,weight(d)]);
for(const A of [P,Q]){
 A.sort((x,y)=>lt(x[1],y[1])?1:lt(y[1],x[1])?-1:x[0]-y[0]);
 if(!lt(F(1,512),A[14][1]))throw Error('finite cutoff');
}
const T=new Map(), B=new Map();
const pow=(b,n)=>BigInt(b)**BigInt(n);
function tail(rows,j){
 let key=rows+':'+j;if(T.has(key))return T.get(key);
 const c7=F(rows,7), c5=F(2,5), mass=mul(c5,c7);
 let r=sub(sum([div(c7,F(4)),div(c5,F(6)),F(1,24)]),mul(F(j),mass));
 for(let a=0;a<j;a++)for(let b=0;(a+1)*(b+1)-1<j;b++){
   const v=(a+1)*(b+1)-1, A=a?F(4,pow(5,a+1)):F(1,5), D=b?F(6,pow(7,b+1)):F(rows-1,7);
   r=add(r,mul(F(j-v),mul(A,D)));
 }
 T.set(key,r);return r;
}
function heavy(rows,n){
 let key=rows+':'+n;if(B.has(key))return B.get(key);
 let r=F(2*rows,35);
 for(let j=0;j<n;j++)r=min(r,div(tail(rows,j),F(n-j)));
 B.set(key,r);return r;
}
const qs=[11,13,17,19,23,29,31,37,41,43,47,53,25,55,65,85,95,115,145,49,77,91,119,35,175,245,0];
const target=[12,13,14,14,14,14,14,15,15,15,15,15,13,13,13,14,14,14,15,15,13,14,15,13,15,15,14];
for(let i=0;i<qs.length;i++){
 const q=qs[i], rows=q?4:5;let d=q||1,a=1,b=1;
 while(d%5===0){d/=5;a*=5;}
 while(d%7===0){d/=7;b*=7;}
 let u=q?F(3,20):F(1,7), B0=F(0);
 if(q&&d===1)u=sub(u,a===1?F(7,20*b):b===1?F(23,42*a):F(1,a*b));
 if(q&&d>1)B0=mul(wPrime(d),min(one,div(mul(min(F(1,a),F(2,5)),min(F(1,b),F(4,7))),u)));
 const C=add(one,div(q?F(13,120):F(97,840),u));
 for(let np=0;np<target[i];np++){
  const list=(d>1?P.filter(([p])=>p!==d):P), patterns=[list.slice(0,np)];
  if(d>1&&np)patterns.push([[d,wPrime(d)],...list.slice(0,np-1)]);
  const nc=target[i]-1-np, Cc=mul(C,sum(Q.slice(0,nc).map(t=>t[1])));
  for(const [s,A] of patterns.entries()){
   const Cp=add(B0,mul(C,sum(A.map(t=>t[1]))));
   if(lt(add(Cp,Cc),delta))continue;
   let ok=false;
   for(let j=40;j<=94&&!ok;j++){
    const tau=F(j,100);
    const bad=sum(A.map(([p,w])=>heavy(rows,floor(div(tau,w))+1-(s===1&&p===d?1:0))));
    if(!lt(bad,u))continue;
    const f=sub(one,div(bad,u)), [L,M]=add(alpha,div(Cc,f));
    const e=ceil(mul(F(1000),div(Cp,mul(tau,f))));
    ok=(L**1000n)*(100n**e)<(M**1000n)*((100n-BigInt(j))**e);
   }
   if(!ok)throw Error('failed '+[q,np,nc,s]);
  }
 }
}

```

**Open next step:** relate the actual placements of large prime slabs on different full charts, including the composite overlaps, instead of discarding the heavy charts by a union bound.
