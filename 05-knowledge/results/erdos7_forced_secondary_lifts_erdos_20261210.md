# Erdős #7: the exceptional secondary families require literal lifts

**PROVED necessary conditions** in the [shallow exceptional five-label leaf](erdos7_surviving_grid_collision_families_erdos_20261210.md), without a 5- or 7-adic depth cap. A projected family $d$ is *unlifted* if the original 3-free cofactor $d$ occurs on that ternary leaf. This means one of $d,3d,9d$ is an actual original modulus there; it does not mean that the bare original modulus $d$ itself is present.

* In the $(5,5,7,7,q)$ pattern, if no secondary family is unlifted, at least **36** distinct families are needed, uniformly in $q$. In the $(5,5,7,35,35)$ pattern the bound is **48**.
* At exactly six families for $q=11$ or $13$, or exactly seven for $(5,5,7,35,35)$, **every** family is unlifted. The $q=11$ minimum also forces $5d$ for $d=11,13$, and the $35,35$ minimum forces $5d$ for $d=11,13,17$.
* For $q=13$ with exactly six families, the family set is $\{11,13,17,19,23,a\}$ with $a=29$ or $31$. Each $d$ in the set must have original 3-free cofactors **$d,5d,7d,35d$**. If $a=29$, the first five also require $25d$, for **29** distinct original 3-free cofactors in all. If $a=31$, all six require $25d$, the first five require $49d$, both 11 and 13 require $125d$ and $175d$, and 11 requires $245d$, for **40** distinct original 3-free cofactors.

These statements are a finite search screen conditional on a narrow leaf shape, not a resolution of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## The loss for deleting a lift

Keep the notation of the surviving-grid bound: $E\subset E_0=C_5\times C_7$, $u=\mu(E)\ge u_0$, $G=(A+1)(B+1)-1$ after alignment, $K=\int_{E_0}(G-1)_+$, and $B_q$ the separate bonus from the repeated nonsmooth original $q$, or zero. Thus $K=13/120$ in the $q$-pattern and $97/840$ in the $35,35$-pattern. Put $C=1+K/u_0$. The previous screen charged each family by $Cw(d)$.

In an individual secondary family let $b_d\in\{0,1\}$ record presence of an unlifted cofactor. As before, select one representative per distinct original cofactor and let $S_d$ count the matching representatives with a positive smooth exponent. The number of extra distinct-cofactor labels is at most $b_d+(S_d-1)_+$: with no unlifted cofactor it is exactly $(S_d-1)_+$ before merges, and with an unlifted one it is at most $S_d\le1+(S_d-1)_+$. The bonus handles a second label belonging to the same original nonsmooth cofactor, not a second distinct cofactor.

If $5^e7^f d$ is absent with $e+f>0$, the same compression argument still works on $E_0$. The aligned envelope for $S_d$ is now $G-J_{ef}$, where $J_{ef}=1_{\{A\ge e,\ B\ge f\}}$ with a zero exponent imposing no restriction. The improvement in the positive-part integral is exactly
$$
L_{ef}=\int_{E_0}\bigl[(G-1)_+-(G-J_{ef}-1)_+\bigr]
=\mu(E_0\cap\{J_{ef}=1,\ G\ge2\}).
$$
The last equality is the integer identity for subtracting one from the score. For any such omitted lift the resulting family charge is at most
$$
w(d)\left[b_d+\frac{K-L_{ef}}{u_0}\right].
$$
With no specified omission, take $L_{ef}=0$. The loss formula is $c_7/25+4/175$ at $(1,0)$, $c_5/49+6/245$ at $(0,1)$, $c_7/5^e$ for $e\ge2,f=0$, $c_5/7^f$ for $f\ge2,e=0$, and $5^{-e}7^{-f}$ when both exponents are positive. For example in the mixed case $G\ge3$ throughout the omitted rectangle.

## Finite exact screen

The total bill must exceed $9837/10000$ after adding $B_q$. For $r$ distinct families and at most $b$ unlifted, the rearrangement upper bound is
$$
(C-1)\sum_{i\le r}w_i+\sum_{i\le b}w_i+B_q,
$$
where $w_i$ are the decreasing legal caps. Both upper bounds follow just by selecting the corresponding number of strongest caps; the two lists can be nested, but this is not needed for necessity. This proves the unlifted assertions and the uniform 36/48 screen from the replay, which verifies all $q$ separately.

For $q=13$ the [previous forced-name result](erdos7_surviving_grid_collision_families_erdos_20261210.md) already requires $11,13,17,19,23$ at six families. Testing the last position gives only 29 or 31. Their maximum bills exceed the threshold by less than .008934 and .003215, respectively. Each literal cofactor stated above has deletion cost exceeding the appropriate surplus. Distinct pairs $(d,5^e7^f)$ give distinct original 3-free cofactors because all the $d$'s are coprime to 35.

The cutoff 4096 in the exact replay suffices: $w(d)\le d^{-3/4}<1/512$ beyond 4096 by the established distortion bound, and the 63rd largest in the finite bank already exceeds $1/512$.

```js
const F=(n,d=1)=>[BigInt(n),BigInt(d)];
const add=([a,b],[c,d])=>[a*d+c*b,b*d], neg=([a,b])=>[-a,b];
const sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>[a*c,b*d];
const div=([a,b],[c,d])=>[a*d,b*c], lt=([a,b],[c,d])=>a*d<b*c;
const min=(a,b)=>lt(a,b)?a:b, sum=A=>A.reduce(add,F(0));
function w(d){
 let x=d,r=F(1,d);
 for(let p=11;p<=x;p++) if(x%p===0){
   r=mul(r,p<25?F(10,7):p<100?F(100,67):F(5,3));
   while(x%p===0)x/=p;
 }
 return r;
}
const delta=F(9837,10000), C=F(31,18), C2=F(217,120);
const vals=[];
for(let d=11;d<=4096;d+=2)if(d%3&&d%5&&d%7)vals.push([d,w(d)]);
vals.sort((a,b)=>lt(a[1],b[1])?1:lt(b[1],a[1])?-1:a[0]-b[0]);
if(!lt(F(1,512),vals[62][1]))throw Error('cutoff');
const top=vals.map(t=>t[1]), bill=(r,b,B,c)=>add(add(mul(sub(c,F(1)),sum(top.slice(0,r))),sum(top.slice(0,b))),B);
for(const q of [11,13])if(!lt(bill(6,5,w(q),C),delta))throw Error('unlifted '+q);
if(!lt(bill(7,6,F(0),C2),delta))throw Error('unlifted in 35 pattern');
const qs=[11,13,17,19,23,29,31,37,41,43,47,53,25,55,65,85,95,115,145,49,77,91,119,35,175,245,0];
const expected=[44,47,51,53,55,58,58,60,61,61,62,62,42,49,51,55,56,58,60,59,58,60,62,36,60,63,48];
for(let i=0;i<qs.length;i++){
 const q=qs[i];let d=q||1,a=1,b=1;
 while(d%5===0){d/=5;a*=5;}
 while(d%7===0){d/=7;b*=7;}
 let u=q?F(3,20):F(1,7),B=F(0);
 if(q&&d===1)u=sub(u,a===1?F(7,20*b):b===1?F(23,42*a):F(1,a*b));
 if(q&&d>1)B=mul(w(d),min(F(1),div(mul(min(F(1,a),F(2,5)),min(F(1,b),F(4,7))),u)));
 const c=add(F(1),div(q?F(13,120):F(97,840),u));
 if(!lt(bill(expected[i]-1,0,B,c),delta))throw Error('no unlifted '+q);
}
const core=[11,13,17,19,23], pool=vals.filter(([d])=>!core.includes(d));
const eligible=pool.filter(([,a])=>lt(delta,add(mul(C,add(sum(core.map(w)),a)),w(13)))).map(([d])=>d);
if(String(eligible)!=='29,31')throw Error('six-family list');
for(const last of eligible){
 const D=[...core,last], margin=sub(add(mul(C,sum(D.map(w))),w(13)),delta);
 const loss=[[5,F(8,175)],[7,F(8,245)],[35,F(1,35)],[25,F(4,175)],[49,F(2,245)],[125,F(4,875)],[175,F(1,175)],[245,F(1,245)]];
 for(const [m,L] of loss){
   const req=m===5||m===7||m===35?D:m===25?(last===31?D:core):last===29?[]:m===49?core:m===245?[11]:[11,13];
   for(const d of req)if(!lt(margin,div(mul(w(d),L),F(3,20))))throw Error('q13 '+last+' '+d+' '+m);
 }
}
const M35=sub(mul(C2,sum(top.slice(0,7))),delta);
for(const d of [11,13,17])if(!lt(M35,mul(w(d),F(9,25))))throw Error('35,35 one-axis lift');
const M11=sub(add(mul(C,sum(top.slice(0,6))),w(11)),delta);
for(const d of [11,13])if(!lt(M11,div(mul(w(d),F(8,175)),F(3,20))))throw Error('11 one-axis lift');

```
