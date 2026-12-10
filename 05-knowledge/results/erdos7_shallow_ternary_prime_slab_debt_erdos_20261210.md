# Erdős #7: prime-slab overlap in the shallow ternary branch

**PROVED necessary conditions, with exact replay.** Suppose a finite distinct odd cover exists and \(v_3(Q)\le2\), where \(Q\) is its period. No bound on \(v_5(Q)\) or any later exponent is imposed. As in the [weighted collision-debt test](erdos7_weighted_ternary_collision_debt_erdos_20261210.md), freeze the full \(3\)-coordinate at a leaf not hit by a pure power of 3; one distinct residue at each live \(3\)-free cofactor \(q\) is primary, and the other distinct residues at that cofactor are extras.

| Constraints at the leaf | Minimum number of extras |
|---|---:|
| No further constraint | 5 |
| No extra at cofactor 5 | 8 |
| At most one extra per cofactor | 8 |
| At most one extra per cofactor, and none at 5 | 10 |

Thus at least \(1/9\) of **all** \(3\)-adic leaves require at least eight extras: at least \(5/9\) are not hit by pure 3-powers, and the cofactor 5 can repeat on at most \(4/9\). If the original modulus 5 is absent, the latter fraction is at most \(1/9\), so at least \(4/9\) of leaves require at least eight.

Globally, at least **seven** distinct cofactors must genuinely repeat on live leaves; at least **twelve** if cofactor 5 never repeats on a live leaf; and at least **744** if none of the repeating cofactors occurs also as a bare modulus \(q\) in the original cover. These conclusions are conditional on depth at 3; they do not settle [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## 1. Pay a prime cylinder by conditional survival, not addition

Use the probability measure from the previous note, distorted only by the primary rules. The extras must cover mass greater than \(1463/2000\), and a prescribed residue modulo \(q\) has mass at most \(w(q)=q^{-1}\prod_{p\mid q}c_p\) for the same fixed thresholds \(c_p=(1-\delta_p)^{-1}\). For a prime cofactor \(p\), any \(m_p\) distinct extra residues have conditional mass at most \(m_p w(p)\), given the entire earlier prime history. Consequently their combined contribution across all prime cofactors is at most
\[
 1-\prod_p(1-m_p w(p)).
\]
This is a sequential product bound, not independence under the distorted measure: at each prime the condition of surviving the earlier prime slabs depends only on that earlier history.

For every composite cofactor \(q\) the weight is at most \(w(5)w(7)=8/147\). With at least two prime factors the two largest prime weights bound the product; for a prime power \(p^e\), \(e\ge2\), use \(w(p)/p\le (4/15)/5=4/75<8/147\). Thus if there are \(n\) extras and \(t\) of them are at prime cofactors, their total union has mass at most
\[
 1-\prod_p(1-m_p w(p))+(n-t)\frac8{147}.
\tag{1}
\]

Each \(m_p\le2\) by distinctness of the three possible original \(3\)-exponents at fixed \(q\). Where the cap is one, it is explicit in the hypotheses of the row. At a fixed \(t\), the worst pure-prime product fills the available prime slots in descending weight order, grouping two at a prime when allowed. For cap two this follows by exchange: for two weights \(a\ge b\), among feasible arrangements of one, two, or three marks the smallest product respectively puts \(1,2,2\) on \(a\). For two marks, \(1-2a\le (1-a)(1-b)\). For three, \((1-2a)(1-b)\le(1-a)(1-2b)\). For cap one choose the largest \(t\) weights. Omit the weight at 5 if that cofactor has no extras. Then maximize (1) over \(0\le t\le n\). The four first excluded budgets, in the table's order, are \(n=4,7,7,9\), with maxima below \(0.723810,0.725153,0.711204,0.710083\), respectively. They are strictly below the required \(0.7315\); all smaller budgets are excluded by monotonicity of the relaxation. There is no assertion of sharpness at the surviving budgets.

## 2. Apply the depth cap again when integrating

Let \(\nu\) be Haar measure on the \(3\)-coordinate. Pure 3-powers have union measure at most \(1/3+1/9=4/9\). For any repeated cofactor \(q\), its extra-label count integrates to at most \(4/9\): bill a deeper active rule only if a shallower rule at that \(q\) is also active. Only exponents 1 and 2 can be billed; at any depth there is at most one rule. If there is no bare \(q\), then only exponent 2 can be billed, contributing at most \(1/9\). Duplicate labels or incompatible branches only decrease these numbers. This also proves the claims on the fraction of leaves with no extra at 5.

Integrate the preceding note's necessary inequality \(\sum_q w(q)(k_q(b)-1)_+>1463/2000\), where \(k_q(b)\) is the number of distinct live labels. If \(J\) is the list of genuinely repeating cofactors on live leaves, this gives
\[
  \sum_{q\in J}w(q)>\tfrac54\cdot\tfrac{1463}{2000}
   =\tfrac{7315}{8000}.
\]
If none is bare, the lower bound is \(5\cdot1463/2000=1463/400\). The exact upper sums of the largest six weights, the largest eleven excluding 5, and the largest 743 are bounded by \(0.869731,\ 0.912883,\ 3.657465\), respectively, all below the relevant thresholds \(0.914375,\ 0.914375,\ 3.6575\).

To check the weight cut without missing moduli, \(c_p\le p^{1/4}\) for all \(p\ge5\): check \(5,7,11,13\) directly and use \(c_p\le2\) for \(p\ge17\). Hence \(w(q)\le q^{-3/4}\). For \(q>20000\) this is already less than the rounded upper weight of the 743rd entry (and so less than the cutoffs for the smaller sums). Sorting the finite upward-rounded weights gives a valid upper sum over **all** cofactors.

**Open.** The prime-slab product exploits genuine conditional independence bounds on prime coordinates, while composite extras are still charged additively. A stronger second projection would follow the actual labels of the composite catalysts in the missing 5-residue fibers, rather than treating equal composite bills as interchangeable.

## Exact replay (Node.js)

```js
const S=10n**15n;
const cp=p=>p===5?750n:p<25?700n:p<100?670n:600n;
const primes=[5,7,11,13,17,19,23,29,31,37,41];
const lim=1463n, den=2000n;
const add=([n,d],[u,v])=>[n*v+u*d,d*v];
const lt=([n,d],[u,v])=>n*v<u*d;
const top=(cap,allow5,n)=>{
 const P=allow5?primes:primes.slice(1);
 let mx=[0n,1n], where=-1;
 for(let t=0;t<=n;t++){
  let u=1n,v=1n,k=t;
  for(const p of P){
   const z=Math.min(cap,k),a=BigInt(p)*cp(p);
   u*=a-1000n*BigInt(z);v*=a;k-=z;
  }
  if(k)throw Error('prime list too short');
  const x=add([v-u,v],[BigInt(n-t)*8n,147n]);
  if(lt(mx,x)){mx=x;where=t;}
 }
 if(!lt(mx,[lim,den]))throw Error('local union bound failed');
 const [m,d]=mx;
 return [cap,allow5,n,where,((m*S+d-1n)/d).toString()];
};
console.log([top(2,true,4),top(2,false,7),top(1,true,7),top(1,false,9)]);

const ws=[];
for(let q=5;q<=20000;q+=2)if(q%3){
 let x=q,N=S,D=BigInt(q);
 const take=p=>{N*=1000n;D*=cp(p);};
 for(let p=5;p*p<=x;p++)if(x%p===0){take(p);while(x%p===0)x/=p;}
 if(x>1)take(x);
 ws.push([(N+D-1n)/D,q]);
}
ws.sort((a,b)=>a[0]>b[0]?-1:a[0]<b[0]?1:0);
const topSum=(a,k)=>a.slice(0,k).reduce((z,x)=>z+x[0],0n);
const no5=ws.filter(x=>x[1]!==5);
const A=topSum(ws,6),B=topSum(no5,11),C=topSum(ws,743);
if(20000n**3n*ws[742][0]**4n<=S**4n ||
   8000n*A>=7315n*S || 8000n*B>=7315n*S || 400n*C>=1463n*S)
 throw Error('global cofactor bound failed');
console.log([A.toString(),B.toString(),C.toString(),ws[742][0].toString()]);
```
