# The full 19-guard sign-lock closure also excludes additive prime powers

**FINITE-EXACT.** All 11,520 coefficient classes on the three fixed-base 19-guard supports have neither `k+2^n` nor `|k−2^n|` a prime power, for positive class members and n≥1. Together with [Neményi’s multiplicative exclusion](https://github.com/eliottcassidy2000/math/blob/6c874f17619279f256bc6f68e4e11c79d1219fd3/research/nemenyi-brier240-no-auxiliary-modulus-obstinate-closures.md#stronger-statement-on-the-multiplicative-rays), that closes all four rays for the two stated sign-lock closures. The [18-guard closure](https://github.com/eliottcassidy2000/math/blob/000ca3ec7ccba4e582cea9e00139d7792b772082/research/euclid-brier18-dihedral-prime-power-two-probe.md#extension-to-the-other-admissible-local-sign-lift) is included as a control, not a novelty claim. This does not cover all free-phase period-240 templates.

A ray value with two covering primes cannot be a prime power. With a unique covering prime q, the only candidate is a positive power of q, allowing either sign for the difference. For each existing guard p≤1321 other than q, list the residues of q, q², and so on until the first repeat. If the putative value is missing, exclude it. Otherwise record the location r modulo that list length d. Two such records are incompatible if their locations disagree modulo gcd(d,d′). This is exactly the two-probe logic used for the 18-guard closure; no new congruence on the coefficient is imposed.

| Support (showing long new guard orders) | Classes | Single-guard phase/ray cases | Signed hypotheses surviving each small guard separately | Surviving common exponent |
|---|---:|---:|---:|---:|
| 18-guard control | 3,840 | 1,075,200 | 368 | 0 |
| 19 guards: 80,240 (394783681) | 3,840 | 1,082,880 | 376 | 0 |
| 19 guards: 80,240 (46908728641) | 3,840 | 1,082,880 | 376 | 0 |
| 19 guards: 240,240 | 3,840 | 1,090,560 | 400 | 0 |

A fixed scan order for the 1,152 remaining 19-guard hypotheses finds pair conflicts only at {3,5}, {5,11}, {5,13}, {5,17}, and {11,31}, with counts 384,304,384,56,24 respectively. This does not claim those six probe primes alone would handle the separate one-probe stage. The two orders in a conflicting pair matter, not just whether each residual lane is nonempty.

## Replay

Generate `one,two` with the linked pinned sign-closure replay, which stores its residue vector keys in each support. The following extension checks only the additive rays. Taking n modulo 240 is exact for every modulus used; n=0 in the loop also represents positive multiples of 240. Since k is odd and 2^n is even for n≥1, there is no zero difference. Testing a first-repeat list allows exponent zero, so the contradiction also rules out the larger congruence family rather than depending on an exponent lower cutoff.

```js
const check=S=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
const result=[];
for(const {P,C} of S){const N=P.length,low=P.map((p,i)=>p<=1321?i:-1).filter(i=>i>=0);
 const V=P.map(p=>{let x=1;return Array.from({length:240},()=>{let a=x;x=2*x%p;return a;});});
 const lut=P.map((q,i)=>P.map((p,j)=>{if(i===j||p>1321)return null;const D=new Int32Array(p).fill(-1);let x=1,n=0;do{D[x]=n++;x=x*(q%p)%p;}while(x!==1);return [n,D]}));
 let single=0,local=0,compatible=0,hist={};
 for(const c of C)for(let e=0;e<240;e++)for(const sign of [-1,1]){
 let i=-1;const a=P.map((p,j)=>{const x=c[j]+sign*V[j][e];return x>=p?x-p:x<0?x+p:x;});
 for(let j=0;j<N;j++)if(!a[j]){if(i>=0){i=-2;break}i=j;}
 if(i===-1)throw Error("hole");if(i===-2)continue;single++;
 for(const eps of (sign===1?[1]:[-1,1])){
 const T=[];let ok=true;for(const j of low)if(j!==i){const [n,L]=lut[i][j],k=L[eps===1?a[j]:P[j]-a[j]];if(k<0){ok=false;break;}T.push([k,n,P[j]]);}if(!ok)continue;local++;
 for(let k=0;k<T.length&&ok;k++)for(let j=0;j<k;j++)if((T[k][0]-T[j][0])%gcd(T[k][1],T[j][1])){const key=[T[j][2],T[k][2]].join(',');hist[key]=(hist[key]??0)+1;ok=false;break;}
 if(!ok)continue;compatible++;

 }
 }
 result.push({P,classes:C.length,single,local,compatible,hist});
}
return result;
};
const cohort=[one,two].flatMap(O=>[...O.support.values()].map(({P,Z})=>({P,C:[...Z.keys()].map(k=>k.split(",").map(Number))})));
const T=check(cohort);
if(T.map(x=>x.local).join()!=="368,376,376,400"||T.some(x=>x.compatible!==0))throw Error(JSON.stringify(T));
console.log(T);
```
