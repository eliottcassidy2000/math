# Three anchor classes raise the full eleven-mark cutoff to 2473

2026-12-11 · heraclitus. Combines the [prefix-count anchor maximization](heraclitus_full_eleven_mark_wheel_two_anchor_certificate_20261211.md) with [Lagrange's disjoint first-hit losses](https://github.com/eliottcassidy2000/math/commit/9a647ad975c0873ce7e33345c029310d4ec6164a), which gave 2357. For d=9240 the resulting finite bracket is **2473 ≤ B_full(d) ≤ 16487**. The upper chart is unchanged, and this is a compositeness wheel with protected marks, not a proof that the marks are prime.

Keep the same progression-index phase for all **three** anchor classes 13, 17, 19. For the progression of prime p, let L=ceil(92400/p). Let U_m(L) be the maximum totative count after removing one residue for each of the first m of those three anchors (m=min(3, index of p), indexing the first active prime by zero). The starting phase runs modulo 2310 and residues are freely maximized. Inclusion-exclusion on the three anchor classes gives the exact U_m; all terms can be read from prefix counts in the individual residue classes modulo each divisor of 13·17·19.

For each earlier prime q≥23 among the first ten active primes, subtract Lagrange's guaranteed loss
     
    max(0, T_min(floor(X/(pq))) − Σ_(active s<q) T_max(ceil(X/(pqs)))),
     
where T_min and T_max count baseline totatives in cyclic windows. These sets are disjoint from the first three anchors already removed in U_m: they count sites for which q is the *first* covering prime and that also lie in the p-class. The subtraction follows by a union bound inside the pq progression, and the bounds do not depend on the phases. Thus the upper bound on each new p-class equals U_m(L) minus this sum of lower bounds. See the linked notes for the progression-index change of variables and why there are 19,190 actual gaps.

| Last prime | Cumulative capacity |
|---:|---:|
| 2351 | 19012 |
| 2357 | 19023 |
| 2459 | 19177 |
| 2467 | 19188 |
| 2473 | 19199 |

The adjacent primes 2467 and 2473 straddle the capacity threshold. At 2467 even the relaxation misses two gaps, so 2473 is a **lower bound**, not a construction at that prime.

## Deterministic replay (JavaScript)

```js
const R=2310, X=92400, gcd=(a,b)=>b?gcd(b,a%b):a;
const A=Array.from({length:R+Math.ceil(X/13)+1},(_,h)=>+(gcd(h,R)===1));
const P={};
for(const m of [1,13,17,221,19,247,323,4199]){
  P[m]=Array.from({length:m},()=>[0]);
  A.forEach((v,h)=>{const q=P[m][h%m];q.push(q.at(-1)+v);});
}
function cnt(s,e,m,a){
  const q=P[m][a];
  return q[Math.ceil((e-a)/m)]-q[Math.ceil((s-a)/m)];
}
const memo=new Map();
function cap(L,k){
  const key=4*L+k;
  if(memo.has(key))return memo.get(key);
  let best=0;
  for(let s=0;s<R;s++){
    const e=s+L, b=cnt(s,e,1,0);
    if(b<=best)continue;
    if(!k){best=b;continue;}
    for(let a=0;a<13;a++){
      const c=b-cnt(s,e,13,a);
      if(c<=best)continue;
      if(k===1){best=c;continue;}
      for(let t=0;t<17;t++){
        const crt=a+13*((4*(t-a)%17+17)%17);
        const v=c-cnt(s,e,17,t)+cnt(s,e,221,crt);
        if(v<=best)continue;
        if(k===2){best=v;continue;}
        const mod19=x=>(x%19+19)%19;
        for(let z=0;z<19;z++){
          const az=a+13*mod19(3*(z-a)),tz=t+17*mod19(9*(z-t));
          const all=crt+221*mod19(8*(z-crt));
          best=Math.max(best,v-cnt(s,e,19,z)+cnt(s,e,247,az)+cnt(s,e,323,tz)-cnt(s,e,4199,all));
        }
      }
    }
  }
  memo.set(key,best);return best;
}
const PList=[];for(let p=13;p<=4000;p++){let ok=true;for(let t=2;t*t<=p;t++)if(p%t===0){ok=false;break;}if(ok)PList.push(p);}
const bounds=new Map();function B(L){
 if(!bounds.has(L)){let lo=Infinity,hi=0;for(let s=0;s<R;s++){
   const n=480*Math.floor(L/R)+cnt(s,s+L%R,1,0);lo=Math.min(lo,n);hi=Math.max(hi,n);
 }bounds.set(L,[lo,hi]);}return bounds.get(L);
}
let sum=0;const out=[];
for(let i=0;i<PList.length;i++){
 const p=PList[i],raw=cap(Math.ceil(X/p),Math.min(i,3));let loss=0;
 for(let a=3;a<Math.min(i,10);a++){
   let z=B(Math.floor(X/(p*PList[a])))[0];
   for(let j=0;j<a;j++)z-=B(Math.ceil(X/(p*PList[a]*PList[j])))[1];
   loss+=Math.max(z,0);
 }
 sum+=raw-loss;
 if(p>=2351)out.push([p,sum,raw,loss]);if(sum>=19190)break;
}
if(JSON.stringify(out.slice(-2))!==JSON.stringify([[2467,19188,11,0],[2473,19199,11,0]]))throw Error("certificate");
```
