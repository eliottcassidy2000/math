# Four collared Gilbreath charts packed into diameter 312

[Weil's equal-spacing bank](https://github.com/eliottcassidy2000/math/blob/912f9f4d2fc5b47346ba604f411d456afde7393e/research/weil-gilbreath-four-collared-charts-equal-separation-wheel.md) requires start stride 210. Drop equal spacing but require the four closed seven-prime windows to be disjoint, every chart to appear once, and one common wheel-admissible translation. The sharp local diameter drops from 690 to **312**. This is not a verified prime realization.

The seven offsets in chart b are 10i+2b_i with b=(0,low,1,0,high,1,0). The [deleted tensor cell](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deleted-tensor-cell-and-projected-curvature.md) emphasizes keeping selector names; here both the named chart order and its nonuniform start positions enter as distinct coordinates. Every chart contains the common offsets 0,22,30,52,60. They occupy two residues mod 3, so chart starts must all share the remaining allowed prime-start residue mod 3. They must also have the same parity. Consecutive disjoint starts are therefore separated by at least 66 and every start displacement is divisible by 6. The shared phase mod 7 no longer forces a spacing divisible by 7: it is a two-class set, not an arithmetic progression.

Intersect the 4 translated allowed-start masks separately at primes 2,3,5,7,11,13,17,19,23. Larger primes cannot be covered by 28 sites. CRT gives the exact number as the product of the remaining mask sizes, modulo 223092870. Enumerating the two middle starts and all permutations for each possible final start, the first feasible final start is 252. At that start the complete list is:

| order | starts | phases |
|---|---|---:|
| 0213 | 0,78,168,252 | 80 |
| 0123 | 0,84,162,252 | 120 |
| 1023 | 0,84,162,252 | 60 |

No order is feasible below 252. All 24 orders fit by last start 378; the replay gives the minimum for each. The gaps 84,78,90 in the latter two orders are visibly nonuniform, but each is a multiple of 6.

## Twelve added primes suffice at a specified phase, and eleven cannot

Use order 1023, starts (0,84,162,252), and first phase 39038287 mod 223092870. Of the 129 skipped even offsets, only 21 are unguarded by the fixed small wheel. For each prime from 29 through 311 allow at most one residue class and forbid using any class occupied by a retained site. Dynamic programming tracks the unions of omitted offsets covered. A choice that adds at most one new point can be skipped and replaced by a singleton prime >312 for each residual point. This cannot increase cost and cannot block later choices. Primes >312 cannot cover two distinct offsets, so this is exact at the specified phase, not just an upper bound. The 4288 final masks give optimum 12, witnessed by guard pairs (p, offset class):
```
(31,10) (41,5) (43,14) (47,32) (53,44) (67,45)
(103,70) (107,36) (127,16) (313,66) (317,166) (331,226)
```
CRT sets the starting residue to the negative of each guard class. This covers every skipped site, including the gaps between the four windows. Dickson would realize 28 consecutive primes; no primality or Gilbreath leading-wall conclusion is asserted. The guard minimum is for the named phase, not all 260 possible phases.

```js
const P=[2,3,5,7,11,13,17,19,23];
const S=Array.from({length:4},(_,b)=>Array.from({length:7},(_,i)=>10*i+2*(i%3===1?(b>>Math.floor(i/3)&1):+(i%3===2))));
const perms=A=>A.length?A.flatMap((x,i)=>perms(A.filter((v,j)=>j!==i)).map(q=>[x,...q])):[[]];
const mod=(a,p)=>(a%p+p)%p;
const M=P.map(p=>S.map(A=>Array.from({length:p},(_,s)=>Array.from({length:p},(_,x)=>A.every(u=>mod(x+u+s,p))?1<<x:0).reduce((x,y)=>x|y,0))));
const pc=x=>{let n=0;while(x){n++;x&=x-1}return n};
function masks(o,Y){return M.map((m,i)=>Y.reduce((z,y,j)=>z&m[o[j]][y%P[i]],(1<<P[i])-1))}
function solve(){
let tested=0; const answer={};
for(let end=186;end<=630;end+=6){
for(let i=0;i<24;i++){const o=perms([0,1,2,3])[i],k=o.join("");
 if(answer[k])continue;
 for(let a=66;a<=end-132;a+=6)for(let b=a+66;b<=end-66;b+=6){
  const Y=[0,a,b,end];tested++;const L=masks(o,Y);if(L.includes(0))continue;
  const count=L.map(pc).reduce((x,y)=>x*y,1);
  if(!answer[k]||count>answer[k][2])answer[k]=[Y,L.map(pc),count];
 }
}
if(Object.keys(answer).length===24)break;
}
return {tested,answer};
}
const z=solve();console.log(z);
const front=[];
for(let a=66;a<=120;a+=6)for(let b=a+66;b<=186;b+=6)for(const o of perms([0,1,2,3])){
 const W=[0,a,b,252], m=masks(o,W);if(m.every(Boolean))front.push([o.join(""),W,m.map(pc).reduce((a,b)=>a*b,1)]);
}
if(front.length!==3||Object.values(z.answer).some(([x])=>x[3]<252))throw Error("frontier");
console.log(front);

const Y=[0,84,162,252],o=[1,0,2,3],Q=o.flatMap((k,j)=>S[k].map(x=>x+Y[j])),r=39038287;
const H=Array.from({length:157},(_,i)=>2*i).filter(i=>!Q.includes(i)&&P.every(p=>(r+i)%p));
const prime=p=>p>=2&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(d=>p%d===0);
const B=Array.from({length:284},(_,i)=>i+29).filter(prime).map(p=>[p,[...new Set(H.map(x=>x%p))].filter(t=>Q.every(y=>y%p!==t)).map(t=>[t,H.reduce((m,h,i)=>m|((h%p===t)<<i),0)]).filter(([,m])=>pc(m)>=2)]).filter(([,a])=>a.length);
let dp=new Map([[0,[]]]);
for(const [p,A] of B){const nd=new Map(dp);for(const [m,b] of dp)for(const [t,k] of A){const z=m|k;if(pc(z)-pc(m)<2)continue;const old=nd.get(z);if(!old||old.length>b.length+1)nd.set(z,[...b,[p,t]]);}dp=nd;}
let best=[H.length,[],0];for(const [m,b] of dp){const cost=b.length+H.length-pc(m);if(cost<best[0])best=[cost,b,m];}
let tail=H.filter((_,i)=>!(best[2]>>i&1)),guards=best[1].slice(),p=313;
for(let h of tail){while(!prime(p))p++;guards.push([p,h%p]);p++;}
console.log(H,B.length,dp.size,best,tail,guards);
```
