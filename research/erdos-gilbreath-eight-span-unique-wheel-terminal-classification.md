# Which prime screens really certify the eight-gap simplex?

The [million-prefix eight-gap span certificate](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) requires only the actual endpoint span and a small prime wheel on hypothetical marked endpoints. It suffices without any wheel from prime 211 onward. Here the early 45 prefixes are classified against **arbitrary finite prime wheels**, not just subsets of {3,5,7}.

* **Every intermediate bottom must be binary:** the wheel must contain **3, 5 and 7**. This is true even if the eighth mark is fixed to the actual eighth prime, not just bounded by it.
* **Only the eighth bottom must be binary:** the minimal wheels by inclusion are exactly **{3,5}** and **{5,7,11,13,19}**. Thus the two-prime wheel is unique at that cardinality; avoiding prime 3 costs four replacements. This is unchanged by fixing the eighth mark. Certifying just the eighth bottom does not certify the seven intermediate appends.

A hypothetical endpoint equal to a wheel prime is exempt from its own screen, as in the original proof.

## Three exclusive witnesses for intermediate safety

In each row below, the eighth marked endpoint is the true eighth subsequent prime. A weak tape is rejected exactly by the prime divisors of its *composite* marked endpoints. Thus these three tapes force their indicated primes even in the presence of arbitrarily many other wheel primes.

| Start | Eight marked endpoints | Bad bottom | Only excluding prime |
|---:|---|---|---:|
| 3 | 5, 7, 9, 11, 13, 19, 23, 29 | bottom 6 is 2 | 3 |
| 3 | 5, 7, 13, 17, 19, 23, 25, 29 | bottom 3 is 2 | 5 |
| 19 | 29, 31, 37, 41, 43, 47, 49, 53 | bottom 1 is 2 | 7 |

Sufficiency is the original three-prime certificate, which applies even when the endpoint is only capped.

## The terminal-only wheel

The tape starting at 11 with marked endpoints 13,17,19,23,25,29,31,41 has eighth bottom 2, and only its marked square 25 can cause exclusion. Thus 5 is compulsory. After imposing 5, there are 152 bad terminal tapes in the span-ball model and 99 in the fixed-endpoint model. In either model the inclusion-minimal sets of possible excluding primes are exactly
```
{3,7}, {3,11}, {3,13}, {3,19}.
```
These are literal sets of divisors, not a linear independence proxy. A wheel must hit each pair. It may include 3, or it must include every one of 7,11,13,19. The same four constraints appear even when exact equality of the final span is known. All witnesses and this complete finite antichain are checked below.

## Replay

A right edge is stored from beginning height to bottom. Appending x forms (x, |x−d_0|, …) by sequential absolute differences. No arithmetic sieve assumption about the unmarked interior sites is used.

```js
const P=[],spf=Array(300).fill(0);
for(let p=2;p<300;p++)if(!spf[p]){
 if(p>2)P.push(p);
 for(let j=p*p;j<300;j+=p)if(!spf[j])spf[j]=p;
}
const factors=x=>{
 if(!spf[x])return [];
 const a=new Set();while(x>1){const q=spf[x]||x;a.add(q);x/=q;}
 return [...a];
};
function step(E,x){return [x,...E.map(y=>x=Math.abs(x-y))];}
const rows=[];
for(let n=0,E=[];n<=44;n++){
 if(n)E=step(E,(P[n]-P[n-1])/2);
 rows.push({p:P[n],b:P[n+8],E});
}
function literal(p,X,only,depth,expect){
 const row=rows.find(r=>r.p===p);
 if(!row||row.b!==X.at(-1))throw Error("endpoint");
 if([...new Set(X.flatMap(factors))].sort((a,b)=>a-b).join()!==only.join())throw Error("exclusive");
 let E=row.E,u=p;
 for(let k=0;k<depth;k++){E=step(E,(X[k]-u)/2);u=X[k];}
 if(E.at(-1)!==expect)throw Error("literal");
}
literal(3,[5,7,9,11,13,19,23,29],[3],6,2);
literal(3,[5,7,13,17,19,23,25,29],[5],3,2);
literal(19,[29,31,37,41,43,47,49,53],[7],1,2);
literal(11,[13,17,19,23,25,29,31,41],[5],8,2);

for(const exact of [false,true]){
 const types=new Map();let bad=0;
 for(const {p,b,E} of rows){
   const A=[];
   for(let t=p+2;t<=b;t+=2){const F=factors(t);if(!F.includes(5))A.push({t,F});}
   const chosen=[];
   function dfs(k,i,u,d){
     if(k===8){
       if(d.at(-1)>1){
         bad++;
         const F=[...new Set(chosen.flatMap(o=>o.F))].sort((a,b)=>a-b);
         types.set(F.join(","),F);
       }return;
     }
     for(let j=i;j<=A.length-(8-k);j++){
       const o=A[j];if(exact&&k===7&&o.t!==b)continue;
       chosen.push(o);dfs(k+1,j+1,o.t,step(d,(o.t-u)/2));chosen.pop();
     }
   }
   dfs(0,0,p,E);
 }
 const sets=[...types.values()];
 const minimal=sets.filter(F=>!sets.some(Z=>Z.length<F.length&&Z.every(q=>F.includes(q))));
 if(bad!==(exact?99:152)||sets.length!==(exact?39:44)||
    minimal.map(a=>a.join(",")).sort().join(";")!=="3,11;3,13;3,19;3,7")
   throw Error("antichain");
}
```

The wheel classification relies on the supplied endpoint span and on the prior finite certificate for the later prefixes. It neither identifies actual intermediate prime locations nor extrapolates to infinitely many starting primes.
