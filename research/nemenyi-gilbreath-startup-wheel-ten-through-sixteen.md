# The same three alternative fourth guards work from ten through sixteen appends

Extend the startup part of the [nine-gap single-span theorem](https://github.com/eliottcassidy2000/math/blob/855afdf7eaea84c74c638dd573baf7a2b71cc76c/research/shannon-gilbreath-nine-gap-span-and-three-wheel.md). On the first 45 actual prefix endpoints, 3 through 199, take k=10,...,16 hypothetical appends. Their positive half-gaps sum to at most the actual k-gap span, and **all** intermediate leading values must be binary. The minimum full wheel has four guards, and the only choices are
```
{3,5,7,11},  {3,5,7,13},  {3,5,7,17}.
```
This classification holds both with the actual kth endpoint fixed and with only an upper bound by that endpoint. It is a startup theorem; it does not extend the million-prefix nine-gap proof to sixteen appends.

In the surviving {3,5,7} language, the counts are:
```
 k     at most: total / bad     exact endpoint: total / bad
10              7015 / 1                       5229 / 1
11             12442 / 2                       9390 / 2
12             21454 / 3                      16380 / 3
13             41645 / 4                      31736 / 4
14             78739 / 5                      60040 / 5
15            143558 / 12                    109882 / 11
16            294453 / 49                    224137 / 40
```

For any bad tape, collect the prime factors of its composite marked endpoints: these are precisely the extra prime guards capable of rejecting it. In each row every bad tape's factor support contains all of 11,13,17. At least one bad tape ends at the exact kth prime and has support exactly {11,13,17}; no other fourth prime works. Both assertions are verified by exhaustive literal folds below. Testing the fixed small wheel only removes candidates; it does not presume actual primality or adjacency.

The old three guards are globally indispensable, even allowing arbitrary replacements. The [single-composite exact eighth-endpoint witnesses](https://github.com/eliottcassidy2000/math/blob/ba02dfe92d2c03ed8fc56944de12b32786155249/research/gauss-gilbreath-eight-gap-wheel-three-unique-guards.md) containing 9, 25 and 49 can each be extended with the actual consecutive primes after that endpoint. This keeps precisely their one composite endpoint and does not erase the earlier failure. Thus the necessity extends to every k>=8, not just to subwheels of {3,5,7}.

The growing bad counts and unchanged minimal factor support separate two mechanisms: more hypothetical ordered endpoints survive the span constraint, but the same named CRT witnesses still hit every bad tape through depth sixteen. This is finite.

## Exact replay

```js
const s=new Uint8Array(1000),P=[];
for(let p=2;p*p<s.length;p++)if(!s[p])for(let q=p*p;q<s.length;q+=p)s[q]=1;
for(let p=3;p<s.length;p+=2)if(!s[p])P.push(p);
const fold=(d,y)=>{let a=[y];for(let x of d){y=Math.abs(y-x);a.push(y)}return a};
const F=new Map();
function factors(v){
 if(F.has(v))return F.get(v);
 let z=v,a=[];for(let q=3;q*q<=z;q+=2)if(z%q===0){a.push(q);while(z%q===0)z/=q;}
 if(z>1&&z<v)a.push(z);F.set(v,a);return a;
}
let E=[],rows=[];
for(let n=0;n<=44;n++){if(n)E=fold(E,(P[n]-P[n-1])/2);rows.push(E);}
function run(k,exact){
 let total=0,bad=0,witnesses=[];
 for(let n=0;n<=44;n++){
  const p=P[n],last=P[n+k],V=[];
  for(let v=p+2;v<=last;v+=2)if([3,5,7].every(q=>v===q||v%q))V.push(v);
  const profile=V.map(factors);
  function go(j,t,p,d,A,loss){
   if(j===k){
    total++;
    if(loss){bad++;if(![11,13,17].every(q=>A.includes(q)))throw Error("uncovered");
      if(new Set(A).size===3)witnesses.push([n,k]);}
    return;
   }
   for(let i=t;i<=V.length-(k-j);i++){
    const v=V[i];if(exact&&((j===k-1)!==(v===last)))continue;
    const T=fold(d,(v-p)/2);
    go(j+1,i+1,v,T,A.concat(profile[i]),loss||T.at(-1)>1);
   }
  }
  go(0,0,p,rows[n],[],false);
 }
 if(!witnesses.length)throw Error("no necessity witness");
 return [total,bad];
}
const want=[[7015,1,5229,1],[12442,2,9390,2],[21454,3,16380,3],
 [41645,4,31736,4],[78739,5,60040,5],[143558,12,109882,11],[294453,49,224137,40]];
for(let k=10;k<=16;k++)
 if([...run(k,false),...run(k,true)].join()!==want[k-10].join())throw Error("census");
```
