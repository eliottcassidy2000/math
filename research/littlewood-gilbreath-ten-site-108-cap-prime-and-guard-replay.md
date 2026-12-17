# The ten-site cap-108 word on actual primes, and the cost of making it consecutive

The [sharp gap-cap search](https://github.com/eliottcassidy2000/math/blob/4a643f2951e17aaeea315c46b5185e7ca63e57b0/research/littlewood-gilbreath-ranked-shores-sharp-induced-cycle-gap-caps.md) gives a unique cap-108 ten-site configuration up to reflection. Its half-slot offsets are (V=(0,12,24,60,102,151,205,259,265,271)). I checked both orientations on primes through 10^9 (last marked prime at most the cutoff). There are exactly two occurrences as selected primes: the forward start 715144169 has 20 additional interior primes; the reflected start 979152509 has 25. Neither is consecutive.

A separate modular calculation gives **31 to 38 additional guard primes**, after forced holes at 3, 5, and 7, to block all unmarked sites in the span. The lower bound is a capacity relaxation, not an exact guard optimum. The upper bound is a legal explicit CRT pattern, not an assertion of an actual consecutive occurrence. Both counts are invariant under reflecting (V).

## Proof and replay

Use half-slots for the guard calculation, where a hole h modulo an odd q means the start is −2h modulo q as a full integer. The only holes at 3,5,7 are respectively 2,3,1; after using them 115 unmarked slots survive. Branch on each of 11,13,17,19, choosing one legal hole or skipping. In each of the 3,744 branches compute, for every larger prime through 271, the maximum number of survivors that one legal hole can hit. Each prime above 271 can hit at most one. Even if overlaps are ignored, the largest k individual capacities must sum to at least the number of survivors, giving the lower bound. For the upper bound the listed bank hits 106 survivors and the remaining nine can each have a private prime >271. This parallels the [cap-ten fold-39 guard calculation](https://github.com/eliottcassidy2000/math/blob/c4479baab812cd066ba9685a854276f3af92110d/research/gilbreath-fold39-cap-ten-extremizers-no-occurrence-below-1e21.md), but here it is necessary to treat a much larger residual site set.

For the prime tuple replay, first CRT-filter 2 through 23, then test every marked integer by exact trial division. Starts at most 23 are checked separately so that divisibility by a prime equal to the site is not mistaken for compositeness.

```js
const v=[0,12,24,60,102,151,205,259,265,271], N=10**9;
const P=[];
for(let p=2;p<=31622;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
function prime(n){if(n<2)return false;for(const p of P){if(p*p>n)return true;if(n%p===0)return false;}return true;}
function tuples(v){
 const a=v.map(x=>2*x);let M=1,R=[0];
 for(const p of P.filter(p=>p<=23)){const S=[];for(const r of R)for(let j=0;j<p;j++){const b=r+j*M;if(a.every(x=>(x+b)%p))S.push(b);}R=S;M*=p;}
 let checked=0;const found=[], A=new Set(a);
 function check(b){if(a.every(x=>prime(b+x))){let extras=0;for(let x=2;x<a.at(-1);x+=2)if(!A.has(x)&&prime(b+x))extras++;found.push([b,extras]);}}
 for(let b=3;b<=23;b+=2)check(b);
 for(const r of R)for(let b=r;b+a.at(-1)<=N;b+=M)if(b>23){checked++;check(b);}
 return [checked,found];
}
const result=[tuples(v),tuples(v.map(x=>271-x).reverse())];
if(JSON.stringify(result)!=="[[126528,[[715144169,20]]],[126501,[[979152509,25]]]]")throw Error(result);
const U=Array.from({length:272},(_,i)=>i).filter(i=>!v.includes(i)&&i%3!==2&&i%5!==3&&i%7!==1);
const head=[11,13,17,19], tail=P.filter(p=>23<=p&&p<=271);
const allowed=Object.fromEntries([...head,...tail].map(p=>[p,Array.from({length:p},(_,r)=>v.every(x=>x%p!==r))]));
let lb=Infinity,count=0;
function lower(i,w,c){
 if(i<head.length){const p=head[i];lower(i+1,w,c);for(let r=0;r<p;r++)if(allowed[p][r])lower(i+1,w.filter(x=>x%p!==r),c+1);return;}
 count++;const cap=tail.map(p=>{const C=new Uint8Array(p);let best=1;for(const x of w){const r=x%p;if(allowed[p][r])best=Math.max(best,++C[r]);}return best;}).sort((a,b)=>b-a);
 let need=w.length,k=0;while(need>0)need-=cap[k++]??1;lb=Math.min(lb,c+k);
}
lower(0,U,0);
const bank=[[11,10],[13,1],[17,13],[23,9],[19,1],[47,4],[31,16],[29,5],[43,25],[61,6],[71,42],[41,31],[53,8],[79,19],[59,11],[67,2],[37,8],[107,100],[131,49],[97,7],[83,52],[127,117],[89,37],[137,112],[109,90],[101,29],[113,46],[151,75],[103,84]];
const rest=U.filter(x=>!bank.some(([p,r])=>x%p===r));
if(U.length!==115||lb!==31||count!==3744||new Set(bank.map(([p])=>p)).size!==bank.length||
 bank.some(([p,r])=>!prime(p)||!allowed[p][r]||v.some(x=>x%p===r))||
 JSON.stringify(rest)!=="[91,94,97,139,160,165,174,181,214]"||bank.length+rest.length!==38)throw Error("guard");
console.log(result,lb,bank.length+rest.length);
```

The nine private primes can be taken as any different primes above the span. The checks only concern the unique geometric minimizer and the tested heights; they do not exclude all longer-gap guard cycles among consecutive primes.
