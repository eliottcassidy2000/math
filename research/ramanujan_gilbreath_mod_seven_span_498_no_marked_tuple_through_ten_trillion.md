# No span-498 mod-seven marked tuple through ten trillion

Neither orientation of the [shortest admissible mod-seven tent](https://github.com/eliottcassidy2000/math/blob/9e0ab2ee55f915ec01f957663cac877babf7e444/research/gilbreath-mod-seven-sharp-tent-three-scale-slopes.md) has all eighteen marked labels prime at any start at most **10,000,000,000,000**, even allowing extra primes in the interval. This extends the [actual consecutive-prime scan through 200 million](https://github.com/eliottcassidy2000/each-problem/blob/8c10738b9f40b4999ead149ecd2929305c0802f1/gilbreath/mod-seven-sharp-width-consecutive-primes-through-200m.md) in range for the two shortest shapes only. It does not extend the all-shape scan.

## Exhaustion logic

Handle every start through 251 by trial division so a desired label equal to a wheel prime is never rejected. For larger starts, only odd starts can work. CRT enumerates all starts with no marked divisor through 29: each orientation has 36,288 classes modulo 6,469,693,230. Screen these candidates for marked divisors through 251, then apply a strong base-two compositeness test to every marked label on the remaining candidates.

| Orientation | CRT candidates above 251 | Survive primes through 251 | All eighteen pass base 2 |
|---|---:|---:|---:|
| Forward | 56,089,258 | 7,645 | 0 |
| Reflected | 56,089,142 | 7,673 | 0 |

The final column is a superset test for prime tuples: passing base two need not mean prime, but any prime above 251 must pass. No pseudoprime classification is needed to prove the zero result. Starts and period arithmetic are exact integers in JavaScript at this bound; the modular exponentiations use BigInt. The [span-202 mod-five scan](https://github.com/eliottcassidy2000/each-problem/blob/97c205206dac435e4fc1267f6f04253065a667f3/gilbreath/mod-five-span-202-exact-composite-wheel-and-ten-trillion-scan.md) supplied the two-stage method.

For context, among the candidates surviving the small-prime screen, the largest base-two count was 14 in both directions. Actual trial division verifies the first such forward witness at 3,193,707,255,671, with missing marked offsets 0, 18, 48, 438. The first reflected witness is at 248,482,729,051, with missing offsets 0, 60, 156, 420. This is **not** a global bound on how many marked primes a partial hit can have; the small-prime screen excluded some partial hits.

The [bounded composite wheel](https://github.com/eliottcassidy2000/math/blob/daf4617ad06da88c96f83e34b6884b0b01c1d6fa/research/ramanujan_gilbreath_mod_seven_span_498_bounded_composite_cover.md) works in the other direction: it can force every skipped label composite, but does not certify the marked labels. The two certificates are independent.

## Replay

```js
function hunt(L,rev=false){
const A=[0,18,36,48,72,78,108,168,192,258,282,342,372,378,402,438,468,498];
const O=(rev?A.slice().reverse().map(x=>498-x):A);
function prime(n){if(n<2||n%2===0)return n===2; for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
function spr(n){let N=BigInt(n),u=N-1n,e=0;while((u&1n)===0n){u>>=1n;e++;}let x=1n,b=2n;for(;u;u>>=1n){if(u&1n)x=x*b%N;b=b*b%N;}if(x===1n)return true;for(let j=0;j<e;j++){if(x===N-1n)return true;x=x*x%N;}return false;}
let W=2,cls=[1];
for(let p of [3,5,7,11,13,17,19,23,29]){
 let t=[];for(let b=0;b<p;b++)for(let c of cls){let n=c+W*b;if(O.every(j=>(n+j)%p))t.push(n);}
 cls=t;W*=p;
}
let ps=Array.from({length:221},(_,i)=>i+31).filter(prime), v=ps.map(p=>{let a=new Uint8Array(p).fill(1);for(let o of O)a[(p-o%p)%p]=0;return a;});
let ctr=0,screen=0,passed=0,near=0,firstNear=0,best=0,bestStart=0,primeMax=0,witness=0;
let tiny=0;for(let n=2;n<=251;n++)if(O.every(o=>prime(n+o)))tiny++;
const Orev=O.slice().reverse();
for(let b=0;b<=L;b+=W)for(let c of cls){
 let n=b+c;if(n<=251)continue;if(n>L)break;
 ctr++;let j=0;while(j<ps.length&&v[j][n%ps[j]])j++;
 if(j<ps.length)continue;screen++;
 let z=0;for(let o of Orev)if(spr(n+o))z++;
 if(z===18)passed++;
 if(z===17){near++;if(!firstNear)firstNear=n;}
 if(z>best){best=z;bestStart=n;}
}
let missing=O.filter(o=>!prime(bestStart+o));
let extra=[];for(let x=0;x<=498;x+=2)if(!O.includes(x)&&prime(bestStart+x))extra.push(x);
return {L,rev,W,classes:cls.length,ctr,screen,tiny,passed,near,firstNear,best,bestStart,missing,extra};
}
const R=[hunt(1e13),hunt(1e13,true)];
if(R.some(x=>x.classes!==36288||x.W!==6469693230||x.tiny||x.passed)||
   R.map(x=>x.ctr).join()!=="56089258,56089142"||
   R.map(x=>x.screen).join()!=="7645,7673"||
   R.map(x=>x.bestStart).join()!=="3193707255671,248482729051"||
   R.map(x=>x.missing.join()).join(";")!=="0,18,48,438;0,60,156,420")throw Error(JSON.stringify(R));
console.log(R);
```