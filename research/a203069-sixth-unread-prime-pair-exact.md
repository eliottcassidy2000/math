# The sixth consecutive unread-prime pair of A203069

The sixth such pair is **8,870,722,538,003 and 8,870,722,538,009**, with center p=8,870,722,537,997. They occur in the permutation; the greedy algorithm never queries their primality. Start just past the [certified fifth center](https://github.com/eliottcassidy2000/math/commit/0fecc5c6076710dacb460e57ca2619aa3fec2562).

Use the [exact eleven-prime criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb): p≡47 mod 210, all eleven p+B prime for B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}, and both p−36 and p−34 composite. This already guarantees the two unread primes are consecutive. The present center is 27,347 mod 30,030, not the particular 47 mod 30,030 Dickson progression. Its two collars are
```
p−36 = 23 × 385683588607
p−34 = 11 × 806429321633.
```
The least factors are 23 and 11, so a wheel through 23 certifies both. This is an unconditional finite occurrence, not evidence that adds a proof of infinitude.

## Exhaustive exact replay

The prime wheel through 29 leaves 108,864 classes mod 6,469,693,230. For the interval after the fifth through the sixth center it visits 1,929,911 candidates, of which 439 survive the sieve through 1,499. There is exactly one full eleven-prime core, the displayed center. A base-two strong probable-prime test is used **only to reject composites**; remaining prime claims are certified by trial division using every prime through the square-root bound. Each interval endpoint and Number operation stays below 2^53, and the modular exponentiation uses BigInt. All tested factors in the preliminary sieve are less than each core term, so no prime is erroneously removed.

```js
function scan(){
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const lo=8756029566528, end=8870722537997;
const mask=q=>{const v=new Uint8Array(q).fill(1);for(const b of B)v[((-b%q)+q)%q]=0;return v;};
let R=[47],M=210;
for(const q of [11,13,17,19,23,29]){const a=mask(q),t=[];for(let j=0;j<q;j++)for(const r of R){const x=r+j*M;if(a[x%q])t.push(x);}R=t;M*=q;}
R.sort((a,b)=>a-b);
const N=Math.ceil(Math.sqrt(end+40)),P=new Uint8Array(N+1),primes=[];
for(let i=2;i<=N;i++)if(!P[i]){primes.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)P[j]=1;}
const qs=primes.filter(p=>p>29&&p<=1499),T=qs.map(mask);
function spr(n){
 n=BigInt(n);let s=0,d=n-1n;while(!(d&1n)){d>>=1n;s++;}
 let a=2n,x=1n;for(;d;d>>=1n){if(d&1n)x=x*a%n;a=a*a%n;}
 if(x===1n||x===n-1n)return true;while(--s){x=x*x%n;if(x===n-1n)return true;}return false;
}
function factor(n){for(const p of primes){if(p*p>n)break;if(n%p===0)return p;}return n;}
let seen=0,short=0,cores=[];
for(let base=Math.floor(lo/M)*M;base<=end;base+=M){
 for(let j=0;j<R.length;j++){
  const p=base+R[j];if(p<lo)continue;if(p>end)break;seen++;
  let pass=true;for(let t=0;t<qs.length;t++)if(!T[t][p%qs[t]]){pass=false;break;}
  if(!pass)continue;short++;
  if(!B.every(b=>spr(p+b))||!B.every(b=>factor(p+b)===p+b))continue;
  const row=[p,factor(p-36),factor(p-34)];cores.push(row);
  if(row[1]!==p-36&&row[2]!==p-34)return {lo,end:p,seen,short,cores,M,wheel:R.length};
 }
}
return {lo,end,seen,short,cores,M,wheel:R.length};
}
const got=scan();
const expected={lo:8756029566528,end:8870722537997,seen:1929911,short:439,
 cores:[[8870722537997,23,11]],M:6469693230,wheel:108864};
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
console.log(got);
```

## Seventh pair

Continuing from the sixth center finds the seventh pair **8,915,263,096,793 and 8,915,263,096,799** at center 8,915,263,096,787. The collars factor as 11 × 810478463341 and 13 × 685789468981; this center is 47 mod 30,030. To replay, change the bounds inside scan to lo=8870722537998 and end=8915263096787. The expected result is
```json
{"lo":8870722537998,"end":8915263096787,"seen":749482,"short":152,"cores":[[8915263096787,11,13]],"M":6469693230,"wheel":108864}
```
