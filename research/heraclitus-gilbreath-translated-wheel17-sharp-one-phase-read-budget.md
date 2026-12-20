# The translated wheel-17 chart has sharp same-phase audit budgets of 11 and 16

The [complete translated offset census](https://github.com/eliottcassidy2000/math/blob/c32d6ac56168d226ca5fd55dab2719e80b85061c/research/heraclitus-gilbreath-translated-440-skip-offsets-wheel17.md) gives any specified offset some same-phase alias. It does not on its own give the worst cost of auditing a *single* phase. In this note a phase attaining the exact wheel candidate maximum for each baseline contains a genuinely consecutive window and a different actual one-skip window at **each** of its candidate positions. This makes the worst cost exact: **11** named interior primality queries at baseline 6 and **16** at baseline 9 for the given wheel, on inputs promised to have at most one skip.

| baseline | mask | phase mod 510,510 | consecutive witness | distinct one-skip witnesses |
|---:|---:|---:|---:|---:|
| 6 | 3 | 307243 | 788024173 | 11 |
| 9 | 10 | 360389 | 75290885699 | 16 |

A named primality query asks whether the integer at its chosen offset is prime. The view consists of the four visible gaps and the residue of the start, not of the absolute starting integer. Every legal candidate can be queried for the upper bound (the previous note verifies the wheel maxima). For the lower bound, consider the all-negative transcript on the consecutive witness. If the policy stops before querying all candidates, choose any omitted position. Its one-skip witness gives the same visible marks and all those same negative answers. This rules out even exact adaptive policies using fewer reads. It does not restrict an observer who is told the exact start, and it does not touch the prime-2 wall.

The true and one-skip windows at each phase are checked below by direct trial division with all primes through the largest square root. For compactness, key 0 denotes no skip; every other key is the exact offset of the unique extra prime.
```js
const R=[
 {
  "a": 6,
  "x": 3,
  "c": 307243,
  "v": [
   4,
   6,
   10,
   18,
   24,
   28,
   30,
   40,
   48,
   54,
   58
  ],
  "hits": {
   "0": 788024173,
   "4": 4518320743,
   "6": 25203164923,
   "10": 29538926353,
   "18": 27760309513,
   "24": 12868222303,
   "28": 77717797093,
   "30": 9399817363,
   "40": 9228286003,
   "48": 52983077083,
   "54": 14161854643,
   "58": 1018264183
  }
 },
 {
  "a": 9,
  "x": 10,
  "c": 360389,
  "v": [
   2,
   8,
   12,
   14,
   24,
   30,
   32,
   38,
   44,
   50,
   54,
   68,
   72,
   74,
   78,
   80
  ],
  "hits": {
   "0": 75290885699,
   "2": 90890029259,
   "8": 9410080709,
   "12": 110941841039,
   "14": 413836613219,
   "24": 3576993449,
   "30": 364994589989,
   "32": 70657496939,
   "38": 72972659789,
   "44": 63251017859,
   "50": 706857611489,
   "54": 4512758279,
   "68": 742302831299,
   "72": 137548601219,
   "74": 87085198229,
   "78": 173788685099,
   "80": 43989986069
  }
 }
];
function marked(a,x){let o=[0];for(let i=0;i<4;i++)o.push(o[i]+2*(a+(i&1)+2*((x>>i)&1)));return o;}
const N=Math.max(...R.flatMap(r=>Object.values(r.hits).map(n=>n+marked(r.a,r.x).at(-1)))),M=510510;
const S=Math.floor(Math.sqrt(N))+1,B=new Uint8Array(S+1),P=[2];
for(let p=3;p<=S;p+=2)if(!B[p]){P.push(p);for(let j=p*p;j<=S;j+=2*p)B[j]=1;}
function isPrime(n){for(let p of P){if(p*p>n)return true;if(n%p===0)return false;}return true;}
for(let {a,x,c,v,hits} of R){
 let o=marked(a,x),L=o.at(-1),V=[];
 for(let h=2;h<L;h+=2)if(!o.includes(h)&&[3,5,7,11,13,17].every(p=>(c+h)%p))V.push(h);
 if(String(V)!==String(v)||Object.keys(hits).length!==1+v.length)throw Error("types");
 for(let [s,z] of Object.entries(hits)){
  const h=Number(s),actual=[];
  for(let j=0;j<=L;j+=2)if(isPrime(z+j))actual.push(j);
  const expected=h?[...o,h].sort((a,b)=>a-b):o;
  if(z%M!==c||String(actual)!==String(expected))throw Error([a,x,h]);
 }
}
console.log([R.map(r=>r.v.length),N,P.length]);
```
