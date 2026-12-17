# Fourteen actual consecutive primes in stride-eight drift

Scope: consecutive actual primes >7 with marks a+8j+eⱼ and offsets eⱼ∈{0,2,4}. A nearest-neighbor packet also forbids 0↔4 jumps. This is not a claim about unrestricted Gilbreath runs.

## New finite record

With every marked prime ≤10⁹, the maximum is **14 for both movement rules**. In both cases there is one maximizing start, **352,855,109**:

```
352855109 352855117 352855123 352855133 352855141 352855147 352855157
352855163 352855169 352855177 352855187 352855193 352855201 352855211
```

The unique offset encoding is (4,4,2,4,4,2,4,2,0,0,2,0,0,2), with base 352855105, nine switches and no full-width jumps. The prime immediately preceding the packet is 352855103 and the one following it is 352855231. Independent trial division of the odd integers in that enlarged span confirms the consecutive list.

At 10⁷ the maxima are 11 unrestricted and 9 with nearest-neighbor movement. The unrestricted witness agrees with the [earlier scan](https://github.com/eliottcassidy2000/math/blob/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md). At 5·10⁸ the maxima and unique endpoints are already the same as at 10⁹.

To certify the finite ceiling, sieve sequential odd blocks (the bit array is 2^18 bytes), maintaining the last prime even across block boundaries. For a gap g the previous label at current label e must be e−(g−8), and is therefore unique if it lies in {0,2,4}. The longest suffix ending at e is its predecessor's length plus one if the transition is permitted, otherwise 1. Since every prime is processed in order, this accounts for all starts and enforces consecutivity without a prime-tuple assumption. Equal maximum lengths at the same endpoint are deduplicated; their start prime is then necessarily the same.

## Full census of the conjectural endpoint shapes

The [stride-eight wheel bound](https://github.com/eliottcassidy2000/math/blob/66fe96d4513c228d9ca1844d03dc783ec211c0f6/research/gilbreath-stride-eight-three-offset-admissible-prime-runs.md) gives upper lengths 27 and 25 respectively and one fully admissible word attaining each in the model. Exhaust the entire length-27 and length-25 candidate lists instead:

| Movement | Words with eligible start phase mod 105 | Distinct translated fully admissible templates | Reflection pairs |
|---|---:|---:|---:|
| unrestricted, length 27 | 2048 | 136 | 68 |
| nearest-neighbor, length 25 | 24 | 24 | 12 |

For each start residue enumerate only permitted labels at each position. For each output normalize its first address to zero and reject if its addresses cover all residues modulo any prime ≤ length. Larger primes automatically miss a residue. No surviving word is fixed by reflection. The 25-site words all have 16 switches. The 27-site words have 18–20 switches (2–12 direct full-width changes). Thus a mere test of switch counts does not decide primality or consecutivity. The bound 14 is a finite scan and does not rule out large real witnesses at the two modeled ceilings.

This keeps [Lucas/phase information](https://github.com/eliottcassidy2000/math/blob/e75a3a6bd56cac7bc4ff80b4d8f366ff3d666f22/research/gilbreath-one-prime-drift-switch-ceiling.md), the marked endpoint discipline in the [Collatz square-chord receipt](https://github.com/eliottcassidy2000/math/blob/1b3962fbf5112979c6a9684eae8df65d10820995/research/first-42-collatz-square-chords-pin-the-odd-run-end.md), and the opposite-direction distinction of the [Mondrian phase census](https://github.com/eliottcassidy2000/math/blob/6269caf335ecdf4a33e344b4e8b5e81314f2bc9a/research/mondrian-valuation-deletion-adjacency-all-primes-and-depths.md). None supplies a bound on actual accumulated drift at the leading Gilbreath wall.

## Standalone replays

```js
function scan(N){
const root=Math.floor(Math.sqrt(N)),base=[],s=new Uint8Array(root+1);
for(let i=3;i<=root;i+=2)if(!s[i]){base.push(i);if(i*i<=root)for(let j=i*i;j<=root;j+=2*i)s[j]=1}
const step=1<<18,w=new Uint8Array(step);
let a=0,b=0,c=0,A=0,B=0,C=0,prev=7,t=0,T=0,E=[],F=[],count=0;
for(let l=11;l<=N;l+=2*step){
 const h=Math.min(N,l+2*step-2),len=1+((h-l)>>1);
 w.fill(0,0,len);
 for(let j=0;j<base.length;j++){
  const p=base[j];if(p*p>h)break;
  let q=Math.max(p*p,Math.ceil(l/p)*p);if(!(q&1))q+=p;
  for(let k=(q-l)>>1;k<len;k+=p)w[k]=1;
 }
 for(let i=0;i<len;i++)if(!w[i]){
  const x=l+2*i,g=x-prev;prev=x;count++;
  if(g===8){a++;b++;c++;A++;B++;C++}
  else if(g===6){a=b+1;b=c+1;c=1;A=B+1;B=C+1;C=1}
  else if(g===10){c=b+1;b=a+1;a=1;C=B+1;B=A+1;A=1}
  else if(g===4){a=c+1;b=c=1;A=B=C=1}
  else if(g===12){c=a+1;a=b=1;A=B=C=1}
  else {a=b=c=A=B=C=1;continue}
  const j=Math.max(a,b,c),k=Math.max(A,B,C);
  if(j>t){t=j;E=[]} if(j===t)E.push(x);
  if(k>T){T=k;F=[]} if(k===T)F.push(x);
 }
}
return [count,t,E,T,F]
}
const N=1000000000;
const r=scan(N);
if(JSON.stringify(r)!=="[50847530,14,[352855211],14,[352855211]]")throw Error(JSON.stringify(r));
console.log(r);
```

```js
console.log((()=>{
const gg=(a,b)=>b?gg(b,a%b):a,gcd=(a,b)=>gg(Math.abs(a),Math.abs(b));const guards=[3,5,7,11,13,17,19,23];
function layouts(n,near){
 const m=new Map();let calls=0, wheel=0, adm=0;
 for(let a=0;a<105;a++){
  const masks=Array.from({length:n},(_,j)=>[0,2,4].filter(e=>gcd(a+8*j+e,105)===1)); if(masks.some(l=>!l.length))continue;
  function rec(w){
   calls++;
   if(w.length===n){
    wheel++;
    const x=w.map((e,i)=>8*i+e-w[0]);
    if(guards.some(p=>new Set(x.map(z=>z%p)).size===p))return;
    adm++;
    const key=x.join();if(!m.has(key))m.set(key,{x,w,a});
    return;
   }
   for(const e of masks[w.length])if(!near||w.length===0||Math.abs(w.at(-1)-e)<=2)rec([...w,e]);
  }
  rec([]);
 }
 let hist={}, rev=0;
 for(const {x,w} of m.values()){
  const sw=w.slice(1).reduce((j,e,i)=>j+(e!==w[i]),0), big=w.slice(1).reduce((j,e,i)=>j+(Math.abs(e-w[i])===4),0);(hist[sw+","+big]??=0);hist[sw+","+big]++;
  if(x.map(e=>x.at(-1)-e).reverse().join()===x.join())rev++;
 }
 return {n,near,calls,wheel,adm,distinct:m.size,hist,rev,first:[...m.values()].slice(0,2)};
}
const E=[layouts(27,false),layouts(25,true)];
if(E.map(x=>[x.wheel,x.adm,x.distinct,x.rev].join()).join(';')!=='2048,136,136,0;24,24,24,0')throw Error('enumeration');
return E;
})());
```
