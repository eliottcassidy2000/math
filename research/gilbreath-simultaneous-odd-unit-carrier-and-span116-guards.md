# Four sites are forced for periodic integer units; independent span-116 guard audit

## The integer carrier cannot get bigger by allowing higher powers of two

Let x_i be a bi-infinite integer path with x_(i+1)−2x_i+x_(i−1)∈{−1,1} and suppose one fixed integer representative of each x_i is a unit modulo **every** odd modulus. Then necessarily
```
x_i ∈ {−2,−1,1,2}  for all i.
```
In particular the [four-site primitive return language](https://github.com/eliottcassidy2000/math/blob/c1e90dbadd35d93a768c875db17ceaa3f130728f/research/gilbreath-four-site-wheel-exact-return-language.md) already captures every periodic odd-unit return from (−2,0). A periodic integer return is bi-infinite by repetition, so this includes the marked boundary states. This does **not** classify the language of a finite modulus or a sequence of separate residue choices that need not come from the same integer.

To prove the assertion, every x_i is a signed power of two, with odd positions taking values ±1. The second difference is odd, so the endpoints of each triple have opposite parity. In particular each position has exactly one odd neighbor and one even neighbor. Every even value E therefore sits next to an odd center O, whose other neighbor is also odd. The equation E+O'−2O=±1 bounds |E| by four. If an even center had magnitude four, its two neighbors would be one odd of magnitude one and one even of magnitude at most four. Their sum has magnitude at most five, whereas 2x_i±1 has magnitude at least seven. This excludes ±4. The same argument confines any finite path to the four positions at sites at least three steps from its boundaries. Thus adding new powers of two cannot generate higher sustained entropy in this integer model.

## Watch the smallest factor of the hardest omitted integer, not the tape length

I replayed exact trial division on all 117 integers at each of the ten published [actual span-116 witnesses](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md), then recomputed the full absolute-difference valuations and first drops. All ten pass. The table below records a separate quantity: for each interval, take the maximum over unmarked integers of their least prime divisor. That is exactly how far a preblocking sieve must go to certify every hole of that interval, independent of how it certifies the marked primes. Every maximum in this census occurs at exactly one offset.

| Start | Required last guard | Offset |
|---:|---:|---:|
| 16826490626111 | 275719 | 90 |
| 19095913054601 | 4182103 | 8 |
| 23140858919561 | 1261489 | 26 |
| 27622862557001 | 56711 | 20 |
| 37731534065831 | 100801 | 30 |
| 40155994030331 | 1375243 | 26 |
| 41504695464041 | 309107 | 8 |
| 42409612853081 | 121321 | 108 |
| 48366667156421 | 365641 | 12 |
| 51859201762751 | 417379 | 42 |

The cheapest interval to preblock in this published census is the reversed tape at 27,622,862,557,001, with last guard 56,711; it is **not** the earliest start. Its offset-20 composite has exact factorization 56,711 × 487,081,211. The other guard heights are not monotone in start, and the latest is not the hardest. This audit verifies all ten witnesses and guards, not the all-phase census exhaustiveness or the leading Gilbreath claim. The latter census and the proof of its minimal span are in the pinned source.

## Actual-prime scan through 250 million

The following is an exhaustive finite scan from 107 through 250,000,000 (both endpoints used as bounds), containing 13,679,291 primes. For consecutive half-gaps G, record B_i=|G_(i+1)−G_i|. All three columns count **B entries**, not cells of the following row. The first requires a common unit B residue modulo Q; the second also requires all following differences within that block positive; the third requires those following differences all equal to Q. For a length-one block the extra conditions are vacuous.

| Q | Common unit | Positive multiples | Constant Q |
|---:|---:|---:|---:|
| 3 | 20 | 16 | 9 |
| 5 | 12 | 9 | 7 |
| 7 | 13 | 7 | 6 |
| 15 | 10 | 6 | 6 |
| 21 | 10 | 5 | 5 |
| 35 | 10 | 4 | 4 |
| 105 | 10 | 2 | 2 |

At Q=105 the common-residue record of length ten occurs from 239,659,877 to 239,659,969 and consists of ten literal ones, so the following row vanishes. The longest positive block has only two B entries. One such block uses the four consecutive primes 47,326,693; 47,326,913; 47,326,919; 47,326,921, giving G=(110,3,1) and B=(107,2). So the positive constant-105 row occurs unconditionally at length one, but nowhere at length two within this range. For Q=15 a constant-15 following row of length five already occurs in the scan. These are finite controls, not asymptotic bounds.

```js
const N=250_000_000,B=1<<19,sp=new Uint8Array(Math.floor(Math.sqrt(N))+1),P=[];
for(let p=2;p<sp.length;p++)if(!sp[p]){P.push(p);for(let a=p*p;a<sp.length;a+=p)sp[a]=1;}
const Qs=[3,5,7,15,21,35,105],R=Qs.map(q=>({q,modN:0,modMax:0,posN:0,posMax:0,altN:0,altMax:0}));const gcd=(a,b)=>b?gcd(b,a%b):a;
const valid=Qs.map(q=>Uint8Array.from({length:q},(_,i)=>gcd(q,i)===1?1:0));
let p0=0,p1=0,lastB=-1,k=0;
for(let L=107;L<=N;L+=2*B){
 const C=new Uint8Array(Math.min(B,Math.floor((N-L)/2)+1)),H=L+2*(C.length-1);
 for(const p of P){if(p===2)continue;if(p*p>H)break;let a=Math.max(p*p,Math.ceil(L/p)*p);if(a%2===0)a+=p;for(let j=(a-L)/2;j<C.length;j+=p)C[j]=1;}
 for(let i=0;i<C.length;i++)if(!C[i]){
  const p=L+2*i;k++;
  if(p0){
   const b=Math.abs((p-2*p1+p0)/2),db=Math.abs(b-lastB);
   for(let j=0;j<R.length;j++){const a=R[j],u=b%a.q;if(!valid[j][u]){a.modN=a.posN=a.altN=0;continue;}
    const same=u===lastB%a.q;
    if(a.modN&&same)a.modN++;else{a.modN=1;a.modStart=p0;}
    if(a.posN&&same&&db>0)a.posN++;else{a.posN=1;a.posStart=p0;}
    if(a.altN&&same&&db===a.q)a.altN++;else{a.altN=1;a.altStart=p0;}
    for(const name of ["mod","pos","alt"])if(a[name+"N"]>a[name+"Max"]){a[name+"Max"]=a[name+"N"];a[name+"Witness"]=[a[name+"Start"],p];}
   }
   lastB=b;
  }
  p0=p1;p1=p;
 }
}
console.log(k,R);
```
