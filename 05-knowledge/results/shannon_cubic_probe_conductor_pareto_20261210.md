# Width 96 cubic probe banks: the conductor Pareto front

[Euler’s width-96 bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796935776718019) measures all thirteen projective directions using the thirteen primes from 5 to 101 on the 5 mod 6 rail. Among prime cubic conductors, minimizing the largest conductor and minimizing their product give very different answers. Here are complete frontiers for the three width-96 prime banks starting at 5, 11 and 17.

| First probe | Largest conductor | Least product at that frontier point | Conductors |
| ---: | ---: | ---: | --- |
| 5 | 853 | 386414971 | 613,739,853 |
| 5 | 919 | 9187243 | 13,769,919 |
| 5 | 1531 | 4511857 | 7,421,1531 |
| 11 | 1297 | 236465149 | 337,541,1297 |
| 11 | 1933 | 128867311 | 163,409,1933 |
| 11 | 5101 | 69021631 | 7,1933,5101 |
| 17 | 1627 | 626897743 | 373,1033,1627 |
| 17 | 1789 | 128230153 | 229,313,1789 |
| 17 | 3217 | 37256077 | 37,313,3217 |

The least product for the first bank is lower than that for the smallest-maximum triple by a factor greater than 85. In field terms, three distinct prime cubic conductors give an abelian compositum of degree 27, with tame inertia of order 3 at each conductor and no other ramification. Its discriminant is their product to the 18th power, by the tame different formula. Thus minimizing the discriminant and minimizing the largest ramified prime are genuinely different objectives even with the same shortest prime window.

## Finite certificate and why its stopping rule is global

For each prime conductor q=1 mod 3, evaluating x^((q−1)/3) at the thirteen probes gives its whole character row up to overall sign. The one-coordinate projection of PG(2,3) has four zeros. The two-coordinate projection has exactly one zero, with each of the other four projective labels appearing three times (the four projected directions each lift to three nonkernel directions). These tests only discard rows and pairs that cannot occur in a full bank. For each surviving triple, the decisive test is that all thirteen nonzero, normalized column labels are different.

The proposed product bound C itself comes from an explicit triple, so any product-minimizer has largest conductor at most floor(C/(7·13)), regardless of how many primes are examined. A direct scan to that cap checks both stated minima and uniqueness for the three banks. To recover the whole frontier, no triple with largest conductor larger than that of the product-minimizer can be Pareto-optimal. Scan every triple up to that latter largest conductor, including the ones whose products exceed C, and retain exactly strict product records. The supplied cap is above every such largest conductor.

## The width-96 wheel beyond small primes

For a start above 13, scan 17 slots and omit one residue class of each of 5,7,11,13. There are exactly 14 choices of these four classes that leave at least 13 slots, and they leave exactly 13. They give four slot patterns (two up to reflection):
```
0 1 3 4 6 8 9 10 11 13 14 15 16
0 1 2 4 5 6 7 9 11 12 14 15 16
0 1 2 4 5 7 9 10 11 12 14 15 16
0 1 2 3 5 6 7 8 10 12 13 15 16
```
The second pattern is already realized by actual primes starting at 17. An elementary sieve through 15,000,000 finds no other starts above 13 for these four shapes. The claims of globally minimal conductor product and maximum in the table each refer to its stated fixed probe bank, not every possible width-96 prime window above this sieve.

## Replays (Node)

Exact budget minima and frontiers:
```js
console.log((()=>{
const banks=[[5,11,17,23,29,41,47,53,59,71,83,89,101],[11,17,23,29,41,47,53,59,71,83,89,101,107],[17,23,29,41,47,53,59,71,83,89,101,107,113]];
const caps=[[853,4511857],[1297,69021631],[1627,37256077]],max=Math.max(...caps.map(c=>Math.floor(c[1]/91)));
const sieve=new Uint8Array(max+1);for(let p=2;p*p<=max;p++)if(!sieve[p])for(let q=p*p;q<=max;q+=p)sieve[q]=1;
function pow(a,e,q){let r=1;for(;e;e>>=1,a=a*a%q)if(e&1)r=r*a%q;return r}
function row(q,bank){let d=0,z=0;const a=bank.map(x=>{const b=pow(x,(q-1)/3,q);if(b===1){z++;return 0}if(!d)d=b;return b===d?1:2});return z===4?a:null}
function ok2(a,b){const c=[0,0,0,0,0];for(let k=0;k<13;k++){const x=a[k],y=b[k]; c[x?1+(x*y%3):y?4:0]++;}return c[0]===1&&c.slice(1).every(n=>n===3)}
function ok3(a,b,c){let x=0;for(let i=0;i<13;i++){const f=a[i]||b[i]||c[i];if(!f)return false;const k=9*(a[i]*f%3)+3*(b[i]*f%3)+c[i]*f%3;if(x>>k&1)return false;x|=1<<k;}return true}
return banks.map((bank,h)=>{const [bound,product]=caps[h],list=[];for(let q=7;q<=Math.floor(product/91);q+=6){if(!sieve[q]){const a=row(q,bank);if(a)list.push({q,a})}}
const bottleneck=[], mass=[];
for(let i=0;i<list.length;i++)for(let j=i+1;j<list.length;j++){const x=list[i],y=list[j];if(y.q>bound&&x.q*y.q*y.q>product)break;if(!ok2(x.a,y.a))continue;
for(let k=j+1;k<list.length;k++){const z=list[k],prod=x.q*y.q*z.q;if(z.q>bound&&prod>product)break;if(!ok3(x.a,y.a,z.a))continue;
if(z.q<=bound)bottleneck.push([x.q,y.q,z.q]);if(prod<=product)mass.push([x.q,y.q,z.q]);}}
return {start:bank[0],bottleneck,mass};});
})());
console.log((()=>{
const banks=[[5,11,17,23,29,41,47,53,59,71,83,89,101],[11,17,23,29,41,47,53,59,71,83,89,101,107],[17,23,29,41,47,53,59,71,83,89,101,107,113]];
const caps=[[853,4511857],[1297,69021631],[1627,37256077]],max=Math.max(...caps.map(c=>Math.floor(c[1]/91)));
const sieve=new Uint8Array(max+1);for(let p=2;p*p<=max;p++)if(!sieve[p])for(let q=p*p;q<=max;q+=p)sieve[q]=1;
function pow(a,e,q){let r=1;for(;e;e>>=1,a=a*a%q)if(e&1)r=r*a%q;return r}
function row(q,bank){let d=0,z=0;const a=bank.map(x=>{const b=pow(x,(q-1)/3,q);if(b===1){z++;return 0}if(!d)d=b;return b===d?1:2});return z===4?a:null}
function ok2(a,b){const c=[0,0,0,0,0];for(let k=0;k<13;k++){const x=a[k],y=b[k]; c[x?1+(x*y%3):y?4:0]++;}return c[0]===1&&c.slice(1).every(n=>n===3)}
function ok3(a,b,c){let x=0;for(let i=0;i<13;i++){const f=a[i]||b[i]||c[i];if(!f)return false;const k=9*(a[i]*f%3)+3*(b[i]*f%3)+c[i]*f%3;if(x>>k&1)return false;x|=1<<k;}return true}
return banks.map((bank,h)=>{const [,product]=caps[h], bound=[1531,5101,3217][h],list=[];for(let q=7;q<=Math.floor(product/91);q+=6){if(!sieve[q]){const a=row(q,bank);if(a)list.push({q,a})}}
const records=[];
for(let i=0;i<list.length;i++)for(let j=i+1;j<list.length;j++){const x=list[i],y=list[j];if(y.q>bound&&x.q*y.q*y.q>product)break;if(!ok2(x.a,y.a))continue;
for(let k=j+1;k<list.length;k++){const z=list[k],prod=x.q*y.q*z.q;if(z.q>bound&&prod>product)break;if(!ok3(x.a,y.a,z.a))continue;
if(z.q<=bound)records.push([z.q,prod,[x.q,y.q,z.q]]);}}
records.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let best=Infinity;return {start:bank[0],front:records.filter(a=>{if(a[1]>=best)return false;best=a[1];return true})};});
})());
```

Wheel and bounded prime-window replay:
```js
const P=[5,7,11,13],patterns=new Set();let anchors=0;
for(let a=0;a<5;a++)for(let b=0;b<7;b++)for(let c=0;c<11;c++)for(let d=0;d<13;d++){
 const f=[a,b,c,d], kept=Array.from({length:17},(_,j)=>j).filter(j=>P.every((p,i)=>j%p!==f[i]));
 if(kept.length>=13){if(kept.length!==13)throw Error('larger pattern');patterns.add(kept.join(','));anchors++;}
}
const N=15000000,sieve=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!sieve[p])for(let q=p*p;q<=N;q+=p)sieve[q]=1;
const starts=[];for(const w of patterns){const S=w.split(',').map(Number); for(let a=17;a+96<=N;a+=6)if(!sieve[a]&&!sieve[a+96]&&S.every(j=>!sieve[a+6*j]))starts.push(a);}
console.log({anchors,patterns:[...patterns],starts});
```
