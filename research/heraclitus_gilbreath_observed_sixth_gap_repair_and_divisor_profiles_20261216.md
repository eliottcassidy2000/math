# What actually blocks the sixth gap at the 36 screened starts

The sharp CRT caps [43 and 53](https://github.com/eliottcassidy2000/math/blob/e66467b7c0b680ac561b6d2cdc249474a9c7d593/research/gilbreath-six-gap-shared-crt-sharp-caps.md) apply to start classes one may choose. Here are the exact obstruction profiles on the **fixed 36 observed starts** from [Weil's original (10^8) scan](https://github.com/eliottcassidy2000/math/blob/d3aef8642347298e7fa2b15337c7a84cebc7c28c/research/weil-gilbreath-cap-eighteen-consecutive-prime-prefix.md). Later [actual six-gap witnesses](https://github.com/eliottcassidy2000/math/blob/89e064f47c6d92a48cca487fc5e76669d4df54e2/research/weil-gilbreath-six-gap-consecutive-prime-witnesses.md) are outside this finite sample.

**None** of the 36 starts has both a prime sixth target and a certified composite interior. The failures separate cleanly:

- Eight targets are prime. Their open sixth gaps contain, respectively in increasing start order, **2, 2, 1, 2, 1, 2, 1, 3** intervening primes. Seven rows are shift 3 and one is shift 6. All fourteen intervening-prime occurrences are listed as offsets below. The strongest almost-packets are 13574593, 70666663, and 86710633, with just one intervening prime each. Even after omitting those prime positions, their least possible uniform named divisor caps are **1579, 7879, 6131**, respectively.
- Seven open gaps are already entirely composite, all at shift 3. Their proposed terminal values are composite with least factors **37, 83, 3989, 11, 11, 11, 4349**, respectively. The sharp caps for covering those *fixed interiors* are **827, 409, 3691, 1741, 499, 4721, 4549**. In particular none of these seven can use the progression-level cap 43 even if one ignores the terminal failure.
- The other 21 have both a composite target and an interior prime.

The cap for an already specified collection of composite integers is the largest of their least prime divisors, not an optimization over CRT residues. This measures the cost of certifying fixed starts separately from the cost of choosing a start progression. It does not count later actual packets and does not imply a uniform obstruction.

## Replay

The ascending odd sieve stores the least prime factor, not just a composite bit. In each row the fields are start, shift, fifth endpoint, proposed sixth endpoint, target least odd prime factor (zero means prime), intervening-prime offsets from the fifth endpoint, and maximum least prime factor among the composite interior positions, including factor 2 for even integers. By checking the rolling six actual primes first, the sieve only tests the intended fixed sample and excludes all mod-3 failures.
```js
const X=1e8,A=new Uint16Array((X>>1)+1);for(let p=3;p*p<=X;p+=2)if(!A[p>>1])for(let j=p*p;j<=X;j+=2*p)if(!A[j>>1])A[j>>1]=p;
const P=Array(6), F=[0,2,7,8,0],records=[];let n=0;
for(let y=3;y<=X;y+=2)if(!A[y>>1]){
 P[n%6]=y;n++;if(n<6)continue;const at=i=>P[(n-6+i)%6], x=at(0),a=(at(1)-x)/2;
 if(x<=5||F.some((b,i)=>at(i+1)-at(i)!==2*(a+b)))continue;
 const z=y+2*(a+18);if(z>X||z%3===0)continue;
 let cap=2, primes=[];for(let w=y+2;w<z;w+=2){let p=A[w>>1];if(!p)primes.push(w-y);else cap=Math.max(cap,p);}
 records.push([x,a,y,z,A[z>>1],primes,cap]);
}
const hit=records.filter(r=>r[4]===0),clear=records.filter(r=>r[5].length===0);
if(records.length!==36||JSON.stringify(hit)!==JSON.stringify([[793123,3,793187,793229,0,[2,20],271],[5246503,3,5246567,5246609,0,[6,14],563],[13574593,3,13574657,13574699,0,[32],1579],[58155703,3,58155767,58155809,0,[24,36],6143],[70666663,3,70666727,70666769,0,[6],7879],[79837789,6,79837883,79837931,0,[26,38],7879],[86710633,3,86710697,86710739,0,[12],6131],[94206823,3,94206887,94206929,0,[14,20,26],5437]])||JSON.stringify(clear)!==JSON.stringify([[12966433,3,12966497,12966539,37,[],827],[20608213,3,20608277,20608319,83,[],409],[27767323,3,27767387,27767429,3989,[],3691],[30604963,3,30605027,30605069,11,[],1741],[44379493,3,44379557,44379599,11,[],499],[58176793,3,58176857,58176899,11,[],4721],[97334863,3,97334927,97334969,4349,[],4549]]))throw Error("profile");
```

## Exact small-start exclusion for the seventh gap at shift 6

A separate segmented odd sieve finds **411** starts through 15,000,000,000 whose eight marked shift-6 points are all prime (118 through 2,500,000,000 and 293 after that). **None** clears all seven interiors. The cutoff is on the start, and the sieve checks through the final offset +154. Thus the least start for this pattern exceeds 15 billion; this does not conflict with the [existing much larger certificate](https://github.com/eliottcassidy2000/math/blob/49047eee1ffcc9d08ab2d11e5bba5d6997f4388b/research/ramanujan-gilbreath-seventh-gap-exact-maxima-shifts-3-6.md) and it does not apply to other shifts.

The scan skips starts ≤7 by using the wheel; they cannot be witnesses: the only odd primes there are 3, 5 and 7, and their required marks include a composite. The buffer contains the full tail. In the run used for the counts, padding by 144 rather than 154 was already sufficient: segment starts are 1 modulo 30, every eligible shift-6 start is 19 modulo 30, and the last possible such start in each full segment is 12 before its right-exclusive endpoint. The portable replay below uses the generous padding. For each possible start, sieve marking is exact because every composite ≤ max+154 has a prime factor ≤ its square root.

```js
function scan(xmax,lo=5){
const root=Math.floor(Math.sqrt(xmax+154)),s=new Uint8Array(root+1),P=[];
for(let p=3;p<=root;p+=2)if(!s[p]){P.push(p);if(p*p<=root)for(let j=p*p;j<=root;j+=2*p)s[j]=1;}
const E=[[0,6,16,36,58,64,106],[0,12,28,54,82,94,142,154]];
const W=E.map(A=>Array.from({length:210},(_,i)=>i).filter(i=>A.every(z=>(i+z)%2&&(i+z)%3&&(i+z)%5&&(i+z)%7)));
const L=2_000_010, S=new Uint8Array((L+154)>>1), hits=[null,null],tuple=[0,0];
for(let left=Math.max(1,Math.floor(lo/L)*L+1);left<=xmax;left+=L){let hi=Math.min(xmax,left+L-1),len=((hi-left+154)>>1)+1;S.fill(0,0,len);
for(const p of P){if(p*p>hi+154)break;let e=Math.max(p*p,Math.ceil(left/p)*p);if(e%2===0)e+=p;for(let j=(e-left)>>1;j<len;j+=p)S[j]=1;}
for(let a=1;a<2;a++){if(hits[a])continue;starts: for(let J=Math.floor(left/210)*210;J<=hi;J+=210)for(const w of W[a]){let x=J+w;if(x<left||x<=7||x<lo||x>hi)continue;let k=(x-left)>>1; if(E[a].some(z=>S[k+(z>>1)]))continue;tuple[a]++;if(E[a].slice(1).every((z,i)=>{for(let u=E[a][i]+2;u<z;u+=2)if(!S[k+(u>>1)])return false;return true;})){hits[a]=E[a].map(z=>x+z);break starts;}}}
if(hits[1])break;
}
return {hits,tuple,W};}
const a=scan(2500000000),b=scan(15000000000,2500000001);
if(a.tuple[1]!==118||b.tuple[1]!==293||a.hits[1]||b.hits[1])throw Error([a,b]);
```
