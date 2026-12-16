# Minimum divisor banks of the three actual shift-15 packets

**FINITE-EXACT.** The three [certified consecutive-prime packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) need exactly **37, 35, and 32 distinct odd prime divisors**, respectively, to certify their 161 unmarked odd interior numbers. This minimizes the size of a divisor bank for a fixed realized packet, not the first occurrence, maximum prime used, or CRT search cost. To cover even interior numbers too, include prime 2.

| Start | Multi-site primes in one optimal bank | Remaining single-site primes | Minimum |
|---|---:|---:|---:|
| 207141751127280797787280273 | 14 | 23 | 37 |
| 967385173680040190468061529813 | 16 | 19 | 35 |
| 4690920479267065071310809151385713 | 19 | 13 | 32 |

The higher factor tail in the [independent gap audit](https://github.com/eliottcassidy2000/math/blob/c3c1c6f8735160bdfacb84f812e82a574803b027/research/gilbreath-shift-fifteen-two-prime-packets-independent-gap-audit.md) can be counted *without* factoring it: an odd prime that divides both S+2h and S+2k must divide h−k. All distinct interior half-offsets differ by at most 168. Thus every divisor prime greater than 169 is necessarily private to one site. The same reasoning applies to any prime at most 169 whose computed support occupies only one site.

To optimize, keep only divisor primes that cover at least two sites. For a chosen subset A of these primes, write U(A) for the union of their covered sites. The minimum over A of `|A| + 161 − |U(A)|` is the desired answer. For the lower bound, split any bank into its multi-site primes and the remainder, which must cover each still-uncovered site separately. For the upper bound, every unmarked interior is certified composite, so choose a prime divisor at each uncovered site. Even if two of those choices coincide, that only weakens the upper bound and cannot violate the lower bound. Endpoint primality and compositeness are inputs checked by the linked independent certificate; the replay below does not need to factor any new large number.

A candidate prime is forced if it alone covers two or more still-uncovered sites among the available multi-site primes. Adding it covers at least two previously uncovered sites at a cost of one, a strict improvement. A candidate with at most one site left after forced choices can be skipped: including it cannot improve the objective, and later coverage only reduces its contribution. This leaves 13 forced shared primes and just the binary choices 37 and 89 in the first packet (either alone or both give the optimum), and only forced shared primes in the other two. The 37→35→32 counts measure realized divisor reuse, not a lower bound on prime-gap geometry or a uniform Gilbreath estimate.

```js

const S=[207141751127280797787280273n,967385173680040190468061529813n,4690920479267065071310809151385713n];
const H=[0,15,32,54,77,92,125,140,155,170];
const X=Array.from({length:169},(_,i)=>i+1).filter(h=>!H.includes(h));
const P=Array.from({length:167},(_,i)=>i+3).filter(p=>!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(d=>p%d===0));
function pc(x){let n=0;for(;x;x&=x-1n)n++;return n;}
for(let j=0;j<S.length;j++){
 const masks=P.map(p=>[p,X.reduce((u,h,i)=>u|((S[j]+2n*BigInt(h))%BigInt(p)===0n?1n<<BigInt(i):0n),0n)]);
 let a=masks.filter(([p,b])=>pc(b)>1), f=0, u=0n;
 while(true){
  const i=a.findIndex(([p,b],i)=>pc(b&~a.reduce((t,[q,c],k)=>k===i?t:t|c,u))>=2);
  if(i<0)break;
  u|=a[i][1];f++;a.splice(i,1);a=a.filter(([p,b])=>pc(b&~u)>1);
 }
 let min=Infinity;
 function visit(i,v,k){
  if(i===a.length){min=Math.min(min,161-pc(v)+k);return;}
  visit(i+1,v,k);
  visit(i+1,v|a[i][1],k+1);
 }
 visit(0,u,f);
 if(min!==[37,35,32][j]||f!==[13,16,19][j]||a.map(x=>x[0]).join()!==["37,89","",""][j])throw Error("minimum");
}

```
