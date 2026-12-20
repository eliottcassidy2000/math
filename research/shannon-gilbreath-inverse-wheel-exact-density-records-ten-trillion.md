# Invert the Gilbreath wheel compiler: exact parameter density and records through 10^13

This builds on [the eleven-collar compiler](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md), [Euler's million-parameter census](https://github.com/eliottcassidy2000/math/blob/58322bda89a16621dbf6aa4dec7daf07fcc6fb5b/research/euler-gilbreath-five-unit-all-wheel-million.md), and the [exact two-wheel collar](https://github.com/eliottcassidy2000/math/blob/08216dbabab5b93a761f47f9821209ad9bc5221d/research/shannon-gilbreath-five-unit-exact-marked-collar-two-wheel-bound.md). Instead of scanning q, invert each raw-length threshold into a finite CRT constraint. It yields an exact asymptotic density in the eligible prime parameters, an exponential rate, and new record parameters.

## Inverse records

For eligible prime q>=11, q=1 mod3, let C(q) be the full admissible raw half-gap ceiling under cap q+5, with the eleven templates as classified by Kaczynski and Euler. The following records beyond the million-parameter census are exact:
```
least q            new raw ceiling
105097             40 (previous)
1636627            42
4489477            45
11486467           50
111546427          57
121246117          61
1013617597         62
3234846607         73
100280245057       86
```
No eligible q<=10^13 reaches 87 raw gaps. This is not a scan of ten trillion inputs: achieving raw length 87 forces every odd prime below 31 to divide q+8 (product 3234846615); only 1,546 odd progression labels need testing, and none survives the marked template in all wheels. For earlier thresholds the forced modulus is smaller; at length 41 it is 15015, and the first witness is the 55th eligible odd progression label. At all record thresholds the same template must survive every wheel, including the wheels dividing q+8. A surviving template is admissible, not necessarily actual consecutive primes.

## Exact parameter density

For length L>=9, every word is tested by the eleven templates T. For each wheel prime p<=L+1, associate to each legal residue q mod p an eleven-bit mask of templates whose L+1 marked endpoints do not cover all residues mod p. For p=2 the actual prime endpoints are odd; p=3 restrict q=1; for other primes use nonzero residues. Propagate counts on the 2048 bit masks by bitwise AND, starting with the all-one mask. The mass remaining away from zero is the number of eligible parameter classes modulo the wheel primorial for which some common template survives. Divide by the product of the local unit counts (p−1), with 3 already conditioned. CRT and the prime number theorem in fixed progressions give the limiting relative density among primes q=1 mod3. Small q equal to a wheel prime are finitely many and do not affect it.

Some exact densities are
```
L       density
15      5/18
28      7/2304
29      2191/2027520
38      6409/119750400
40      667/20275200
41      145/9289728
42      41093/3832012800
50      36233/60354201600
60      223316563/10266115571712000
80      37721309/2183260578250752000
100     17988433/749778821151975014400
```
The density for 29 is about .00108063; multiplying by 39,230 eligible parameters in the previous finite census gives 42.39, close to its observed 42. This is an asymptotic comparison, not an independence claim for small primes.

## Exact exponential rate

Let D(L) be that limiting density. Then
[
 \lim_{L\to\infty}-\frac{\log D(L)}{L}=\frac7{20}.
]
The upper probability bound follows from the first-blocker theorem: raw length L requires first blocker p>=(7/20)(L-O(1)). Thus all smaller odd primes divide q+8; each imposes one unit residue out of p−1. The prime number theorem gives log of the corresponding product of (p−1) as (7/20+o(1))L, hence the lower bound on -log D(L).

For the matching lower probability bound, fix any small delta>0 and a single collar-free template beginning on the same named phase of the recurrent four-gap word. For primes p<=(7/20+delta)L impose q=−8 modp. The phase repeats on a proper set of at most four residues (also proper mod3), so those wheels pass for every length. For p>(7/20+delta)L up to L+1, choose the inverse j of 2(q+8) modp in a fixed small interval about 3p/7. The maximum pure-circle spacing depends continuously and piecewise affinely on j/p and reaches 5/7 of circumference 4p. Consequently for all sufficiently large L a whole interval of width c_delta p choices gives G>=L+5. The margin 5 ensures a length-L pure substring aligned to the chosen start phase fits: the G−2 possible raw length leaves at least three positions to align mod4. Only one inverse is forbidden by q=0 modp. Thus at least c'_delta p legal parameter residues per such wheel pass the SAME template; the unspecified starting translations may legitimately vary modulo p and are glued by CRT. The product of these fractions over at most pi(L+1) primes loses exp(-O_delta(L/log L)). The smaller forced primes lose exp(-((7/20+delta)+o(1))L). Take arbitrarily small fixed delta to prove the limit. This is the full admissible parameter distribution, not a distribution of actual prime runs.

## Replay (exact integer arithmetic up to the indicated 10^13 bound)

```js
function primes(n){let a=new Uint8Array(n+1),P=[];for(let i=2;i<=n;i++)if(!a[i]){P.push(i);if(i*i<=n)for(let j=i*i;j<=n;j+=i)a[j]=1}return P}
const mod=(x,p)=>(x%p+p)%p;
function templates(q){let W=[3,4,q+5,q+4], C=[q+1,q+2,1,2,q+3];return [...W.map((_,f)=>[f,[]]),[1,[5]],...C.map((_,j)=>[3,C.slice(j)]),[3,[3,2,q+3]]].map(([f,c])=>[c,W.map((_,j)=>W[(f+j)%4])])}
function mask(q,m,p){let z=0;for(const [i,[c,W]] of templates(q).entries()){if(m<c.length)continue;const set=new Set([0]);let a=0;for(let j=0;j<m;j++){a=mod(a+(j<c.length?c[j]:W[(j-c.length)%4]),p);set.add(a);if(set.size===p)break}if(set.size<p)z|=1<<i;}return z}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function density(m){let dp=new Map([[2047,1n]]),den=1n;for(let p of primes(m+1)){if(p===2)continue;let h=new Map();for(let q=1;q<p;q++)if(p!==3||q===1){let j=mask(q,m,p);h.set(j,(h.get(j)||0n)+1n)}let next=new Map;for(let [a,b] of dp)for(let [c,d] of h){let v=a&c;if(v)next.set(v,(next.get(v)||0n)+b*d)}dp=next;den*=BigInt(p===3?1:p-1)}let num=Array.from(dp.values()).reduce((a,b)=>a+b,0n),g=gcd(num,den);return [num/g,den/g].join("/")}
function M(p){return (20*p-[7,41,5,25,17,9,29][p%7])/7-(p===41?2:0)}
function upper(p){return p===7?18:p===13?33:p===41?113:M(p)+(p%7%2?2:1)}
const max=1e13,div=primes(Math.floor(Math.sqrt(max)));
function first(m){let P=primes(m+1),prod=3;for(let p of P){if(p<=3)continue;if(upper(p)<m)prod*=p;else break}let fixed=2047;for(let p of P)if(p>2&&prod%p===0)fixed&=mask(mod(-8,p),m,p);
let W=P.filter(p=>p>3&&prod%p!==0).map(p=>[p,Array.from({length:p},(_,r)=>r?mask(r,m,p):0)]);let count=0,survive=0;
for(let q=prod-8;q<=max;q+=prod){if(q<11||q%2===0)continue;count++;let z=fixed;for(let [p,A] of W){z&=A[q%p];if(!z)break}if(!z)continue;survive++;let prime=true;for(let p of div){if(p*p>q)break;if(q%p===0){prime=false;break}}if(prime)return {m,q,prod,count,survive,z}}return {m,prod,count,survive}}
let records=[],last=0;
for(let m=41;m<=87;m++){let r=first(m);if(r.q!==last){records.push(r);last=r.q;}if(!r.q)break}
if(records.map(x=>x.q||0).join()!=="1636627,4489477,11486467,111546427,121246117,1013617597,3234846607,100280245057,0")throw Error("records");
if(records.at(-1).count!==1546||records.at(-1).survive!==0)throw Error("87");
if(density(29)!=="2191/2027520"||density(40)!=="667/20275200"||density(100)!=="17988433/749778821151975014400")throw Error("density");
```

Three archive transfers: [prime-ending named flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) distinguishes chronology from a histogram; [divisor-board marked columns](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591) retains the common witness across charts; [two-prime flow/three-chart hypergraph model](https://github.com/eliottcassidy2000/abstract-structures/blob/09e47ed9eaa911a897121699d2829d7c212e8e50/abstract-concepts/residue-chart-greedy-flow-hypergraph-transition.md) motivates the intersection mask rather than multiplying separate existence probabilities. The width here is exactly eleven and all prime charts glue through that finite register. No assertion about prime adjacency beyond the independently proven early-start work is inferred from this large-q admissibility census.
