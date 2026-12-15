# Signed guards for the five remaining smaller Sierpiński candidates

[PrimeGrid's Seventeen or Bust account](https://primegrid.com/forum_thread.php?id=10202&menu=top) lists 21181,22699,24737,55459,67607 as the remaining smaller candidates below Selfridge's 78557. Here is a finite-cover obstruction for each. It follows the same signed-witness idea as [the 78557 37-free certificate](sierpinski-78557-172-signed-guards.md) but does not exclude any prime from a candidate bank.

Let a hypothetical finite bank of covering primes for k have period P, the lcm of their orders of 2. For each signed exponent e the progression of positive n≡e mod P is covered, so some bank prime divides the odd integer
```
g_k(e) = k·2^e+1  (e≥0),       k+2^(−e)  (e<0).
```
The negative case follows by multiplying by the unit 2^(−e), not by requiring an illegal negative input to the Sierpiński definition. Pairwise coprime guards force distinct bank primes. At signed heights |e|≤7500 a greedy exact calculation gives:

| k | distinct primes required in *any finite prime cover* |
|---|---:|
| 21,181 | 240 |
| 22,699 | 111 |
| 24,737 | 250 |
| 55,459 | 318 |
| 67,607 | 102 |

These are lower bounds, not optimum packings and not primality witnesses. A number can fail to have any small fixed cover and still have every term composite; the computation does not establish minimality of 78,557 or replace the current large-exponent search. It does show why trying only a Selfridge-sized cover cannot work on any of the five unresolved candidates.

```js
const ks=[21181,22699,24737,55459,67607], want=[240,111,250,318,102];
for(const [i,k0] of ks.entries()){
 const k=BigInt(k0),V=[];
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
 for(let t=0;t<=7500;t++)for(const e of t?[t,-t]:[0]){
   const g=e>=0?k*(1n<<BigInt(e))+1n:k+(1n<<BigInt(-e));
   if(V.every(q=>gcd(g,q)===1n))V.push(g);
 }
 if(V.length!==want[i])throw Error([k0,V.length]);
 console.log(k0,V.length);
}
```
