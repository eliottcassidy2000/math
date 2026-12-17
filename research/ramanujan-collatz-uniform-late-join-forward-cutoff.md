# A single dyadic cutoff for the union of all late pre-drop Collatz joins

Keep the [missed step-five cylinder](https://github.com/eliottcassidy2000/math/blob/17e9bd3260597f88170d92902e10923bdae55159/research/collatz-missed-phase-first-nine-all-length-union-under-one-twelfth.md): x=507+512u, u=1 mod 3^14. The first nine bits are 110110110. Use the shortcut map. A pre-drop join is a fresh inverse path from a positive source smaller than x whose marked forward landing occurs strictly before the first forward height drop below x. Rival square status and reverse length may be arbitrary.

For s≥0 let B_s count length-s binary words whose prefix odd counts k_j satisfy

    3^(6+k_j) > 2^(9+j)  for every j=0,...,s.

In the arithmetic progression of integer seeds the set with a pre-drop join at **any** time at or after 9+s has upper relative natural density at most B_s/2^s. The upper bound is uniform over the entire late union; it charges no individual landing or inverse word and does not require independence between landings. Examples:

| earliest late time | exact numerator | denominator | upper bound |
|---:|---:|---:|---:|
| 41 | 80748398 | 2^32 | 1.881% |
| 73 | 47114820573355576 | 2^64 | 0.256% |
| 137 | 42799727766064422140887919429465027 | 2^128 | 0.01258% |

Proof. Each j-step continuation specifies one residue of u on the dyadic side, independent of u mod 3^14 by CRT. This follows from the odd numerator of the affine slope after each prescribed shortcut prefix. At a given prefix, the actual height is (A x+C)/D, where A=3^(6+k_j), D=2^(9+j) and C≥0 depends only on the word. Equality A=D is impossible. For fixed s the finitely many words with a slope below one at some prefix can survive only for bounded x: use x≤C/(D−A) at that prefix. The other words stay above x through the cutoff. The counting recurrence below therefore gives *exact* relative density of all survivors through that time, and hence the upper bound for the late-join subset regardless of reverse path length. The already established [first-drop ballot argument](https://github.com/eliottcassidy2000/math/blob/0cea617eccde5bf233166d8c23073e64d4c08af9/research/ramanujan-collatz-marked-pell-first-drop-sharp-tail.md) applies with prefix (T,K)=(9,6), giving B_s/2^s = Theta(rho^s/s^(3/2)), rho=0.96590655... . The asymptotic is for the envelope, not for joins.

More generally a prefix cylinder with a finite same-seed ternary cover C for its early joins can account for the early and late events without double charging. If the total ternary measure of C is c, then the early union plus the full late band has relative upper density at most c+(1−c)B_s/2^s. For any finite approximation to C this is ordinary CRT. For an infinite open ternary cover one must use it as a product-Haar certificate in the inverse-limit model; a bound on its Haar measure by itself need not bound its upper natural density on integer seeds. In particular the 0.082151 first-nine open ternary cover is not added to the above natural-density bounds as though it were a finite congruence test. In the product model, the two bounds can combine directly, and the middle times between 9 and 9+s remain unbudgeted.

What transfers from [Tao's first-passage argument](https://arxiv.org/abs/1909.03562) is the idea of cutting at a forward stopping boundary rather than pricing an unbounded list of visits. Tao needs a substantially stronger statement about transport of the landing distribution; the elementary cutoff here does not supply it. A purely ternary bound on later joins after conditioning on a particular long surviving dyadic itinerary, or a bound for joins after the original seed has already dropped, is still open here. The natural-density statement is for the full indicated CRT progression, not for arbitrary Pell-restricted subsequences, nor a proof of Collatz.

```js
function scan(N){let v=[1n];const out=[];let p3=Array.from({length:N+7},()=>0n);p3[0]=1n;for(let j=1;j<p3.length;j++)p3[j]=p3[j-1]*3n;
for(let s=0;s<=N;s++){if(s){const w=Array(s+1).fill(0n);for(let k=0;k<=s;k++)if(p3[6+k]>(1n<<BigInt(9+s)))w[k]=(v[k]??0n)+(v[k-1]??0n);v=w;}out.push(v.reduce((a,b)=>a+b,0n));}return out;}

const b=scan(128);
if(b[32]!==80748398n||b[64]!==47114820573355576n||
 b[128]!==42799727766064422140887919429465027n)throw Error("survivor book");
```
