# Exact bounded-factor composite coverage for the longest 6/12 collar words

The [global endpoint wheel](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md) leaves five thirteen-step words following the initial gap 4. The [actual consecutive-prime scan](https://github.com/eliottcassidy2000/math/blob/a787d935119306ac8ea8c410f2d4ccafdb21f4d4/research/gilbreath-actual-six-twelve-collar-nine-through-ten-billion.md) finds nine steps through ten billion. Here we check a different obstruction: can one residue class of the starting point make every endpoint avoid all wheel primes while forcing *every intervening odd candidate* composite with a factor in that same bank?

The least prime cutoff for such a residue class is:

| Word | Exact cutoff |
|---|---:|
| 1121221112111 | 47 |
| 1121222121112 | 59 |
| 1212212211122 | 47 |
| 1221112111221 | 43 |
| 2211122122121 | 59 |
| 221222122 (actual nine-step word) | 43 |

For each prime, enumerate residues of the same start that avoid zero at all endpoint offsets. Subtract their covered interior offsets from the remaining set; coalesce states only when those exact surviving offsets agree. Because the primes are distinct, CRT makes any concatenation of per-prime choices a single class, so this quotient is exact. Oddness at prime 2 is imposed independently by selecting an odd start. Testing the empty set after each cutoff establishes minimality *within this bounded-factor model*. Outside that model intervening points may have large factors, so the table does not exclude earlier actual prime runs.

Conversely these classes show that **if the prime k-tuples conjecture holds, each of the five thirteen-step words occurs infinitely often as actual consecutive gaps**. Fix a successful odd start class modulo the wheel product and restrict the endpoint linear forms to that progression. For primes dividing the product no endpoint is ever divisible. For primes outside it the original endpoint tuple was already admissible, and the wheel product is invertible. Prime k-tuples would therefore make every endpoint prime simultaneously for infinitely many arbitrarily large starts. Every interior odd offset is composite at those starts by the chosen class, and every interior even integer is composite as well. So the global upper bound 13 is conditionally attained; no unconditional prime-tuple occurrence is claimed.

The state reduction is the same as the [Collatz shared-digit gate](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md): retain the named unresolved sites, not a count of them, until all constraints can be glued to one common input.

```js
function consecutiveCost(w,Q){
 const E=[0,4]; for(const k of w)E.push(E.at(-1)+6*Number(k));
 const gaps=Array.from({length:E.at(-1)/2},(_,i)=>2*i).filter(x=>!E.includes(x)),B=[gaps];
 let S=B, pstar=null, cert=null;
 for(const p of Q){
  const A=Array.from({length:p},(_,a)=>a).filter(a=>E.every(x=>(a+x)%p));
  const M=new Map;
  for(const z of S)for(const a of A){const c=z.filter(x=>(x+a)%p), sig=c.join();if(!M.has(sig))M.set(sig,c);}
  S=[...M.values()];
  if(M.has("")){pstar=p;break;}
 }
 const score=Math.min(...S.map(x=>x.length));
 return [w,pstar,score,S.length,S.find(x=>x.length===score)];
}
const W=["1121221112111","1121222121112","1212212211122","1221112111221","2211122122121","221222122"];
const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59];
const got=W.map(w=>consecutiveCost(w,Q)[1]);
if(String(got)!=="47,59,47,43,59,43")throw Error(got);
```
