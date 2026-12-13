# A203069 and the narrowest eleven-prime patterns ending in 6,6

The shortest possible span of eleven consecutive primes **all greater than 11** with final gaps 6,6 is 42. There are exactly two admissible patterns at that span. Both actually occur with all eleven primes consecutive, but only one can contain A203069's consecutive unread-prime pair. The Hardy–Littlewood predicted ratio of the two patterns is **21:16 in favor of the A203069 pattern**; under the conjecture, 21/37 of occurrences attaining this minimum span give a double miss. No infinitude of either pattern is proved.

The starting point is the [exact collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb) and the [third-pair replay](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce).

## The extremal width constraint

Normalize the first prime to offset 0 and the last to D. The fixed offsets are 0, D−12, D−6, D, and we must choose seven from the strictly intervening even offsets 2,4,...,D−14. All primes exceed 11, so the offset set must omit a residue modulo each of 2,3,5,7,11. Primes larger than 11 impose no obstruction on eleven offsets. The finite enumeration below finds none for even D<42 and exactly:

- A = {0,2,6,8,12,18,20,26,30,36,42};
- B = {0,2,6,12,14,20,24,26,30,36,42}.

These are the only admissible shapes, whether or not primality of unmarked intermediate sites is imposed. The starting residues modulo 210 are respectively 11 and 17. In A the only unmarked offset not already forced composite by 2,3,5,7 is 32; in B all unmarked offsets are forced composite for starting prime >11. In particular the two patterns cannot coincide at a common starting prime beyond the small exceptions. B is the A203069 core shifted to start at zero: its center is starting prime +30 and is 47 mod 210, unlike A.

A genuinely consecutive occurrence of A starts at **187735172741**; offset 32 is composite, equal to 19 × 9880798567. This is an example, not a claim of first occurrence. Thus even minimization of the diameter among eleven consecutive primes ending in 6,6 cannot replace the A203069 collar test. B occurs at 17, the prefix double miss; larger occurrences of B still require its two composite collars for a double miss.

## Two finite local factors account for the asymmetry

Use [Hardy and Littlewood's prime-tuple prediction](https://doi.org/10.1007/BF02403921). For K of size eleven let c_q(K) count available starting residues modulo q, equal to q minus the number of distinct K-residues. The series is the product of (c_q(K)/q)(1−1/q)^(-11) over primes q.

Every factor agrees except at 11 and 17: (c_11(A),c_11(B))=(2,3) and (c_17(A),c_17(B))=(8,7). This comparison is finite because no positive difference exceeds 42. Therefore the exact series ratio is S(B)/S(A)=(3/2)(7/8)=21/16. The relative **frequency** depends on the conjecture. Making A strictly consecutive removes at most the A∪{32} tuples. Imposing the two collars on B removes at most the tuples for B∪{−6} and B∪{−4}. Each removed count is O(X/log^12 X) by the fixed-pattern Selberg upper-bound sieve (see the tool used in [A Power Lower Bound for Runs of Distinct Prime Gaps](https://www.ulam.ai/research/erdos852.pdf)); an inadmissible extension would contribute at most finitely many. These errors are one log below the Hardy–Littlewood main term for A or B. This gives the conditional 21/37 fraction among extremal strictly consecutive strings. Without the conjecture, both the two-shape classification and the bound on the exceptional counts still hold.

## Replay (JavaScript)

```js
const A=[0,2,6,8,12,18,20,26,30,36,42],B=[0,2,6,12,14,20,24,26,30,36,42];
const small=[2,3,5,7,11];
const mod=(x,p)=>(x%p+p)%p;
const count=(K,p)=>p-new Set(K.map(h=>mod(h,p))).size;
const tuples=[];
for(let D=20;D<=42;D+=2) {
  function choose(next,S) {
    if(S.length===7) {
      const K=[0,...S,D-12,D-6,D];
      if(small.every(p=>count(K,p)>0))tuples.push(K);
      return;
    }
    const left=7-S.length;
    for(let h=next;h<=D-14-2*(left-1);h+=2)choose(h+2,[...S,h]);
  }
  choose(2,[]);
}
if(JSON.stringify(tuples)!==JSON.stringify([A,B]))throw Error("classification");
const smallWheel=[2,3,5,7], primes=[...small,13,17,19,23,29,31,37,41];
const residues=K=>Array.from({length:210},(_,r)=>r).filter(r=>K.every(h=>smallWheel.every(p=>(r+h)%p)));
const interior=(K,r)=>Array.from({length:43},(_,h)=>h).filter(h=>!K.includes(h)&&smallWheel.every(p=>(r+h)%p));
if(String(residues(A))!=="11"||String(residues(B))!=="17"||
   String(interior(A,11))!=="32"||interior(B,17).length)throw Error("wheel");
const differences=primes.filter(p=>count(A,p)!==count(B,p)).map(p=>[p,count(A,p),count(B,p)]);
if(JSON.stringify(differences)!=="[[11,2,3],[17,8,7]]")throw Error("series");
function prime(n){
  if(n<2||n%2===0)return n===2;
  for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;
  return true;
}
const n=187735172741;
if(!A.every(h=>prime(n+h))||n+32!==19*9880798567||!B.every(h=>prime(17+h)))
  throw Error("occurrences");
console.log({tuples,differences,consecutiveA:A.map(h=>n+h)});
```
