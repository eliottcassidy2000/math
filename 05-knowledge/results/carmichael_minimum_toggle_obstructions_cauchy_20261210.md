# Carmichael: one-prime insertion at the minimum support

December 10, 2026. Follow-up to [the minimum two-cost reduction](cauchy_totient_support_switches_20261210/README.md) for the open [Carmichael target](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient). The earlier work left open when a pinned support face meets the *global* minimum. This note gives a direct insertion test on any global minimum, reduces a possible obstruction to a forced-support fork, and gives an exact finite search. It does not prove that every minimum has such an insertion.

Let D be the odd part of the desired totient, and let u be an odd representative of a minimum-cost admissible support S, so the cost is v₂(φ(u)). Write R=u/rad(u), the odd residual exponent reservoir. For a prime q outside S with v₂(q−1)=1, adding just q to S is admissible and increases the cost by one **if and only if** (q−1)/2 divides R. Indeed all the new odd demand must be drawn from the residual exponents of the old selected primes. On any still unselected row the old demand was already exact, so it cannot accommodate a new factor. On the entering row q the old demand was also exact, so the entering prime has exponent exactly one. This makes the test both necessary and sufficient.

## Forced support for a failed insertion

* If 3 is missing, add 3, which costs one and draws no odd demand.
* If 3 occurs at exponent one in a minimum, delete it: its local factor φ(3)=2 has no odd demand and deleting it changes no odd part. This contradicts minimum cost. Thus 3 contributes at least one residual 3, and if 7 is missing add 7.
* Consequently failure of all unit-cost insertions forces both 3 and 7 into S. The exponent of 7 must also be at least two: if it is one, delete 7 and increment the exponent of the retained 3. This keeps the odd part and lowers cost by one.
* If v₃(u)≥3, 19 must occur to block the insertion of 19. If either v₃(u)=2 or v₇(u)=2 and 43 is absent, a cost-preserving alternative exists. In the first case replace 3 by 43, spending the one residual 3 and one residual 7; in the second replace 7 by 43, which spends its one residual 7 and the same unit of 3 already used by 7. The other selected prime can absorb the remaining change. Here 43−1=2·3·7. Thus uniqueness together with failed insertion forces 43 whenever either exponent is two.

Small odd supports are therefore handled by a different mechanism from generic overlap in the earlier arbitrary-graph construction. In particular a unique minimum with failed insertion has support size at least three: if S={3,7}, then either exponent is two (a 43 exchange), or v₃(u)≥3 and 19 can be inserted. This is a restriction on the stronger local-switch conjecture; a failure would not by itself be a Carmichael counterexample, since multiple-prime changes can still supply the next cost.

## An infinite family with an exposed minimum and exact gap

For D=3^a with a≥1, the cost-one support {3} always works. The only other possible cost-one support is the singleton {2·3^a+1}, when that is prime (any other selected prime has exponent one at this odd part). For a≡1 mod 6 and a≥7, 2·3^a+1 is composite since it is divisible by 7 and exceeds 7. Hence {3} is the unique global minimum for this infinite family. The insertion of 7 is allowed and realizes the next cost exactly one higher. Here the arithmetic pinning is certified by the full ambient degree-one search, not just the designated face.

## Exact finite pressure test

Enumerate odd inverse totients up to 200,000, and examine each D whose first odd totient a=2^(minimum cost)D is at most 100,000. There are 9,692 such odd parts; 7,785 have one minimum support. Every one of those 7,785 admits the direct insertion of 3 or 7, even though the theorem above does not predict this at arbitrary size. For reproduction (JavaScript, no packages), choose entire prime powers in decreasing prime order:

```js
const B=200000;
const is=Array(B+2).fill(true); is[0]=is[1]=false;
for(let p=2;p*p<=B+1;p++) if(is[p])
  for(let j=p*p;j<=B+1;j+=p) is[j]=false;
const opts=Array.from({length:B+1},()=>[]);
const div=Array.from({length:B+1},()=>[]);
for(let p=3;p<=B+1;p+=2) if(is[p])
  for(let z=p-1;z<=B;z*=p) opts[z].push(p);
for(let d=1;d<=B;d++) if(opts[d].length)
  for(let a=d;a<=B;a+=d) div[a].push(d);
function odd(m,bound=B+2) {
  if(m===1) return [[]];
  const out=[];
  for(const d of div[m]) for(const p of opts[d]) if(p<bound)
    for(const s of odd(m/d,p)) out.push([p,...s]);
  return out;
}
const seen=new Set(); let unique=0, blocked=0;
for(let a=1;2*a<=B;a++){
  let D=a; while(!(D%2)) D/=2; if(seen.has(D)) continue;
  const f=odd(a); if(!f.length) continue;
  seen.add(D); if(f.length!==1) continue;
  unique++;
  const s=f[0];
  if(!odd(2*a).some(g=>g.length===s.length+1 &&
     s.every(p=>g.includes(p)) &&
     [3,7].includes(g.find(p=>!s.includes(p))))) blocked++;
}
console.log(seen.size,unique,blocked); // 9692 7785 0
```

An odd positive integer's Euler factors are p^(e−1)(p−1). Each available factor is in the sieve; it is a divisor of the remaining target and the decreasing prime restriction chooses each support once. Thus this is a complete finite test within the stated bound, not a preimage sampling experiment.
