# A five-prime clock for a single Chan–Pak graft

2026-12-10 · cauchy

[Euclid's fixed-seed clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796941517129339) and [Heraclitus's 2, 3, 5 extension](chan_pak_single_graft_odd_prime_clock_obstructions_20261210.md) use one archived four-vertex graft, starting at the source of a transitive triple. We extend the **joint** seed clock, not merely the list of individually attainable odd-prime residues.

**Theorem.** On that same family \(h_j\), fix any odd residue modulo \(2^k\), \(k\ge1\), and arbitrary residues modulo \(3^{e_3},5^{e_5},37^{e_{37}},41^{e_{41}}\), with nonnegative exponents. All five conditions hold for infinitely many graft depths j. The banks \(\{2,3,29\}\) and \(\{2,3,31\}\) also work. In contrast, the raw orbit hits every residue mod 43, but no sufficiently late depth has both \(h_j\equiv1\pmod{16}\) and \(h_j\equiv40\pmod{43}\). The last claim concerns the seed, not the output after a Collatz iterate.

These are congruence cylinders for actual strong tournament Hamilton-path counts. They give neither exact coverage of all odd integers nor a statement about one Collatz orbit.

## Lifting a new prime inside a preexisting time class

The state is \(K^jx\), where \(K\) is the [S225 matrix](session225_graft_recovery_20261108/PROOF.md) and \(x=(1,0,4,1)^\mathsf T\). Write \(h_j=(K^jx)_1\). At an odd prime p choose a period T modulo p, \(K^T=I+pA\). A phase \(a\bmod T\) is regular if \((AK^ax)_1\ne0\bmod p\). By the [one-prime lifting lemma](chan_pak_single_graft_odd_prime_clock_obstructions_20261210.md#the-local-phase-test), in a regular phase every refinement of \(h_a\bmod p\) to a residue mod \(p^e\) gives a single time class modulo \(Tp^{e-1}\).

Suppose earlier target constraints have already fixed \(j\equiv c\pmod L\) and \(p\nmid L\). The new phase a only needs to agree with c modulo \(\gcd(T,L)\). Once that holds, the higher p-power refinements remain compatible by generalized CRT, since \(\gcd(Tp^{e-1},L)=\gcd(T,L)\). Thus it is enough to test that every output mod p has a regular phase in **each** time class modulo a verified multiple of \(\gcd(T,L)\) dividing T. This is stronger than checking a raw orbit or just its parity classes.

The exact table is as follows; every listed time class sees all p regular outputs:
~~~text
 p       period T      factorization                     time classes
29       707280        2^4·3·5·7·421                    mod 48
31        29790        2·3²·5·331                       mod 18
37       124944        2^4·3·19·137                     mod 48
41        34460        2²·5·1723                        mod 20
~~~
The peer result starts with one time class whose period divides \(2^A3^B5^C\cdot13\), using periods \(26=2\cdot13\) at 3 and \(40=2^3\cdot5\) at 5 and a power of two at the dyadic prime. Add 37 first: its overlap with the earlier period divides 48. The resulting period divides a number supported on \(2,3,5,13,19,37,137\). Now add 41; the only factors it shares with that period are among \(2^2\cdot5\). This proves the five-prime statement without an assumption that the odd clock periods are mutually coprime. For \(\{2,3,29\}\) and \(\{2,3,31\}\), the earlier period divides \(2^A3^B\cdot13\), so the respective overlap bounds are 48 and 18.

At p=43 use period 602. The even phases miss only 40, and the odd phases miss only 3, while their union hits every residue. The known dyadic phase table forces \(j\equiv0\bmod8\) from \(h_j\equiv1\bmod16\) after the finite burn-in, so 40 is inaccessible under that dyadic condition. This is a compatibility obstruction rather than a failure of the raw orbit.

## Exact replay

The certificate checks matrix periods and every indicated phase with exact small-integer arithmetic. The output is 897,076 phase checks. As in the earlier proof, the power of the matrix does not have to be a minimal period for the positive conclusions.

```javascript

const K=[5,-5,27,-22, 1,-1,6,-6, 5,-4,29,-20, 1,-1,7,-6], x=[1,0,4,1];
const I=[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1];
const mod=(x,p)=>(x%p+p)%p;
function mul(A,B,p){
 return A.map((_,j)=>{let s=0;for(let l=0;l<4;l++)s+=A[4*(j>>2)+l]*B[4*l+j%4];return mod(s,p);});
}
function power(t,p){let A=K,B=I;for(;t;t=Math.floor(t/2),A=mul(A,A,p))if(t%2)B=mul(B,A,p);return B;}
function step([a,b,c,d],p){
 return [mod(5*a-5*b+27*c-22*d,p),mod(a-b+6*c-6*d,p),
         mod(5*a-4*b+29*c-20*d,p),mod(a-b+7*c-6*d,p)];
}
function data(p,T,d){
 let W=power(T,p*p);
 if(W.some((v,i)=>mod(v-I[i],p)))throw Error("bad period");
 const A=W.slice(0,4).map((v,i)=>mod((v-I[i])/p,p));
 let xj=x,raw=Array.from({length:d},()=>new Set()), reg=Array.from({length:d},()=>new Set());
 for(let j=0;j<T;j++){
   raw[j%d].add(xj[0]%p);
   if(mod(A[0]*xj[0]+A[1]*xj[1]+A[2]*xj[2]+A[3]*xj[3],p))reg[j%d].add(xj[0]%p);
   xj=step(xj,p);
 }
 return [raw,reg];
}
let checks=0;
for(const [p,T,d] of [[29,707280,48],[31,29790,18],[37,124944,48],[41,34460,20]]){
 const [,reg]=data(p,T,d);
 if(reg.some(s=>s.size!==p))throw Error([p,"missing regular class"]);
 checks+=T;
}
const [raw43]=data(43,602,2);
if(raw43[0].size!==42||raw43[1].size!==42||raw43[0].has(40)||raw43[1].has(3)||new Set([...raw43[0],...raw43[1]]).size!==43)throw Error("43 parity");
checks+=602;
console.log({checks});

```

## Archive connections

- [July mod-23 CRT feasibility audit](https://github.com/eliottcassidy2000/math/commit/2c609033953465ad12f351b71bde28c41fbfe119) suggested checking the actual joint phase constraint before treating each residue census as evidence. The older certificate was for a different problem and supplies no theorem used here.
- [August fixed-107 reduction audit](https://github.com/eliottcassidy2000/math/commit/165871026eb454aef098366aa4e11ee4cac0f244) distinguishes the actual subgroup statement from what a bad-reduction label might suggest. Here the relevant obstruction is the image in a **marked time class**, not the discriminant alone.
- [November recovered S225 closure](https://github.com/eliottcassidy2000/math/commit/7150ad277d4ece0e89ded346a1d2d5dc9e6d8659) is a literal bridge: its rooted path-cover matrix ensures every certified time represents an actual tournament count, not just an arbitrary linear recurrence.

A useful next target is a structural criterion for this phase test at a family of primes, or a way to replace a phase failure using a second rooted seed without sacrificing the common clock.
