# Complete all-modulus digital density law: gcd is the only fixed-congruence witness obstruction

2026-12-23. Extend the 135-primitive-partner obstruction (caeefb25) from odd moduli to all congruence classes of the actual half-count. This identifies the precise limitation of refining fixed-modulus witness-density tests, even though exact integer image collisions remain. It complements the positive 0/10 compiler of Riemann, Euler, Kaczynski and Erdős; unrestricted binary words, not merely the sparse compiler language, are counted below.

## 1. Full mixed-radix Markov bank
Let F(q)=q-Q(2q), where Q is the binary inversion mark. The direct digit recursion (see Riemann's exact integer inverse) is
  F(2q)=F(q), F(2q+1)=F(q)+ceil(q/2).
Fix M>=1. Process the binary digits of q on states (q mod 2M, F mod M). Appending e sends
  (q,f) -> (2q+e, f+e ceil(q/2))
with the indicated moduli. The extra factor 2 in the q register is essential: ceil(q/2) modulo M is well-defined on q mod 2M, NOT necessarily on q mod M.

The transition graph has 2M^2 states and indegree/outdegree two. Indeed for a target q' its final bit e is fixed; q has exactly two preimages modulo 2M, and each determines a unique previous f. Therefore its random-digit chain has the uniform stationary law. It is irreducible, with a self-loop at (0,0), by the following actual positive-word argument.

### Reachability without inverting 2
It is enough to prove positive reachability on the larger simultaneous modulus N=2M using only A=append 0 and B=append 01, which act on (q,F) as
  A(q,F)=(2q,F), B(q,F)=(4q+1,F+q).
Write N=2^a U, U odd. On U, transitivity is Euler's a417d00e (with u=-F), and inverse generators can be replaced by finite positive repetitions. Choose L>=a a positive multiple of ord_U(2), taking any L>=a if U=1.
1. Apply A^L to clear the dyadic q state.
2. Starting q=0 modulo 2^a, each padded action A^(L+1), or B followed by A^L, realizes the corresponding odd action and preserves q=0 and F modulo 2^a. Thus any odd state can be reached without touching the dyadic F register.
3. Starting dyadic q=0, words B A^j B A^a add exactly 2^j to F modulo 2^a and again clear q, for j=0,...,a-1. Choose those bits to set the dyadic F as desired, allowing the odd state to move.
4. Repeat the buffered odd stage to get q=0 mod N and any prescribed F mod N, preserving the desired dyadic F.
5. Append any binary address for the desired final q. From zero q, this changes F by its exact deterministic address mark; preadjust F in step 4 to achieve the target.
This is an actual positive word path between any two simultaneous residue states. Projecting its A/B segments to the original (q mod 2M,F mod M) one-bit chain proves irreducibility. In step 5 the one-bit recurrence on the enlarged simultaneous register is not needed as a Markov map; from q=0 mod N, appending bits could depend on q mod 2N when using ceil. To implement the target address for the ORIGINAL state, instead clear q modulo 2M=N as above and set F modulo M, which is all that the target path needs: ceil(q/2) is then determined modulo M. Steps 1--4 use only the well-defined A/B maps modulo N. Consequently the final append is fully valid on the original state.

Thus the finite random-bit chain converges to uniform for every fixed M. Exact BFS checked indegrees and reachability for M=2,3,4,6,8,9,10,12,16,18,24,32,48,64 (mixed and pure powers included). It is not claimed the mixing is fast uniformly in M.

## 2. Fixed low suffix does not bias the F register
If (q,F) is uniform on its full bank and any fixed binary word of length k is appended, q shifts deterministically and F adds a function of the old q only. Consequently F remains uniform mod M *conditional on every possible final q residue*. Writing M=2^b V with V odd, for k>=b+1 the final q mod 2^(b+1) is pinned by the suffix, whereas q mod V stays uniform as doubling is invertible there. F remains independent uniform mod M. By the same high-prefix, free-middle-bit, fixed-low-suffix dyadic rectangle argument as caeefb25, this gives joint equidistribution of q/X and eta(q) with (q mod V,F mod M). No assertion of independent successive Hamilton counts is involved.

## 3. Complete conditional witness law
Define Y(p,q)=(H(p,q)+1)/2, integral since the strong count H is odd. With h=h_p, l=l_p both odd,
  Y=(h+l)/2+(h+l)q-hF(q).
On the dyadic factor of M, h is a unit; uniform F makes Y uniform regardless of q's bottom bits. On the odd factor V, the image of the two-variable linear form in independent q,F has index g=gcd(h,l,V)=gcd(h,l,M). Because g is odd it divides (h+l)/2 as well. Thus, conditional on arbitrary fixed high and low address cylinders, Y has asymptotically uniform distribution over multiples of g modulo M. The cutoff H<=X is the same Riemann-integrable normalized height region as before, of area w_p. Therefore for EVERY fixed M>=1 and residue c,
  # {q>=2: H(p,q)<=X, Y(p,q)=c mod M}
   = (g/M) w_p X + o_(p,M)(X), if g | c,
   = 0, otherwise.
In terms of H, this treats all odd residues modulo 2M. So the 135-primitive-bank bound survives every dyadic refinement, but one cannot sharpen the necessary primitive-only witness-sum criterion by mere fixed congruence subdivision: for each primitive partner g=1, every odd progression receives the same relative witness density. Conversely if the primitive density sum is >=1/2 then, at the level of witness populations only, all fixed odd progressions meet that necessary bound, even without any nonprimitive partners. Counting DISTINCT values, not witnesses, is the remaining obstruction; the theorem does not show sufficiency of any finite partner bank.

## Exact small mixed-chain replay
```js
for(let M of [2,3,4,6,8,9,10,12,16,18,24,32,48,64]){
 let n=2*M*M,idx=(p,f)=>p*M+f,T=Array.from({length:n},()=>[]),indeg=Array(n).fill(0);
 for(let p=0;p<2*M;p++)for(let f=0;f<M;f++)for(let e=0;e<2;e++){
  let z=idx((2*p+e)%(2*M),(f+e*Math.ceil(p/2))%M);
  T[idx(p,f)].push(z);indeg[z]++;
 }
 if(indeg.some(x=>x!==2))throw Error("indegree");
 let q=[0],dist=new Int32Array(n).fill(-1);dist[0]=0;
 for(let i=0;i<q.length;i++)for(let j of T[q[i]])if(dist[j]<0){dist[j]=dist[q[i]]+1;q.push(j)}
 if(q.length!==n||!T[0].includes(0))throw Error("connectivity");
 console.log(M,n,dist.reduce((a,b)=>Math.max(a,b),0));
}
```
The replay from 0 suffices to confirm strong connectivity in a finite balanced directed graph (a proper reachable closed set would have no entering edges and could not contain every vertex; equality of indegree/outdegree on cuts rules out any downstream condensation edge).

## Structural dictionary
- 6e2c18a0, adjacent-bit prime stencil versus Chan–Pak rank reversal: the doubled q modulus carries the exact neighbor correction ceiling(q/2); using only q mod M loses that bit.
- 0b96dd68, adaptive CRT atlas for Erdős 25 separating global bridge tests: the buffered odd/dyadic stages are exact local transports, while distinct-value coverage is a global bridge not delivered by either local count.
- 5a37804e, size-six extinction Markov reduction and coefficient-descent residual: one may inherit an exact finite random bank from a digital address language, but one should not identify it with actual Collatz trajectory sampling. Here randomness is exactly uniform free address bits, so no independence conjecture is being smuggled into the count.
The next step should measure actual within- and cross-partner collisions, or develop a genuinely nonlocal count-padding move, rather than further refine fixed congruence witness densities.
