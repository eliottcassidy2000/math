# Reading A000568 by peeling symmetry cycles

The [A000568 atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) asks what survives unmarking. Here the count comes from a recursive state of odd symmetry cycles, not a census of the next tournament order. The same state distinguishes the three members of the [level-11 newform fibre](https://www.lmfdb.org/EllipticCurve/Q/11/a/) in the archived local tests. The formula still uses arithmetic; it is not a claim that an undecorated Dynkin diagram or an elliptic newform alone contains the answer.

## The recursive read and its minimal seam state

A vertex permutation with an even cycle cannot fix a tournament: its half-turn on that cycle reverses an opposite pair. For odd cycles, no power reverses any pair it stabilizes. Each orbit of unordered pairs therefore contributes one independent orientation bit. This gives the classical [Davis formula recorded with A000568](https://oeis.org/A000568/internal). The explicit state for adding another cycle is particularly small to write. Let c_d count the existing cycles whose lengths are multiples of d. On adding a new odd cycle of length a,
```
c_d ← c_d + 1[d | a],
new bits = (a−1)/2 + Σ_(d|a) φ(d)c_d,
```
where the second line uses the old c. Internal chords give the first term. Between cycles of lengths a,b the difference of the cyclic phases has gcd(a,b) classes; summing gcd(a,b)=Σ_(d|gcd(a,b))φ(d) gives the second term. Thus every added odd cycle uses a divisor staircase, with free bits read from a common divisor bank.

This state is exact for every bounded next-cycle menu. If the allowed new lengths are all odd a≤h, subtract the known internal bits and use divisor inversion to recover φ(d)c_d for every odd d≤h. Hence no two different truncated divisor states have identical increments on that menu. For a concrete failure of a one-number read, types (7,1) and (5,3) both have four free bits on eight vertices; appending a 3-cycle produces seven bits versus nine (128 versus 512 fixed boards). The old fixed count, even together with the vertex count and the total number of cycles, cannot tell the next contribution.

For an actual recursion define F_n(u) to sum 2^(free bits)×Π_d u_d^(c_d) over permutations on n named vertices with odd cycles. The cycle containing label 1 has length a and can be built from an ordered list of a−1 other labels, so
```
F_0=1,
F_n(u) = Σ_(a≤n odd) (n−1)_(a−1) · 2^((a−1)/2) · Π_(d|a)u_d
                         · F_(n−a)((2^(φ(d)·1[d|a])u_d)_d).
A000568(n) = F_n(1,1,…) / n!.
```
Here (n−1)_(a−1) is a falling factorial. The recursion, run through n=14 below, returns 903,753,248 at n=11 without enumerating the order-11 tournaments.

## Where the type-A diagram is literal, and where it is not

The unordered pairs index opposite root pairs ±(e_i−e_j) of type A_(n−1); the Weyl group acts on their choices of signs exactly by relabeling tournaments. This is stronger than an analogy. But the [archived Burnside/Cartan comparison](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/burnside-tower-as-lie-algebra.md) has an even-order qualifier: a fixed-count factorization does not produce a global equivariant binary decomposition.

Write C for the F₂ edge space, ∂:C→V₀ for endpoint parity in the sum-zero vertex space, and Z=ker∂. If σ has odd order, average over ⟨σ⟩ to obtain the exact fixed-space sequence 0→Z^σ→C^σ→V₀^σ→0. Since one constant bit per odd cycle gives a vertex fixed vector, the target has dimension k−1 for k cycles. This proves the fixed-count factorization into cycle-space bits and k−1 root-lattice parity bits. At odd n the binary coboundary δ gives an S_n-equivariant section, since ∂δ acts as nI on V₀.

At even n≥4 there is **no** S_n-equivariant section, not just a failure of that particular δ. If s were a section, s(e_i+e_j) would be invariant under the stabilizer of {i,j}, hence constant on three edge types: ij, edges on the remaining vertices, and cross edges. Its required boundary forces the first coefficient to be 1 and the second 0, since n−2 is even and n−3 is odd. So it has the form ij + b δ(e_i+e_j), with b common to all pairs by equivariance. Summing over the three pairs in a triangle gives the nonzero triangle, whereas the three inputs sum to zero. This is the obstruction: the odd-permutation fixed sectors split, but their splittings cannot be promoted to one Weyl-equivariant binary Cartan chart.

## The exact level-11 comparison

The [archive's level-11 calculation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/schoenfeld_level11_torsion_flags_20261129/README.md) finds killed-by-five counts (5,25,5) at prime 31 and (25,25,5) at 61 for 11.a1, 11.a2, 11.a3, despite the shared newform. Treat Frobenius as a permutation of the 25 geometric five-torsion points, not of the rational points alone. At these primes its determinant mod 5 is 1. If its fixed space has size 25 it is the identity. If size 5, a fixed eigenline and determinant 1 force a nontrivial unipotent, with cycle type 1^5 5^4. Plug either into the same A_(24) orientation read: the identity fixes 2^300 tournaments and the unipotent fixes 2^68.

Thus the two rows of fixed-orientation exponents are **(68,300,68)** and **(300,300,68)**. They distinguish all three isogenous curves by the same cycle input that the A000568 recursion uses. The newform itself cannot see the distinction. More generally a nontrivial unipotent on F_l² for odd prime l has l fixed points and l−1 cycles of length l, and hence (l³+l²−3l+1)/2 free orientation bits. This is an exact marked transfer, not a modular-form formula for A000568.

```js
function replay(N){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const phi=Array.from({length:N+1},(_,n)=>Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(i,n)===1).length);
 const memo=new Map();
 function L(n,t){if(!n)return 1n;const k=n+":"+t.slice(1,n+1).join(",");
  if(memo.has(k))return memo.get(k);let m=0n,fall=1n;
  for(let a=1;a<=n;a++){
   if(a&1){let w=(a-1)/2,u=t.slice();
    for(let d=1;d<=a;d++)if(a%d===0){w+=t[d];u[d]+=phi[d];}
    m+=fall*(1n<<BigInt(w))*L(n-a,u);
   }
   fall*=BigInt(n-a);
  }
  memo.set(k,m);return m;
 }
 let f=1n,z=[];for(let n=0;n<=N;n++){f*=BigInt(n||1);const k=L(n,Array(N+1).fill(0));if(k%f)throw Error("integrality");z.push(String(k/f));}
 return z;
}
console.log(replay(14))
```
