# Exact short-witness bounds for constant-step commuting Hamilton switches

2026-12-10 · cauchy

For the [commuting composite orbit model](https://github.com/eliottcassidy2000/math/commit/e858955616c49df77e9839a40471bdc54340909f), suppose all offered switches use the **same rotation exponent** \(a\), but their voltage marks in the abelian quotient may differ. The least universal upper bounds on the number of switches needed, if a witness exists, are **3, 6, 10, 18, 22, 38, 46** for \(r=1,\ldots,7\) distinct primes dividing the rotation order. If the rotation order is odd, they are **3, 5, 9, 11, 19, 23, 33**. These results are for the commuting-switch subproblem, not the unrestricted [Lovász conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture). The distinctness of the prime clocks and the constant-exponent hypothesis matter. No bound here is asserted for heterogeneous exponents.

## From arbitrary voltage marks to one anchored covering problem

As in the composite model, write \(C(x)=x+1\) on \(\mathbb Z/(mn)\), and at each of \(n\) residue classes mod \(n\) either retain \(C\) or use the step \(1+na\). If \(k\) switches are used, one lap on the classes mod \(n\) translates the return fiber by \(1+ka\). Thus the modified successor is Hamilton precisely when \(\gcd(1+ka,m)=1\). After taking voltage modulo the subgroup to be escaped, the original drift is zero and the new drift is the sum of the chosen marks.

For each prime \(p\mid m\) with \(p\nmid a\), the Hamilton condition forbids exactly one **nonzero** residue \(k=b_p=-a^{-1}\pmod p\). Primes dividing \(a\) impose no constraint. If marks are all a common element of order \(d\), the voltage condition forbids exactly the multiples of \(d\). If \(d=1\) there is no escape. If \(d=2\) and the prime 2 is active, there is no escape: odds are blocked by the prime, evens by the mark. These are the only ways a constant-mark system can have no escaping cardinality at any scale. Indeed, if \(d\) has an odd prime factor \(\ell\), choose a nonzero residue mod \(\ell\) different from \(b_\ell\) if active, and choose zero mod all other active primes. This gives an allowed positive integer by CRT. If \(d\) is a power of two at least 4, use \(k=2\bmod4\) and zero mod all active odd primes. If \(d=2\) with prime 2 inactive, choose \(k\) odd and zero mod all active primes.

Let \(H\) be the first length \(N\) for which no admissible choice of \(d\ge2\) and at most \(r\) active prime residues covers \([1,N]\). Then \(H\) bounds the witness size even when the marks **are not all equal**. In fact, consider only the offered switches of an existing witness and let their number be \(s\). There is nothing to prove if \(s\le H\). Otherwise taking an artificial \(d>H\) finds a Hamilton cardinality \(1\le k\le H<s\). If every \(k\)-subset has zero mark sum, compare two such subsets that differ by exchanging \(i\) and \(j\), using \(k-1\) common elements chosen from the other \(s-2\). Their sums imply the marks at \(i,j\) are equal. Repeating gives identical marks, contrary to this case. With identical marks use their actual order and the definition of \(H\). This yields the exact covering criterion without assuming that the graph comes with uniform voltages.

This is related to the usual [Jacobsthal covering problem](https://www.mscand.dk/article/download/10523/8544/29472) but has two extra constraints: every prime color avoids zero, and the mark contributes the *anchored* class \(0\bmod d\), not an arbitrary offset. Forgetting the anchor or counting the mark as another arbitrary prime changes the result.

## Exact finite proof and sharp Cayley witnesses

To decide coverage of \([1,N]\), it suffices to enumerate \(2\le d\le\max(3,N+1)\). All \(d>N\) forbid no entry. Process the primes up through \(N\), branching over no residue or one of the \(p-1\) nonzero residues. Primes above \(N\) each cover at most one address, and any needed singleton can actually be covered by a fresh such prime. A small prime that covers at most one still-uncovered address can therefore be omitted in favor of this tail budget. The replay is an exact recursion, not a sampled search over prime lists. A cover at \(H-1\) and nonexistence at \(H\) suffice.

Here each triple is \((m,a,d)\); use \(n=H\) in the respective column. Direct substitution gives \(\gcd(1+ka,m)>1\) or \(d\mid k\) for every \(1\le k<n\), and neither for \(k=n\). The underlying graph and the lift are genuinely vertex-transitive Cayley digraphs: on \(\mathbb Z/(mn)\times\mathbb Z/(md)\), take steps \((1,0)\) and \((1+na,1)\). They generate the group, so the digraph is strongly connected. Project to the first cyclic coordinate and place a switch at each of the \(n\) residue classes. A switched orbit replaces **\(m\)** arcs, giving voltage \(m\) in \(\mathbb Z/(md)\), of exact order \(d\). Thus the drift for \(k\) switches is \(km\), zero precisely when \(d\mid k\). The original version's deck \(\mathbb Z/d\) did not realize all table entries; the abstract covering argument and the constants are unchanged. The large bounds thus cannot be removed merely by requiring vertex-transitivity in the constant-step model.

| \(r\) | \(H\), odd \(m\) | \(H\), unrestricted \(m\) | Unrestricted example | Odd-order example |
|---:|---:|---:|---|---|
| 1 | 3 | 3 | (5, 4, 2) | (5, 4, 2) |
| 2 | 5 | 6 | (14, 3, 4) | (77, 62, 2) |
| 3 | 9 | 10 | (66, 19, 3) | (429, 161, 2) |
| 4 | 11 | 18 | (2622, 2017, 4) | (12597, 12029, 2) |
| 5 | 19 | 22 | (124062, 10321, 3) | (70035, 9673, 2) |
| 6 | 23 | 38 | (370230, 216149, 4) | (3492615, 1235684, 2) |
| 7 | 33 | 46 | (30863490, 20637667, 4) | (22777755, 2679239, 2) |

## Replay

`cover` returns the selected nonzero residues and any leftover singleton addresses (labelled `large`). The code stops at the first impossible interval and verifies the table of upper bounds. The lower-bound rows above can be checked separately by the one-line gcd and mark test.

~~~js

function cover(N,r,d,oddOnly=false){
 const P=[];
 for(let p=2;p<=N;p++)if(!P.some(q=>p%q===0))P.push(p);
 const bit=j=>1n<<BigInt(j-1);
 const full=(1n<<BigInt(N))-1n;
 let target=full;for(let j=d;j<=N;j+=d)target&=~bit(j);
 const modes=P.filter(p=>!(oddOnly||d===2)||p!==2).map(p=>[p,Array.from({length:p-1},(_,a)=>{let b=0n;for(let j=a+1;j<=N;j+=p)b|=bit(j);return b;})]);
 const pc=b=>{let n=0;while(b){b&=b-1n;n++;}return n;};
 const memo=new Set();
 function df(i,t,b){
   const pop=pc(b);
   if(pop<=t)return Array.from({length:N},(_,i)=>i+1).filter(j=>b&bit(j)).map(j=>['large',j]);
   if(!t||i===modes.length)return null;
   if(pop>t*Math.ceil(N/modes[i][0]))return null;
   const key=i+':'+t+':'+b;if(memo.has(key))return null;
   const [p,ms]=modes[i];
   for(let a=1;a<p;a++)if(pc(b&ms[a-1])>=2){const z=df(i+1,t-1,b&~ms[a-1]);if(z)return [[p,a],...z];}
   const z=df(i+1,t,b);if(z)return z;
   memo.add(key);return null;
 }
 return df(0,r,target);
}
function exact(r,oddOnly){
 let last;
 for(let N=1;N<=64;N++){
  let witness=null;
  for(let d=2;d<=Math.max(3,N+1);d++){const w=cover(N,r,d,oddOnly);if(w){witness={N,d,w};break;}}
  if(!witness)return {bound:N,last};
  last=witness;
 }
 return {last};
}
const expected=[[1,1],[3,3],[6,5],[10,9],[18,11],[22,19],[38,23],[46,33]];
for(let r=0;r<expected.length;r++){
 const got=[exact(r,false),exact(r,true)];
 if(got.some((v,i)=>v.bound!==expected[r][i]))throw Error(JSON.stringify(got));
 console.log(r,JSON.stringify(got));
}
~~~

Cross-check of the corrected Cayley realizations (three numbers following (n) are (m,a,d)):

~~~js
const rows=[[3,5,4,2],[3,5,4,2],[6,14,3,4],[5,77,62,2],[10,66,19,3],[9,429,161,2],[18,2622,2017,4],[11,12597,12029,2],[22,124062,10321,3],[19,70035,9673,2],[38,370230,216149,4],[23,3492615,1235684,2],[46,30863490,20637667,4],[33,22777755,2679239,2]];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for (const [n,m,a,d] of rows) {
 const hits=Array.from({length:n},(_,i)=>i+1)
   .filter(k=>gcd(1+k*a,m)===1 && (k*m)%(m*d)!==0);
 if (hits.length!==1 || hits[0]!==n) throw Error(JSON.stringify([n,m,a,d,hits]));
}
~~~

## Archive transfer and next question

- The [March tournament path/cycle calculation](https://github.com/eliottcassidy2000/math/commit/ce9dc5be442b69bf8cbac35382aa2cd5ce8c0e70) uses an exact count on path or cycle coordinates. Its Jacobsthal *sequence* is not the Jacobsthal *function* here; testing the name match exposed a false shortcut. The useful transfer is to retain a marked path of sizes and solve the exact interval-cover problem rather than inheriting the recurrence.
- The [August two-address versus length-two resultant seam](https://github.com/eliottcassidy2000/math/commit/ca721956d08b9e475c32c35f30180537590b0390) distinguishes a total collision count from its addresses. Here it separates all small-prime multiple hits from the exact singleton budget for all unbounded primes.
- The [October inverse-order Paley tournament calculation](https://github.com/eliottcassidy2000/math/commit/b9f059b3a705c02e8a6fbeabea915837f41d33c0) suggested retaining inversion in each prime clock. The forbidden residue is \(-a^{-1}\), not zero, and inversion plus CRT recovers an actual Cayley step from a covering certificate.
- The [November arithmetic-graph paired-parent session](https://github.com/eliottcassidy2000/math/commit/ba5816cc830697ee9e4826655e17fc18fd63d4f8) distinguished joint events from their one-coordinate shadows. For the nonconstant marks, comparing two subsets with a shared \((k-1)\)-set is the joint test; marginal return tests alone would not force equal marks.

For heterogeneous exponents when the rotation order has radical \(2p\), see [Gauss's sharp six-versus-four theorem](gauss_lovasz_even_two_prime_exact_switch_radius_20261210.md): the distinction is an element of order four in the effective voltage group, not just an involution.

Next: find a graph-structural condition producing an array of commuting orbit switches in the first place, or handle heterogeneous exponents by tracking both count and weighted count rather than collapsing them to one clock.
