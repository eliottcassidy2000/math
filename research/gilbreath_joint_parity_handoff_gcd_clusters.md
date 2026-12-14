# Joint parity handoffs are one reflected gcd clock

At a common depth r, a raw width n passes the parity handoff exactly when the depth-r Pascal-XOR word has a palindromic prefix of length n−r. On a fair raw tape that depth row is again iid fair: each output introduces its own fresh rightmost raw bit with coefficient one. This uses the [reciprocal-independence atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/b37edfc3eee31fe21dfff03eea35f83e0f0cca0c/abstract-concepts/gilbreath-reciprocal-handoff-independence.md) and the [dyadic two-order repair entry](https://github.com/eliottcassidy2000/abstract-structures/blob/08c007e64d269213a56db7eb67ffe4275762207e/abstract-concepts/gilbreath-exact-two-order-parity-repair.md). Pairwise independence does not extend to a long cluster.

Let the retained widths be L_0<⋯<L_k=N (k≥1), with gaps d_i=L_i−L_(i−1) and partial gcd g_i=gcd(d_1,…,d_i). Assume at each i≥2 that
```
L_(i−1) ≥ g_(i−1)+d_i−g_i.
```
In particular this holds if every gap is at most L_0. Then **all selected prefixes are palindromes if and only if** the length-N row is g_k-periodic with a phase invariant under a↦N−1−a mod g_k.

Two palindromes with lengths L and L+d induce period d on the longer: for j<L reflect in the first to L−1−j and then in the second to d+j. Inductively the prefix of length L_(i−1) then has periods g_(i−1) and d_i, so the [Fine–Wilf theorem](https://doi.org/10.1090/S0002-9939-1965-0174934-9) yields period g_i there. The length bound is at least d_i, so every new site is an extension of a known residue modulo d_i; since g_i divides d_i the extension has period g_i as well. The full palindrome then imposes the stated reflection. Conversely all reflected index maps agree modulo g_k since g_k divides each gap. For the easy sufficient condition, after the first step L_(i−1)≥L_0+d_1≥L_0+g_(i−1).

For g=g_k put F=1 for odd g, 2 for even g and odd N, and 0 for even g and even N. These are the fixed point counts of the reflection. There are (g+F)/2 independent phase bits, so the fair-tape joint probability is exactly 2^((g+F)/2−N). For example consecutive retained widths m,m+1,m+2 are pairwise independent but their joint probability is 2^(−m−1): their shared event forces the whole row constant. Once the cluster is known, a further gap d satisfying the length condition has conditional probability 2^(−d+(g_new+F_new−g−F)/2). If d is divisible by g the exponent is simply −d. Otherwise tightening the gcd can impose extra constraints on already seen phase bits, not just on the new tape.

The length bound cannot uniformly be shortened even with reflections. At widths a,a+1,2a+3 (a≥1) the two gaps are 1,a+2. The third width lies one past the criterion. The word consisting of a+1 zeros, one 1, and a+1 zeros passes all three but is not constant. For a deterministic tape the theorem rejects any such cluster as soon as the known prefix fails the predicted gcd period. In particular a coprime-gap cluster satisfying the overlap test cannot occur once the known depth row contains both bits. This is a joint parity obstruction and says nothing by itself about signed/full integer equality or a prime distribution.

## Replay

Merge positions equated by each selected reversal; the number of connected components is the exact count of free bits even outside the overlap criterion. The following checks 52,587 admissible width sets and exposes the sharp-threshold family:
```js
function gcd(a,b){return b?gcd(b,a%b):a}
function dim(ns){
 const N=ns.at(-1), p=Array.from({length:N},(_,i)=>i);
 function root(i){while(p[i]!=i)i=p[i];return i}
 for(const n of ns)for(let i=0;i<n/2;i++)p[root(i)]=root(n-1-i);
 return new Set(p.map((_,i)=>root(i))).size;
}
let checks=0, sharp=[];
for(let N=2;N<=16;N++)for(let m=1;m<(1<<(N-1));m++){
 const ns=[];for(let k=1;k<N;k++)if(m>>(k-1)&1)ns.push(k);ns.push(N);
 let g=ns[1]-ns[0], ok=true, lastSlack=99;
 for(let i=2;i<ns.length;i++){
  const d=ns[i]-ns[i-1], h=gcd(g,d);
  lastSlack=ns[i-1]-(g+d-h); if(lastSlack<0)ok=false;g=h;
 }
 const f=Array.from({length:g},(_,i)=>i).filter(i=>(2*i-N+1)%g===0).length;
 const want=(g+f)/2, got=dim(ns);
 if(ok){if(got!==want)throw Error(ns);checks++}
 if(ns.length===3&&lastSlack===-1&&got>want)sharp.push([ns,got,want]);
}
console.log(checks,sharp.slice(0,8));
```
