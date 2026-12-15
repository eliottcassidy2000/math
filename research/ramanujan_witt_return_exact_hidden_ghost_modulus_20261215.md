# Exact hidden-ghost modulus for signed Witt return banks

This extends the [prime-square hidden-index construction](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) from an obstruction example to a sharp, index-specific observation law for arbitrary finite return multipliers. It is an integral signed-necklace calculation, not a construction of an absolute shtuka.

## Finite theorem

Write an integer signed necklace as coefficients on cycle symbols C_d, with ghost G(n)=sum_{d|n} d c_d. Ghosts are injective, multiply pointwise, and satisfy G(n) ≡ G(n/p) mod p^v_p(n) for p|n. Conversely those congruences suffice: in the Möbius sum for n c_n, pair divisor indices that differ by one p, and every pair is divisible by p^v_p(n). Compare the more general ghost-image lemma and Frobenius definition in [Hesselholt's Witt notes](https://math.uchicago.edu/~drinfeld/Seminar-2019/Witt_vectors/Hesselholt%20on%20Witt%20vectors.pdf). The return F_a reads G(an) at every n.

Take a finite bank A of positive multipliers and suppose its reports have at least one integral signed lift. If any a in A divides n, then G(n) is already observed exactly. Otherwise put
```
P(n) = {p prime : for some a in A, a/gcd(a,n) is a positive power of p},
M(n) = product over p in P(n) of p^(v_p(n)+1).
```
**The possible values of G(n) are exactly one full residue class modulo M(n).** This is a marginal statement at the named index, not simultaneous independent variation across missing indices. Empty product means there is no restriction at that index.

*Necessity.* For every forced p, one observed descendant n p^k lies on the p-chain out of n. Every congruence on that chain is at least mod p^(v_p(n)+1). Hence differences of lifts are divisible by M(n).

*Sharpness.* For each chart a, choose any prime p for which v_p(a)>v_p(n). Put k=p^(v_p(n)+1). The factor k C_1 − C_k has ghost k on indices not divisible by k and zero elsewhere. Take the product over distinct chosen primes. Each chart is killed by its chosen factor, and the ghost at n of this kernel element is the product of the chosen k's. For a given p, every such product must use p if some chart has only that choice; otherwise choose a different prime for each chart. Thus the gcd over all products is exactly M(n). A finite integer Bézout combination gives a signed kernel element with ghost M(n); adding multiples of it to a lift proves the claim.

Example: at n=6 and A={8,9,35}, only 2 and 3 are forced, so the exact ambiguity is mod 36. The chart 35 is visible far away but imposes no additional precision at 6. For an a-prime-power chart with exponent exceeding the exponent in n, one digit above v_p(n) is forced, not the full return exponent.

## All primes: an exact height test

Suppose there is a return p^e(p) for every prime p, with e(p)≥1, and all finite subfamilies have integral signed lifts. At any invisible n the p-chart prescribes one residue modulo p^(v_p(n)+1). The full bank has an integral lift **iff** for every invisible n these residues have an integer representative, equivalently, iff the least absolute CRT representative at that n stays bounded uniformly over finite prime sets. The bound may depend on n. Necessity is immediate. For the equivalence, bounded CRT solutions give a finite set of candidate integers; finite intersection yields a common one. Uniqueness follows from the infinitely many prime factors available for the CRT product.

For sufficiency use the individual representatives at invisible n and the agreed reports at visible n. For the edge from n/p to n, use a finite lift including the p-chart and any charts witnessing visibility of either endpoint. At invisible endpoints the prescribed precision is at least p^v_p(n), including at n/p where the exponent is exactly v_p(n). At visible endpoints the values are fixed. This certifies every ghost congruence of the constructed integer sequence, hence a single global integer lift. In particular with e(p)=2, it is precisely the squarefree indices that need individual height audits; a bound at index 1 does not replace those audits.

## Structural dictionary and proof boundary

In the [October modular tiling wedge](https://github.com/eliottcassidy2000/math/blob/ef1a7a2c8c22b34715b4223cd6557103ca95cae8/05-knowledge/results/tiling_modular_atoms_20261003.md), sign and axis labels determine which fibers get folded; omitting them changes recovery. The later [sum/product wedge](https://github.com/eliottcassidy2000/absolute-shtuka/blob/713e377981cb9a7e668679a21151cde708c1bee8/notes/sum-product-wedge-crt-frieze-and-binary-form-pivots.md) loses the relative swap of CRT components for unit-gap pairs. The exact comparison is that the read must be fixed before deciding which CRT marks are needed. The fibers are different: Boolean CRT rail choices there, an affine integer lattice at one ghost here. The older [weighted cycle-skew decoder](https://github.com/eliottcassidy2000/math/blob/ba5c9e8f4754f4829372d8a0d681e855e9b94fe5/05-knowledge/results/gauss_necklace_polynomial_weight_skew_reader_20261211.md) uses the same final bounded-height CRT principle but obtains its modulus from marked graph periods, not ghost congruences.

To apply this to [Project 11 / absolute shtuka](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka), first prove that the actual released readouts carry a specific ghost coordinate in a common integral model, then bound its CRT representatives subject to the original degree and height constraints. No identification of a Roth/Lean coordinate with a signed-necklace ghost or with a geometric descent datum is assumed.

## Exact finite replay

The following standalone JavaScript multiplies signed cycle symbols using C_i C_j = gcd(i,j) C_lcm(i,j). It verifies chart cancellation directly under F_a(C_i)=gcd(a,i) C_(i/gcd(a,i)), and computes the gcd of attainable ghost shifts independently of ghost extrapolation. It checked 28,094 invisible (n, bank) cases and 52,950 choice witnesses.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const vals=n=>{let o=[];for(let p=2;p<=n;p++){if(n%p)continue;let k=1;while(n%p===0){n/=p;k*=p}o.push([p,k]);}return o};
const lcm=(a,b)=>a/gcd(a,b)*b;
function mul(A,B){let C=new Map();for(const [i,x] of A)for(const [j,y] of B){let k=lcm(i,j); C.set(k,(C.get(k)||0)+gcd(i,j)*x*y)}return C}
function zeroReturn(A,a){let B=new Map();for(const [i,x] of A){let d=gcd(i,a),j=i/d;B.set(j,(B.get(j)||0)+d*x)}return [...B.values()].every(x=>x===0)}
let cases=0,witnesses=0;
for(let n=1;n<=30;n++)for(let a=2;a<=20;a++)for(let b=a;b<=20;b++)for(let c=b;c<=20;c++){
 let S=[a,b,c], L=S.map(a=>vals(a).filter(([p,k])=>n%k).map(([p])=>{let k=p;while(!(n%k))k*=p;return k}));
 if(L.some(x=>!x.length))continue;
 const M=[...new Set(L.filter(x=>x.length===1).flat())].reduce((x,y)=>x*y,1);
 let g=0;
 for(const x of L[0])for(const y of L[1])for(const z of L[2]){
  let A=new Map([[1,1]]);
  for(const k of new Set([x,y,z]))A=mul(A,new Map([[1,k],[k,-1]]));
  if(!S.every(s=>zeroReturn(A,s)))throw Error("return");
  const h=[...A].reduce((s,[k,v])=>s+(n%k===0?k*v:0),0);
  g=gcd(g,h); witnesses++;
 }
 if(g!==M)throw Error("gcd");cases++;
}
console.log({cases,witnesses});
```
