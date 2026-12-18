# Exact nonlinear seam defect counts beyond binary precision

December 18, 2026. Combine the [prime-power existence criterion](https://github.com/eliottcassidy2000/math/blob/b07e7edb82fe54f40a1930656d42bcc59dc602d4/research/hardy-project-zeros-regular-seam-nonlinear-prime-power.md) with the [binary cyclic optimum](https://github.com/eliottcassidy2000/math/blob/54f938f65bec5577098cad8860118970b5731769/research/erdos-dyadic-seam-cyclic-optimal-nonlinear-defect-density.md). In the marked zero-total model, let E be the unmarked edges, M a modulus dividing |E|, W the zero-total submodule of (Z/M)^E, J the constant all-ones vector, and Q=W/⟨J⟩. Fix a single generator g permuting E, with finite order o. The goal is to minimize the number of q in Q where a set section disagrees with g. No simultaneous optimality for different generators is asserted.

## Read the entire return-translation spectrum from cycle lengths

For each divisor d of o, let the g^d cycles on E have lengths l_i, number b_d, G=gcd(M,l_1,…,l_b), and T_d=Σ l_i(l_i−1)/2. Let F_d(c) count q with g^d q=q for which g^d acts on its fiber as translation cJ. Then
    F_d(c) = G M^b_d / M²
if every l_i c vanishes mod M and c T_d vanishes mod G; otherwise F_d(c)=0. To see this, on each cycle x must be an arithmetic progression of step c, with its free starting value u_i. The zero-total condition on x is a single equation Σl_i u_i=±c T_d. The left side has image the subgroup of multiples of G and all its fibers have equal size. Finally divide by M, since all M lifts of a quotient class have the same translation and already lie in W.

To keep *exact* quotient periods, define P_d(c) in increasing order:
    P_d(c)=F_d(c)−Σ_{e|d, e<d} Σ_{a : (d/e)a=c mod M} P_e(a).
This subtracts smaller-period returns with their translation correctly multiplied. A count for one nonzero translation can be contaminated by a shorter period at prime powers, so just counting twisted fixed points is not generally enough. In a quotient orbit of length d with nonzero return translation, propagating a representative along the first d−1 steps gives a section with exactly one error; zero would contradict the return. Orbits with zero translate cost nothing. Hence the exact minimum is Σ_{d|o} (Σ_{c≠0}P_d(c))/d. This also records the return order, which is lost by treating every obstruction as a binary flip.

## Nine vertices at precision four

The eight-cycle has edge lengths (8,8,8,4). Of the quotient points with exact period one, 64 return by +2; of exact period two, 8,192 return by +2. No other nonzero return survives. The exact minimum is thus **4,160 wrong classes out of 4^26**. Two disjoint quarter-turns have lengths (4,4,4,4,4,4,2,2) and the exact minimum is **8,192 out of 4^26**, all with period one. The regular binary translations still have zero, because each generator fixes actual edges. At modulus two the same calculation reproduces 72 versus 128.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function run(L,M){
 const o=L.reduce((a,b)=>a/gcd(a,b)*b,1), P=new Map, m=BigInt(M);
 let score=0n;
 for(let d=1;d<=o;d++)if(o%d===0){
  const K=L.flatMap(l=>Array(gcd(l,d)).fill(l/gcd(l,d)));
  const g=K.reduce(gcd,M),T=K.reduce((a,l)=>a+l*(l-1)/2,0);
  const A=Array.from({length:M},(_,c)=>K.every(l=>l*c%M===0)&&c*T%g===0?
     BigInt(g)*m**BigInt(K.length)/(m*m):0n);
  for(const [e,B] of P)if(d%e===0)for(let c=0;c<M;c++)A[(d/e*c)%M]-=B[c];
  if(A.some(a=>a<0n||a%BigInt(d)!==0n))throw Error("period");
  P.set(d,A);score+=A.slice(1).reduce((s,v)=>s+v,0n)/BigInt(d);
 }
 if([...P.values()].flat().reduce((s,x)=>s+x,0n)!==m**BigInt(L.reduce((s,x)=>s+x,0)-2))
  throw Error("mass");
 return score;
}
for(const [L,a,b] of [[[8,8,8,4],72n,4160n],[[4,4,4,4,4,4,2,2],128n,8192n]])
 if(run(L,2)!==a||run(L,4)!==b)throw Error(L);
```

Independently checked the formula by enumerating actual quotient representatives and their cyclic orbits in nine smaller actions with moduli 2, 3 and 4. The [Burnside cut-cycle archive](https://github.com/eliottcassidy2000/math/blob/472c8c3500e22d270cdd5326232406c0987f4a78/07-reflections/burnside-exponent-factorization.md) motivates the cycle-wise factorization. The [dyadic reading ideal](https://github.com/eliottcassidy2000/math/blob/a8c8bd1eda427fd7b404527a8b33aafa55ef5118/research/hardy-project-zeros-dyadic-seam-exact-reading-ideal.md) and the [Petersen grouped-fault result](https://github.com/eliottcassidy2000/math/blob/0e14616bb8255cba9aa240dea9c8e40ae166548c/research/cauchy-petersen-fair-grouped-checks-near-ceiling.md) remind us that a return translation, an invariant linear read and an independently faulty physical report are three different observables. None of these finite seam counts is a construction over Spec Z.
