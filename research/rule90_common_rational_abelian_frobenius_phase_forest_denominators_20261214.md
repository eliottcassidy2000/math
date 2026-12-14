# A phase forest classifies common rational Frobenius operators on all finite abelian clocks

[Shannon’s common-rational comparison](https://github.com/eliottcassidy2000/math/blob/c1667d0bafa67d61fa07894d54c25e24958ab699/research/rule90_binary_clock_terminal_precision_ramified_trace_20261214.md) separates cyclic clocks from the four-slot Klein clock and counts phases on elementary abelian clocks. Here is the full finite abelian classification, with the **exact possible denominators**. It concerns one common rational operator, not independently chosen p-adic stencils.

Let G be a nontrivial finite abelian group of exponent E, with Sylow factors G_p of orders p^N_p. For a prime p let c_p be the number of nontrivial cyclic subgroups of the dual of G_p. Let σ_p send each group element to its p-th power, extended rational-linearly to Q[G]. Consider the simultaneous equations σ_p(U)=U^p for primes dividing E. For augmentation one:
```
number of solutions = ∏_(p|E) p^c_p,
possible least common coefficient denominators = all divisors of
                  ∏_(p: G_p noncyclic) p^(N_p−1).
```
Every one of these augmentation-one operators in fact satisfies the tests at the primes not dividing E as well. A zero-augmentation operator is zero. The only other possibility is a minus sign times an augmentation-one solution when E is odd.

## 1. Parent relation on the phase data

Compose the tested power maps to get σ_E(U)=U^E. The augmentation is 0, 1, or −1 (the last only when all tested primes are odd). If the augmentation is zero, U^E=0 in a reduced rational algebra, so U=0. Normalize the nonzero case to augmentation one.

By [rational group-algebra Fourier decomposition](https://arxiv.org/pdf/1306.5306), write the character evaluation as exp(2πi f(χ)) with f in Q/Z. Raising χ to its order, which only uses tested primes, shows that the phase has order dividing the character order. Rationality imposes f(kχ)=kf(χ) for k coprime to E, by cyclotomic Galois equivariance. The tested equations themselves impose that identity for primes dividing E, hence for every positive integer k by multiplication. Conversely any such phase function yields a rational Fourier vector satisfying all tests; the homogeneity under units gives the equivariance necessary for its coefficients to descend to Q.

Write χ=Σχ_p. Multiplication by the Chinese-remainder projector to the p-primary part isolates each χ_p and the matching p-primary phase. This shows f(χ)=Σ f(χ_p), with the choices independent across primes. In a p-group, give each nontrivial cyclic character subgroup C of order p^r a generator χ_C. On the line of generators the phase is b_C/p^r, with b_C mod p^r. Its unique parent is pC. Choose generators compatibly so pχ_C is the chosen parent generator (possible recursively). Then the only constraint is b_C≡b_(pC) mod p^(r−1). Each vertex has exactly p choices independently after its parent, with the trivial vertex fixed. This proves the count. For cyclic G_p it reduces to one path, giving exactly |G_p| choices; all are literal shifts, since the shifts already supply that many.

## 2. Sharp integral loss on a noncyclic p-group

For |G|=p^N, use the unnormalized inverse Fourier coefficient at g. The trivial character contributes 1, and each cyclic subgroup C of order p^r contributes the sum over its generators, with phase minus character evaluation at g. The resulting Ramanujan sum is one of
```
p^r−p^(r−1),     −p^(r−1),     0
```
according as the phase difference has numerator divisible by p^r, by p^(r−1) only, or by neither. This follows by subtracting the geometric sum over exponents divisible by p from the full geometric sum.

All order ≥p² terms vanish mod p. The order-p terms are all −1 mod p; there are (p^d−1)/(p−1)≡1 mod p of them, where d=dim_Fp G^*[p]. Thus the coefficient numerator is divisible by p, and the denominator divides p^(N−1).

For sharpness assume d≥2. At mod p² only orders p and p² matter. For an order-p subgroup with chosen generator α, there are either zero order-p² children or p^(d−1): solve pχ=α, giving either no solutions or p^d, and divide by the p solutions inside each child. The contribution of each child mod p² is −p if the parent phase agrees at g and zero otherwise; the choice of the child's extra digit does not change this test. Since every nonzero child count is divisible by p, all order-p² contributions together vanish mod p². If there are L order-p subgroups and A_g agree at g, the numerator is therefore exactly
```
1 − L + p A_g  (mod p²).
```
At g=0 the choices at order p permit both A_g=0 and A_g=1, so at least one produces valuation exactly one. Its coefficient requires denominator p^(N−1).

For any 1≤j≤N−1, start with an elementary subgroup of order p² in G itself and extend it to a subgroup of order p^(j+1). Such extensions exist by taking a subgroup of order p in the successive nontrivial abelian p-group quotients. It is still noncyclic. The sharp construction inside it, embedded literally in Q[G], has denominator p^j. Denominator one is supplied by a shift. Finally the independent phase functions give a tensor factorization in Q[G]=⊗Q[G_p]. When looking at denominator at p, the other factors are p-integral and each has some p-unit coefficient (their augmentations are one). So multiplication combines all the allowable prime-power denominator choices independently, proving the spectrum.

## Exact small cases and scope

The normalized counts and largest denominators are: C₈ (8,1), C₄×C₂ (32,4), C₄×C₄ (512,8), C₂³ (128,4), C₃² (81,3). The three binary lines on the Klein carrier are the first branching; the seven Fano lines on C₂³ give seven independent phase bits, **not** seven interchangeable labels for an ordinary tournament Hamilton count.

Three atlas transfers guide the separation: [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) keeps the denominator beyond equal character orders; [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) isolates the exact Fourier numerator rather than just the rational vector; [ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) keeps the independent sector phase from silently becoming one global integral shift. This is finite clock comparison, not a construction of an absolute shtuka or a proof of Gilbreath.

### Replay

Return rows (p, group cyclic orders, nontrivial cyclic subgroup count, solution count, maximum denominator exponent).
```js
function run(p,mods){
 const D=Math.max(...mods), G=[[]];for(const M of mods){const old=G.slice();G.length=0;for(const x of old)for(let i=0;i<M;i++)G.push(x.concat(i));}
 const mul=(g,j)=>g.map((v,i)=>v*j%mods[i]),key=x=>x.join(),v=(n,d)=>{let a=0;while(n&&n%d===0){n/=d;a++;}return a;};
 const kept=new Map();for(const g of G){
   let k=1;while(mul(g,k).some(Boolean))k*=p;
   if(k===1)continue;
   if([...Array(k).keys()].some(j=>j%p&&kept.has(key(mul(g,j)))))continue;
   kept.set(key(g),{g,k});
 }
 const nodes=[...kept.values()].sort((a,b)=>a.k-b.k);
 let count=0,den=0;
 const phases=new Map();
 function rec(i){
   if(i===nodes.length){count++;
     for(const y of G){let num=1;
       for(const {g,k} of nodes){const x=g.reduce((s,a,j)=>s+a*y[j]*(D/mods[j]),0)/(D/k);
         if(!Number.isInteger(x))throw Error("pairing");
         const t=phases.get(key(g))-x;num+=t%k===0?k-k/p:t%(k/p)===0?-k/p:0;
       }
       if(num)den=Math.max(den,v(G.length,p)-v(num,p));
     } return;
   }
   const {g,k}=nodes[i],a=k/p;const b=k===p?0:phases.get(key(mul(g,p)));
   if(b===undefined)throw Error("parent");
   for(let j=0;j<p;j++)for(let t=1;t<k;t++)if(t%p) {
      const R=b+j*a;phases.set(key(mul(g,t)),t*R%k);
      if(t===k-1)rec(i+1);
   }
 }
 rec(0);return [p,mods,nodes.length,count,den];
}
console.log([[2,[8]],[2,[4,2]],[2,[4,4]],[2,[2,2,2]],[3,[3,3]]].map(([p,G])=>run(p,G)));
```
