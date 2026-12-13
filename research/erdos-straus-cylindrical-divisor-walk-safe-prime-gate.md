# A cylindrical divisor-walk gate for Erdős–Straus

The [Erdős–Straus conjecture](https://arxiv.org/pdf/2210.04496) asks for three positive unit fractions summing to 4/n. This gives an exact finite graph for a first-denominator slice, a sharp residue-multiplicity gate in that graph, and a full classification for residual numerator 7. It is not a proof that the slices cover all primes. Compare the complete parametrizations in [Elsholtz and Tao](https://arxiv.org/abs/1107.1010) and the [archived small-residual calculation](https://github.com/eliottcassidy2000/math/blob/5aa765325308b3c7d286f775df12cdcf21f9f6ec/07-reflections/base42-erdos-straus.md).

## Divisor lattice projected onto a cylinder

For gcd(k,N)=1 the equation k/N=1/y+1/z is equivalent to
```text
(ky−N)(kz−N)=N².
```
Thus it suffices and is necessary that some positive d|N² satisfy d≡−N mod k. The complementary divisor then has the same residue; y=(N+d)/k and z=(N+N²/d)/k are positive integers. Factor N=∏ℓ_j^e_j. In centered exponent coordinates d=N∏ℓ_j^t_j with −e_j≤t_j≤e_j, the target simplifies to ∏ℓ_j^t_j=−1 mod k.

Let k=2L+1 be prime with L an odd prime, fix a primitive root mod k, and resolve a discrete log into C₂×C_L (parity and residue mod L). Each occurrence of a prime factor of N contributes one independent step from `{−v,0,+v}` in this cylinder. The start is (0,0); the target is (1,0), the log of −1. Equivalently take the finite layered Cayley graph of these three transitions, or project the centered integer exponent box into the cylinder. A path to the target gives an explicit divisor and hence the two remaining denominators.

## Sharp gate from the multiplicities of direction types

A factor of order two mod k reaches the target by itself. Otherwise ignore the factors of order one, and set:
- U = the number of factors of order 2L, with multiplicity (their steps change parity);
- V = the number of factors of order L, with multiplicity (their steps preserve parity).

If U=0 the target is unreachable. If U>0 let u be the largest odd integer at most U. Then **u+2V≥L guarantees a path**, regardless of the actual prime residues of those types. This threshold is sharp using only U and V.

To prove it, select exactly u of the parity-changing factors, taking either sign for each (and zero for the rest). In the second coordinate this gives u two-element sets with distinct entries. For each parity-preserving factor take any of its three steps, giving V three-element sets with distinct entries (L≥3). The Cauchy–Davenport sumset bound makes the resulting subset of C_L have at least min(L,1+u+2V) elements, and every point is in parity layer one. The displayed threshold is equivalent here to u+2V≥L−1 because u+2V is odd and L is odd. For sharpness use log direction 1 for all the parity-changing factors and 2 for all nonzero parity-preserving factors. Every lift to an odd integer exponent then lies between −u−2V and u+2V; if u+2V<L it cannot reach L mod 2L. These residue data are realizable by prime factors in the corresponding invertible progressions, by Dirichlet. This is a universal gate for the residual **fraction**, not a necessary criterion for mixed direction sets or a claim that this pattern occurs in every prime-pivot slice.

## Exact residual 7 and a prime-pivot test

When k=7 and L=3 the criterion is exact for every coprime N. The only order-six directions have logs ±1 in C₆, so the sharpness proof applies to **every** failing-count pattern, not just one patterned choice. Explicitly, 7/N splits if and only if:
- some factor is 6 mod 7; or
- at least one factor is 3 or 5 mod 7 and there is a factor 2 or 4 mod 7, or at least three factors (with multiplicity) in {3,5}.

For a prime p≡1 mod 4 take x=(p+7)/4 and N=px, so the remainder 4/p−1/x is 7/N. If p≡3 mod 7 then x≡6 mod 7. The unsplittable case with p's own log +1 would allow only log directions ±1 and 0 and at most one more nonzero factor; those cannot multiply to x's log 3. Thus this pivot always works for p≡3 mod 7, and also for p≡6 mod 7 (p itself has order two). If p≡5 mod 7 and p≡1 mod 4, the pivot fails exactly when x has a single factor congruent to 3 mod 7 and every other prime factor is 1 mod 7. For p≡1 mod 24, the earlier k=3 slice is available but not guaranteed; the residue-7 chart is a separate exact way to test the next slice. Failure of both slices does not obstruct other first denominators.

For the example p=73 of the hard residue class, x=20 and N=1460. In the cylinder, the negative direction of the factor 2 and positive direction of the factor 5 add to the target. One direct divisor is d=N·(5/2)=3650 with complement 584. This gives (x,y,z)=(20,730,292), with no appeal to a general conjecture.

The finite sumset growth is the geometric forcing step. What remains open is to find, for each hard prime p, a feasible first denominator whose factor directions force or happen to reach the target. The theorem neither assumes that primes are random on the cylinder nor makes that covering inference.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(x,m)=>(x%m+m)%m;
function factors(n){let a=[];for(let p=2;p*p<=n;p++)while(n%p===0){a.push(p);n/=p;}if(n>1)a.push(n);return a;}
function orbit(g,k){const A=[];let x=1;for(let i=0;i<k-1;i++){A.push(x);x=x*g%k;}assert(new Set(A).size===k-1,"primitive");return A;}
function reach(A,k){
 let S=new Set([0]);for(const a of A)S=new Set([...S].flatMap(t=>[t,mod(t-a,k-1),mod(t+a,k-1)]));
 return S.has((k-1)/2);
}
function literal(N,k){
 const Q=N*N, want=mod(-N,k);
 for(let d=1;d*d<=Q;d++)if(Q%d===0&&(d%k===want||(Q/d)%k===want))return true;
 return false;
}
let checks=0;
for(const [k,g] of [[7,3],[11,2],[23,5],[47,5]]){
 const A=orbit(g,k),ell=(k-1)/2;
 for(let N=1;N<=1200;N++)if(N%k!==0){
   const L=factors(N).map(q=>A.indexOf(q%k)),U=L.filter(x=>x%2&&x!==ell).length,V=L.filter(x=>x&&x%2===0).length;
   const y=reach(L,k);
   if(N<=300||k===7)assert(y===literal(N,k),"independent divisor hyperbola");
   if(L.includes(ell)||U>0&&(U-(1-U%2))+2*V>=ell)assert(y,"safe-residual theorem");
   if(k===7)assert(y===(L.includes(3)||U>0&&(U>=3||V>0)),"exact residual seven");
   checks++;
 }
 for(let U=1;U<=8;U++)for(let V=0;V<=8;V++){
   const m=U-(1-U%2)+2*V;
   assert(reach([...Array(U).fill(1),...Array(V).fill(2)],k)===(m>=ell),"sharp multiplicity pattern");
 }
}
const cases=[];
for(let p=5;p<=6000;p+=4)if(p!==7&&factors(p).length===1){
 const N=p*(p+7)/4,y=reach(factors(N).map(q=>orbit(3,7).indexOf(q%7)),7);
 if([3,6].includes(p%7))assert(y,"uniform residue class");
 if(p%7===5){const x=(p+7)/4,L=factors(x),fail=L.filter(q=>q%7!==1);
  assert(y!== (fail.length===1&&fail[0]%7===3),"exact p class five");
 }
 if(p%24===1&&p%7===5&&!cases.some(a=>a[1]===y))cases.push([p,y]);
}
console.log({checks,hardExamples:cases});
const [x,y,z,p]=[20n,730n,292n,73n];
assert(4n*x*y*z===p*(x*y+x*z+y*z),'explicit 73 identity');
```
