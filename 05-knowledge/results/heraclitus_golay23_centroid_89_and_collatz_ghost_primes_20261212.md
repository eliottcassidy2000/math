# A 23-cell Golay companion: 89 syndromes per center and the third modular ghost

Dec. 12, 2026. Extends [Shannon's two rational synchronization primes and guarded ghost transition](shannon_full_collatz_guarded_cycles_and_two_golay_collision_primes_20261212.md), and the [marked ternary Golay cover](heraclitus_collatz_golden_cover_golay_pythagorean_marks_20261212.md). This is a finite coding/branch comparison, not a Collatz convergence proof or a transfer to prime-gap dynamics.

## The 23-cell affine quotient

Take a primitive 23rd root ζ in F_(2^11), using the polynomial X^11+X^9+X^7+X^6+X^5+X+1 below. The replay verifies the 23rd-root relation; since ord_23(2)=11, this degree-eleven polynomial is irreducible. For every binary error of support size at most three send A⊆F_23 to S(A)=Σ_(a∈A) ζ^a. The replay verifies that all 2048 syndromes are distinct. Thus these errors give the usual perfect binary Golay decoder in one convenient cyclic presentation. The code has minimum distance seven: no two distinct errors of weight≤3 collide, and the displayed generator has weight seven.

Under the group G_23=F_23⋊QR_23 of order 253, translation is multiplication by ζ on the syndrome and the dilation by 2 is squaring. Indeed 2 generates the nonzero squares mod 23. For every nonempty decoded A, take the centroid
```
 c(A) = (Σ a)/|A| mod 23.
```
It is a G_23-equivariant label. Each of the 23 fibers contains exactly **89** syndromes, decomposed as 1 singleton, 11 two-errors and 77 three-errors. The zero syndrome has no such label. Translation is transitive on the fibers, so their equality follows without computation; the three counts are binom(23,k)/23 for k=1,2,3. Thus the Fibonacci number 89 appears here as **2047/23**, with no implied connection to the prior 55|34 wing split.

Every two- and three-error support has trivial stabilizer in G_23: the stabilizer injects into the permutation group of its support, since an affine map fixing two distinct points individually is the identity, and 253 is coprime to both 2! and 3!. There is one orbit of pairs and seven orbits of triples; equivalently, the center-zero triples have seven free orbits of 11 under square dilation. The oriented Paley(23) triangle distinguishes two of these orbits as cyclic and the other five as transitive. This also follows from regularity: the count of directed cyclic triples is binom(23,3)−23·binom(11,2)=506=2·253, since each transitive triple has a unique source. The replay gives representative triples (1,2,20) and (1,7,15) for the cyclic orbits.

## The 31 ghost is not a third rational synchronization prime

In Shannon's unaccelerated guarded model, branch coincidence occurs only at a=−2/5, and the two-step mixed-branch excursion rejoins at b=−1/10, both with previous bit zero. For a prime p≥7 the diagonal return words of length ≤3 from b to a must end in E (halving), and O means 3x+1; neighboring O's are forbidden. List the difference between the output from b and a over Q:
```
word     empty   E     EE     OE     EEE    EOE    OEE
diff     3/10   7/20  15/40  15/20  31/80  33/40  23/40
```
Consequently among primes p≥7 the only modular ghost at period at most four is p=7 (first period three); new ghosts at period five occur exactly at 11, 23 and **31**. Here ghost means a pair of distinct guarded trajectories on the same residue track. The third length-five ghost comes from EEE: the branch pair is the all-even five-word and a one-odd five-word. Mod 31 the all-even slope 2^(−5) equals 1, so an entire nonzero modular cycle is allowed even though its rational fixed point is just zero. In fact the positive rational 1/13 track reduces to that all-even cycle modulo 31, while it does not align phasewise with the negative rational track there. Thus 31 is a genuine *modular* alias, not a third prime in the rational two-track synchronization classification. This distinction is exactly why the guarded branch read must retain its return denominator.

## Replay

```js
const P=11, g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const p=[1];for(let i=1;i<=23;i++){let v=p[i-1]<<1;if(v>>11)v^=g;p.push(v);}
if(p[23]!==1||new Set(p.slice(0,23)).size!==23)throw Error("order");
const mod=x=>(x%23+23)%23,qr=new Set(Array.from({length:11},(_,i)=>mod((i+1)**2))),cent=Array.from({length:23},()=>[0,0,0,0]);
const err=new Set([0]),T0=[];
for(let i=0;i<23;i++){
 err.add(p[i]);cent[i][1]++;
 for(let j=i+1;j<23;j++){
  err.add(p[i]^p[j]);cent[mod(12*(i+j))][2]++;
  for(let k=j+1;k<23;k++){
   err.add(p[i]^p[j]^p[k]);const c=mod(8*(i+j+k));cent[c][3]++;if(!c)T0.push([i,j,k]);
  }
 }
}
if(err.size!==2048||cent.some(r=>r.slice(1).join()!=="1,11,77"))throw Error('syndrome');
const reps=new Map(),cycle=([a,b,c])=>{const d=qr.has(mod(b-a)),e=qr.has(mod(c-b)),f=qr.has(mod(a-c));return d===e&&e===f;};
for(const t of T0){
 const id=[...qr].map(v=>t.map(x=>mod(v*x)).sort((a,b)=>a-b).map(x=>String(x).padStart(2,'0')).join('-')).sort()[0];
 reps.set(id,cycle(t));
}
if(reps.size!==7||[...reps.values()].filter(Boolean).length!==2)throw Error('orbits');
for(const p of [7,11,23,31]){const u=((p+1)/2),rho=Array.from({length:p},(_,i)=>i).find(i=>(5*i+2)%p===0),end=rho*u*u%p;
 let R=new Map([[2*end,1]]),c=[];for(let i=0;i<=3;i++){c.push(R.get(2*rho)||0);const N=new Map();for(const [k,v] of R){const x=k>>1,b=k&1;for(const y of [2*(x*u%p),...(!b?[2*((3*x+1)%p)+1]:[])])N.set(y,(N.get(y)||0)+v);}R=N;}console.log(p,rho,end,c);
}
console.log(err.size,cent[0],[...reps.entries()]);
```
