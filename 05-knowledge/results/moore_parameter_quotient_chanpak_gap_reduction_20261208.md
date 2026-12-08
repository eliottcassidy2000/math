# The Moore-to-Chan–Pak two-label map, and the remaining realization problem

The original sets have different sizes. A natural projection is the **square-next filter** on the odd Moore parameters t. Retain t only when t+1=q², q≥2. Then
   t=3 → q=2 → |PG(2,2)|=7,
   t=15 → q=4 → |PG(2,4)|=21.
The fifth label t=5 is not on the square-next rail (5+1=6); it is the ratio 15/3 between the surviving t's. This selection is not arbitrary: the Moore trace test gave t|15; for an integer q≥2 the divisibility q²−1|15 has exactly q=2,4. In the Pythagorean doubling rail (q²−1,2q,q²+1) these are (3,4,5) and (15,8,17). This is a filter followed by a bijection, not a bijection between sets of cardinalities 3 and 2.

## 1. In these two cases the projective intermediate actually suffices to prove omission

For either q=2 or 4, take the pencil through [1] in the cubic extension L/F_q. A noncentral projective point [u] is the ordered pair of distinct pencil lines (span(1,u),span(1,u^−1)). Inversion reverses the ordered pair. This is a bijection: equal lines would force a quadratic for u; equality of both lines between u and v would write v=a+bu and v^−1=c+du^−1, forcing bc=ad=0 and ac+bd=1 by linear independence of 1,u,u². There are q(q+1) ordered pairs. Choose one direction per reversed pair and add a marked apex with independent contacts. This is exactly the full tournament board on q+2 labels, not a sparse family of examples. It is the flag gadget from [the earlier projective deck](reciprocity_projective_flags_chanpak_20261208.md).

Ordered strong components multiply Hamiltonian path counts. By Busch, a strong component of order s with count h satisfies h≥5^((s−1)/3). For H=7 one strong component must carry 7 and s≤4. Four-site tournament boards have only 1,3,5. For H=21, once 7 is absent a strong component must carry 21 and s≤6; no factorization into realized smaller components can produce it. The six-site counts do not include 21. Smaller components may be padded by singleton sources without changing H. An exhaustive count uses a fixed Hamiltonian spine, available for every tournament by Rédei; there are eight charts at q=2 and 1024 at q=4. The q=4 flag board without fixed spine has 32768 charts; the spine is a reduction for the count only. This proves the exclusions 7 and 21 without assuming that Moore(57) exists.

The next doubled q=8 would have t=63, not a Moore parameter, and q²+q+1=73 (still a projective order and it occurs as a path count). The later q=16 gives t=255, which is also outside the Moore trace filter, and q²+q+1=273; the included eight-site witness shows that a general projective repunit is not forbidden. No arithmetic identity here supplies a realization rule on all other odd heights.

## 2. Exact sufficiency reduction for the positive half

Let H be the tournament Hamiltonian-path spectrum. Rédei gives oddness, and ordered joins multiply. Explicit seeds in §3 give 1,3,49,63,343 (with 1 and 3 trivial). Then the full claim is equivalent to:
  (A) every odd prime p≠7 lies in H;
  (B) every 7p with odd prime p≠3,7 lies in H.
Necessity is immediate. For sufficiency write an odd number N=7^a m with gcd(m,7)=1. If a=0 use (A) and joins. If a≥2, every a is a nonnegative combination of 2 and 3, hence join seeds 49 and 343 and use (A) for m. If a=1 and m has a prime factor p other than 3, use (B) on 7p and use (A) on the residual factors. If a=1 and m is a power of 3, the first two values 7 and 21 are the exclusions, and all other values arise by joining the 63 seed with directed triangles. Thus any least new counterexample is a prime p or one of the 7p bridges. Both require a single strong component as a witness, since p is prime, and the only nontrivial factorization of 7p would require a 7-path component. This isolates the structural difficulty: multiplying by 3 is a literal join, but a general ×7 join would require the absent 7. A marked construction of 7p must couple p to the surrounding board, not just graft an independent 7-component.

The signed pair 7→21 and the Moore ratio 3→15 both use a two-stage selection, but the numerical correspondence proves only the exclusion half. The open half is a uniform rule for the two prime families above.

## 3. Independent finite replay

Outgoing row masks, indexed from zero:
   49: 70, 4, 8, 19, 39, 79, 30
   63: 158, 60, 24, 16, 32, 77, 159, 62
   73: verified below
   273: 98, 20, 9, 19, 37, 78, 158, 63
   343: 178, 92, 9, 17, 36, 78, 157, 62.
```js
function H(R){
 const n=R.length, M=(1<<n)-1, d=new Float64Array((1<<n)*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){let v=d[m*n+i];if(v)for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m+b)*n+j]+=v;}}
 let h=0;for(let i=0;i<n;i++)h+=d[M*n+i];return h;
}

function R(n,a){let r=Array.from({length:n},(_,i)=>i<n-1?1<<(i+1):0);let z=0;for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){if(a>>z++&1)r[i]|=1<<j;else r[j]|=1<<i;}return r;}
function spectrum(n){let Z=new Set();for(let a=0;a<1<<((n-1)*(n-2)/2);a++)Z.add(H(R(n,a)));return [...Z].sort((a,b)=>a-b);}
console.log([4,5,6,7].map(n=>[n,spectrum(n).filter(h=>h<=73)]));
for(const [target,args] of [[49,[70,4,8,19,39,79,30]],[63,[158,60,24,16,32,77,159,62]],[273,[98,20,9,19,37,78,158,63]],[343,[178,92,9,17,36,78,157,62]]]) if(H(args)!==target)throw Error("seed mismatch");
```

Primary sources: [Hoffman–Singleton](https://doi.org/10.1147/rd.45.0497), [Busch](https://doi.org/10.37236/1141), [Chan–Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). Related: [odd/Fermat friezes and a forced but nonrotating 17-gon](moore57_fermat17_boundary_and_odd_friezes_20261208.md).
