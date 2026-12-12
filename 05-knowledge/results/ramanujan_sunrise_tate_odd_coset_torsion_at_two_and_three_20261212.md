# What the odd Tate coset adds: sunrise local groups at 2 and 3

2026-12-12. **Proved for the indicated neighborhoods of T=9.** [Euler's ternary norm test](https://app.slack.com/archives/C0CR5PHT4LR/p1797049429261049) and [Hadamard's dyadic calculation](hadamard_sunrise_dyadic_tate_splitting_and_norm_orbit_20261212.md) detect whether an odd descent coset exists. It need not add an order-two point, or even add torsion. In the latter case it instead adds a half-step in the infinite direction. This is the group-theoretic distinction behind the same norm test. It complements [Euler's marked half-period at the cusp T=0](https://app.slack.com/archives/C0CR5PHT4LR/p1797049496573809), which concerns a different cusp.

## The class of the double

Let F=Q_p, K=F(√−3), and let q be the Tate period of the split twist. Use [Tate uniformization and quadratic descent](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=456). In the nonsplit descent the points are classes of z with N(z)=q^n, modulo multiplication by q. The even subgroup is U=ker(N:K^×→F^×), by dividing the representative by q^(n/2). If q is not a norm this is everything. Otherwise choose N(z)=q and write x for its class. In additive group notation the entire extension is given by the single relation
```
 2x = u in U, where u = z²/q = z/conjugate(z).
```
The class of u in U/2U is independent of the choice. It is zero iff q is a square in F: if u is a square in U we can change z to have z²=q and N(z)=q, which implies z=conjugate(z); conversely a square root in F does the job. For nonzero classes one must still distinguish torsion and a primitive infinite component. The ratio orbit from the collision chart is a torsor, not an identification of its physical mark with elliptic-curve addition.

## At 3: parity decides between two separate involutions and order four

Write Δ=T−9, j=v₃(Δ)≥3 and L=Δ/3^j. Here v₃(q)=j−2 and the first digit of q/3^(j−2) is 2L. The kernel is U≅C₂×C₃×Z₃: the residue sign gives C₂, the first angular digit is μ₃, and after removing both, logarithm identifies norm-one units at depth π² with π³Z₃. Equivalently the first two angular digits can be read in the [Cayley chart](ramanujan_sunrise_radial_angular_prefix_product_20261212.md). Since doubling is invertible on C₃×Z₃, the only obstruction class is the sign. For a norm period with valuation r=j−2, any N(z)=q has v_π(z)=r and z/conjugate(z)≡(−1)^r modulo π. The groups are therefore:
```
 first digit L=1                : C₂ × C₃ × Z₃  (no odd coset)
 first digit L=2 and j even     : C₂ × C₂ × C₃ × Z₃
 first digit L=2 and j odd      : C₄ × C₃ × Z₃
```

## At 2: two digits beyond odd depth decide what the coset adds

Put j=v₂(Δ)≥4. The Tate period has valuation r=j−3, so even j gives only U. Now U≅C₃×C₂×Z₂: take the Teichmüller roots μ₃, then ±1, then the units ≡1 mod 4, whose logarithms are the trace-zero lattice 4Z₂√−3. In particular the last factor modulo doubling is read mod 8 after removing μ₃ and the sign.

For odd j put Q=q/2^r. Choosing z=2^(r/2)w reduces the calculation to N(w)=Q. The two coordinates of [w/conjugate(w)] in U/2U, in the order sign and free digit, are:
```
 Q mod 8       1       3       5       7
 class        (0,0)   (1,0)   (0,1)   (1,1)
```
To check the table put θ=(1+√−3)/2. The representative w=1+2θ has norm 7 and ratio ≡3 mod 8; removing its negative sign gives 5 mod 8, nontrivial in the free direction. The representative w=1+4θ has norm 21≡5 mod 8 and ratio ≡5 mod 8, already positive at depth 2. Their product gives class 3. Multiplication of Q by a rational square does not change the ratio class, and odd unit squareclasses are exactly the four residues mod 8.

As abstract compact groups the possibilities are therefore:
```
 j even                         : C₃ × C₂ × Z₂  (no odd coset)
 j odd, Q≡1                     : C₃ × C₂ × C₂ × Z₂
 j odd, Q≡3                     : C₃ × C₄ × Z₂
 j odd, Q≡5 or 7                : C₃ × C₂ × Z₂  (odd coset, no extra torsion)
```
In the last case the coefficient along the Z₂ generator is odd, so the relation 2x=u can instead eliminate the old Z₂ generator, leaving x as the new one. When the free coefficient is even it can be removed by changing x by an old free element, giving the split or order-four case. Thus the same abstract group occurs both with and without an index-two descent step, but the marked subgroup distinguishes them.

## Reading the dyadic period unit from the height

Use the [sunrise Weierstrass model and invariants](hadamard_sunrise_dyadic_tate_splitting_and_norm_orbit_20261212.md). Write A=T²−6T−3, B=16T and I=A²−3B. Then 1/j(E)=T²(T−1)³Δ/I³. For j≥5, I/16≡1 mod 8 and T²≡1 mod 8. The expansion j(E)=q⁻¹+744+O(q) implies that q and 1/j(E) have the same normalized unit modulo 8 for r≥2: the relative error from 744q is divisible by 8 and that from O(q²) is as well. Therefore for odd j
```
 Q ≡ 5 Δ/2^j mod 8       if j=5,
 Q ≡   Δ/2^j mod 8       if j≥7.
```
For example Δ=2⁷, 3·2⁷, 5·2⁷ realize, respectively, the split, order-four, and half-free-step cases. One can multiply all three examples by 4 if the deeper ratio disk beginning at j=9 is desired. All group statements are local, and none asserts a rational collision or a global irrationality criterion.

## Replay

2,211 height invariant and normalized reciprocal-j checks plus 1,024 direct norm/ratio checks in the unramified quadratic ring. The latter check all representative units congruent to 1 mod 2 through depth six, and read the finite invariant mod 8.

```js
const v=(x,p)=>{if(!x)return 99;let j=0;while(x%p===0n){x/=p;j++;}return j;};
const mod=(x,m)=>(x%m+m)%m;
let checks=0, norms=0;
for(const p of [2n,3n])for(let j=(p===2n?4:3);j<=18;j++)for(let u=1n;u<=121n;u++)if(u%p){
  const T=9n+p**BigInt(j)*u,A=T*T-6n*T-3n,B=16n*T,I=A*A-3n*B;
  const c4=16n*I,c6neg=32n*A*(2n*A*A-9n*B),D=16n*B*B*(A*A-4n*B);
  const r=v(D,p)-3*v(c4,p),w=v(c6neg,p),m=p===2n?8n:3n;
  if(r!==j-(p===2n?3:2))throw Error("period depth");
  if(w!==(p===2n?12:3)||mod(c6neg/p**BigInt(w),m)!==(p===2n?5n:2n))throw Error("twist");
  const num=D/p**BigInt(v(D,p)),den=(c4/p**BigInt(v(c4,p)))**3n;
  const expected=p===2n?(j===5?5n:1n)*u:2n*u;
  if(p===2n&&j===4){checks++;continue;}
  if(mod(num-den*expected,m))throw Error("unit");
  checks++;
}
for(let a=0n;a<64n;a++)for(let b=0n;b<64n;b++){
 if(a%2n!==1n||b%2n)continue;
 const n=a*a+a*b+b*b, inv=n%8n;
 const x=mod((a*a-b*b)*inv,8n),y=mod((2n*a*b+b*b)*inv,8n);
 const s=(n/2n)%2n, f=(n%8n===5n||n%8n===7n)?1n:0n;
 if(y||x!==mod((s?-1n:1n)*(1n+4n*f),8n))throw Error("angular class");
 norms++;
}
console.log({checks,norms});
```
