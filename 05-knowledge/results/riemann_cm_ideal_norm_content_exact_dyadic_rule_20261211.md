# The real subfield gives exact dyadic shell content on any CM ideal

The odd-prime polarization rule for ideal norm labels does not directly apply at 2. Passing through the **relative norm to the real subfield** gives one uniform rule, including 2 and ramification. In a pure 2-power cyclotomic tower the answer is a ceiling where the absolute bilinear trace gives a floor.

## Formula

Let F/E be a CM quadratic extension with E totally real, and I a nonzero integral ideal of O_F. Define
```
g(I)=gcd_{x in I} Tr_(F/Q)(x conjugate(x)).
```
For a rational prime ℓ, run over primes P of E above ℓ. Write e_P and d_P for the local ramification index and different exponent of E/Q, and m_P for the valuation of the relative norm ideal Nm_(F/E)(I). Then
```
v_ℓ(g(I)) = v_ℓ(2) + min_{P|ℓ} floor((m_P + d_P)/e_P).
```
At a split place m_P is the sum of the two ideal valuations. At an inert unramified place it is twice the single valuation. At a ramified quadratic place it is the single valuation. The formula concerns shell labels of the ideal itself, not shell labels on arbitrary coset representatives.

## Proof: squares suffice after relative norm, even at 2

The key local fact is that the **additive** Z_ℓ-span of relative norms of elements of the local ideal is the entire local norm ideal. This does not claim that every element of that ideal is itself a norm.

In a split quadratic algebra, use a pair with one coordinate fixed as a local ideal generator and vary the other; the norm is a product. In a quadratic unramified field, divide by the norm of an ideal generator. Unit norms are surjective ([Kedlaya, local field computations](https://kskedlaya.org/cft/sec_localcomp.html)), and the units span the valuation ring additively: each nonunit is the difference of two units.

In a ramified quadratic field, divide by the norm of a generator again. Choose a uniformizer π upstairs. Its norm is a uniformizer downstairs. Unit norms reduce to squares in the common residue field. In characteristic 2 that gives every residue, since the residue field is finite. In odd characteristic every residue is a difference of two squares, by the difference-of-squares identity with denominator 2. At each valuation k, multiply these combinations by Nm(π)^k; every leading residue at that valuation is now possible. Successively remove the leading digits up to the valuation of ℓ. This proves that the Z_ℓ-span surjects modulo ℓ and hence equals the valuation ring by Nakayama. Scaling back proves the key fact.

In the ℓ-adic completion the ideal is the product of its local factors, and vectors supported in any one factor over E are allowed. Global elements of I are dense there, so the resulting ideal of trace labels is the sum of the local trace ideals multiplied by 2, because Tr_(F/Q)(x conjugate(x))=2 Tr_(E/Q)(Nm_(F/E)(x)). By [the trace-dual description of the different](https://openmaths.org/courses/NT-LOC/NT-LOC-09.html), the trace of P^m lies in ℓ^r Z_ℓ exactly when ℓ^(−r)P^m is contained in P^(−d_P). Indeed P^m is already an O_E-ideal, so multiplying by O_E in the definition of the dual imposes no extra condition. This gives r=floor((m+d_P)/e_P). Taking a sum of rational local ideals takes the minimum exponent, proving the formula.

## Cyclotomic consequences at 2

Write N=2^a M with M odd, and N>2.

- **M>1.** Conjugation acts nontrivially on the M-th roots, which are in the unramified part at 2; it is not in inertia. Thus F/E is unramified or split at all dyadic places. The genuine norm-label content is exactly one extra factor of 2 over the absolute bilinear trace content Tr_(F/Q)(I conjugate(I)): relative e=1, relative d=0, and the absolute ideal valuations equal the relative norm exponents at the relevant places. This extends the full-lattice factor of two to every ideal, including nonsymmetric ones.
- **M=1.** Let a≥2, and let I have valuation k at the unique prime above 2. Then
```
v_2(g(I)) = a−1 + ceil(k/2^(a−2)).
```
Here e_F=2^(a−1), d_F=(a−1)e_F from the derivative of the power-basis polynomial X^(e_F)+1. The relative different has exponent 2 upstairs: 1−ζ is a relative uniformizer with derivative the difference of its conjugates, of valuation v(1−ζ²)=2. Transitivity gives e_E=e_F/2 and d_E=(a−1)e_E−1. The formula now follows with m_P=k. The absolute bilinear trace gives a−1+floor(k/2^(a−2)) instead, so the two labels agree exactly at multiples of 2^(a−2), and differ by one dyadic digit otherwise.

For example, in the order-eight lattice the full shell content is 4, but for (1−ζ_8)O it is 8; the absolute bilinear trace still has content 4. This separation uses the ramified real-subfield seam, not just a Gram-matrix-wide factor of two. The field Q at N=2 has g(I)=[Z:I]^2 directly.

## Exact replay

The replay computes the norm content by diagonal and doubled off-diagonal Gram values, and separately computes the bilinear trace content with undoubled off-diagonals. It checks 1,210 principal-ideal cases, including all k≤120 in the first six 2-power towers and split, inert, and mixed fixtures. At N=7, 1+ζ+ζ³ vanishes at one of the two degree-three places over 2 and has absolute norm 8: reducing Φ₇ modulo X³+X+1 gives 2(1+X), whose resultant has absolute value 8. In the mixed N=12,24 cases, 1−ζ³ has dyadic valuation one, inherited from the pure 2-power factor.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const v2=a=>{let v=0;while(a!==0n&&a%2n===0n){a/=2n;v++;}return v;};
const mu=n=>{let a=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;a*=-1;if(n%p===0)return 0;}return a;};
function model(N,F){
 const f=F.length-1,one=Array(f).fill(0n);one[0]=1n;
 const shift=x=>{const z=x[f-1];return x.map((_,i)=>(i?x[i-1]:0n)-z*BigInt(F[i]));};
 const times=(x,a)=>{let y=Array(f).fill(0n);for(const b of a){if(b)y=y.map((z,j)=>z+BigInt(b)*x[j]);x=shift(x);}return y;};
 const C=Array.from({length:f},(_,j)=>{
  let s=0;for(let d=1;d<=N;d++)if(N%d===0&&j%d===0)s+=d*mu(N/d);return BigInt(s);
 });
 const g=x=>{
  const u=x.map((_,i)=>x.reduce((s,z,j)=>s+z*C[Math.abs(i-j)],0n));
  const dot=y=>y.reduce((s,z,i)=>s+z*u[i],0n);
  let c=dot(x),d=c,w=x;
  for(let j=1;j<f;j++){w=shift(w);const t=dot(w);c=gcd(c,2n*t);d=gcd(d,t);}
  return [v2(c),v2(d)];
 };
 return {times,one,g};
}
let checks=0;
for(let a=2;a<=7;a++){
 const e=2**(a-1),b=Array(e+1).fill(0);b[0]=b[e]=1;
 const M=model(2**a,b);let x=M.one;
 for(let k=0;k<=120;k++){
  const [g,T]=M.g(x);
  if(g!==a-1+Math.ceil(k/(e/2))||T!==a-1+Math.floor(k/(e/2)))throw Error("dyadic tower");
  x=M.times(x,[1,-1]);checks++;
 }
}
for(const [N,F,mult,expected] of [
 [3,[1,1,1],[2],k=>1+2*k],
 [7,[1,1,1,1,1,1,1],[1,1,0,1],k=>1+k],
 [12,[1,0,-1,0,1],[1,0,0,-1],k=>2+k],
 [24,[1,0,0,0,-1,0,0,0,1],[1,0,0,-1],k=>3+Math.floor(k/2)]
]){
 const M=model(N,F);let x=M.one;
 for(let k=0;k<=120;k++){
  const [g,T]=M.g(x);
  if(g!==expected(k)||g!==T+1)throw Error("split or inert fixture");x=M.times(x,mult);checks++;
 }
}
console.log(checks);
```
