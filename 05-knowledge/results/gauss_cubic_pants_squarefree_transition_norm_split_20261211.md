# Distinct-prime gluing of the cubic pants comparison: injection versus natural splitting

This gives actual transition maps for the [cubic integral comparison](https://github.com/eliottcassidy2000/math/commit/61c8abb30c99d3d27fbc587682850a417a09e133), in the squarefree direction complementary to the [repeated-prime norm transition](https://github.com/eliottcassidy2000/math/commit/ed1a58311ab9ef769c8c30084e353b2af5f98a33). It makes the [prime-dependency arrows](https://github.com/eliottcassidy2000/math/commit/bf0ec754e283aebe937b5ccd375f1578d2bc2bea) into exact obstructions to retracting a gluing map. There is a strictly stronger obstruction for unmarked (deck-invariant) retractions.

Let N be odd and squarefree, r an odd prime not dividing N, b=-2, and
\[
 L=\operatorname{ord}_N(b),\quad m=\operatorname{ord}_r(b),\quad
 k=\frac{m}{\gcd(L,m)},\quad t=\frac{r-1}{k},\quad
 H=|b^L-1|,\quad K=|b^{Lk}-1|,\quad Q=\frac{b^{Lk}-1}{b^L-1}.
\]
Allow N=1 with L=1. Let C_N=\operatorname{coker}(2+\sigma_b) on the cyclotomic integer ring. The natural inclusion I:C_N→C_{Nr} and trace T:C_{Nr}→C_N, per old orbit of length L, are
\[
 \mathbb Z/H\xrightarrow{\,x\mapsto -Q(x,\ldots,x)\,}(\mathbb Z/K)^t,
 \qquad T(y_1,\ldots,y_t)=-\sum_j y_j \pmod H.
\]
In particular inclusion is injective and trace is surjective. The extra quotient, and separately the trace kernel, each have type \((\mathbb Z/K)^{t-1}\oplus\mathbb Z/|Q|\). But the old image meets the trace kernel in a cyclic group of order gcd(H,r−1).

## Why retaining the deck changes the answer

An arbitrary group homomorphism back to the old cokernel can produce a composite multiplication by c on the old group iff gcd(H,Q) divides c. If it must be invariant under the new r-deck (Gal(Q(ζ_(Nr))/Q(ζ_N))), the criterion strengthens to gcd(H,r−1) dividing c. These are exact at every old orbit, so they hold for the whole transfer too. In particular the least positive scalar that clears an integral retraction is gcd(H,Q) without symmetry, gcd(H,r−1) with symmetry.

For p|H, odd-prime LTE gives v_p(Q)=v_p(k). The freedom to pick a sheet fails precisely at p|k, the excess transport length contributed by adding r. Invariance can fail even when picking one sheet would split: on N=5, r=31, the old 3-part splits as an abstract group inclusion (k=5), but an invariant retraction does not exist because 3 divides r−1. On N=5, r=7, k=3, so even the arbitrary 3-retraction fails: the old order-three generator maps into the order-three subgroup of each new order-nine factor. This distinction is relevant when comparing marked and unmarked prime charts, not a new global height bound.

## Proof in an integral basis

For squarefree N the conjugates ζ_N^a indexed by units form an integral basis of Z[ζ_N]. For prime N this follows by replacing 1 in the power basis using the sum-of-roots relation; the general basis is their tensor product over the pairwise disjoint prime coordinates. Thus σ_b rotates an integral basis. In its cokernel the rotation acts by multiplication by b, closing a cycle of length L with one relation b^L=1.

Fix one old orbit with its starting basis vector e. In the extended basis I(e)=-sum_(j∈(Z/r)^*) (e,ζ_r^j), because the sum of the nontrivial r-th roots is −1. Each new orbit has length Lk and meets that slice in k elements. Choose a representative in the slice; its k contributions are at offsets 0,L,...,(k−1)L, so their sum is Q. There are t such orbits. Conversely every representative in this slice traces back to −e, giving the trace formula. Because K=H|Q|, multiplication by Q injects Z/H; the quotient reduces the diagonal coordinate to Z/|Q|, and changing basis to sum and differences gives the trace kernel type. The composite is tQ≡tk=r−1 mod H, proving the intersection statement too.

A general map from a new cyclic block to an old one can send its generator to any residue mod H, so its composite with inclusion has all entries divisible by gcd(H,Q), and Bézout realizes this divisor on the diagonal. The deck acts transitively on the new orbits above one old orbit; when carrying one slice representative to another it can also shift by a multiple of L, which acts trivially in the target Z/H. Consequently invariant maps are multiples of the trace per old orbit. Bézout gives the second denominator. The result also rules out an invariant scalar-free section formed by mixing old orbits, since every diagonal entry is subject to the same condition.

In the reconstruction ledger this is a finite falsification test for any rule that uses only individually split charts and then claims a primitive invariant wedge for free. It distinguishes a marked section from a natural one before archimedean cost enters. It does not produce the height-sensitive Stepánov section, prove effective Roth, or identify an absolute shtuka.

## Exact replay

92 conductor inclusions checked by enumerating each product orbit and summing the actual powers seen from the old slice.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const norm=(x,n)=>(x%n+n)%n;
function ord(x,n){if(n===1)return 1;let a=1,t=0;do{a=norm(x*a,n);t++}while(a!==1);return t;}
const abs=x=>x<0n?-x:x;
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43];
let checks=0, demo=[];
for(let N of [1,3,5,7,15,21,35,105])for(let r of primes){
 if(N%r===0)continue;
 const L=ord(-2,N),m=ord(-2,r),k=m/gcd(L,m),l=L*k,t=(r-1)/k;
 const H=abs((-2n)**BigInt(L)-1n),K=abs((-2n)**BigInt(l)-1n);
 const Q=((-2n)**BigInt(l)-1n)/((-2n)**BigInt(L)-1n);
 const seen=new Set, arr=[];
 for(let a=1;a<r;a++)if(!seen.has(a)){
   let x=0,y=a,j=0,S=0n;
   do {
     if(x===0){seen.add(y);S+=(-2n)**BigInt(j);}
     x=(x+1)%L;y=norm(-2*y,r);j++;
   }while(x!==0||y!==a);
   if(j!==l||S!==Q)throw Error("orbit comparison");
   arr.push(S);
 }
 if(arr.length!==t || norm(arr.reduce((a,b)=>a+b,0n),H)!==norm(BigInt(r-1),H))throw Error("trace identity");
 if(K!==H*abs(Q))throw Error("quotient order");
 if(N===5&&[7,31].includes(r))demo.push([N,r,L,m,k,t,String(H),String(K),String(Q)]);
 checks++;
}
console.log({checks,demo});
~~~
