# Two bits per coefficient suffice for the antipodal quartic packet

[The exact quartic Galois packet](https://github.com/eliottcassidy2000/math/commit/d818ef245f273c8362c401807993f55ea80aff23) determines a dyadic antipodal clock up to rotation. Full algebraic precision is not needed. Let d be the half-length (a power of 2), ζ a primitive 2d-th root, O=Z[ζ], π=1−ζ and τ(ζ)=ζ^(−3). For a signed half-word P let
```
A = π P(ζ)/2,       U = A³ τ(A).
```
A is integral since the all-plus half-word gives A=1 and flipping signs adds multiples of π. It is a unit modulo 4 since A≡1 mod π. **The d coefficients of U modulo 4 recover the clock up to rotation. Modulo 2 fails for every d≥4.** Normalizing before taking the residue is essential: U is the exact original packet multiplied by the known factor π³τ(π)/16.

## A fact about the entire mod-4 unit group

Put G=(O/4)^×. For d≥2 and any r in G, r^d≡+1 or −1 modulo 4. Write a representative in the ζ basis, and let e,o be the numbers of odd coefficients at even and odd indices. The quantity e+o is odd, since the residue of a unit at π is 1. In expanding r^d modulo 4, binary digit valuations of multinomial coefficients leave only single terms and binary choices of equal exponents d/2. Single terms give e−o, as ζ^d=−1. Same-parity pairs give 2[binom(e,2)+binom(o,2)], and cross-parity pairs contribute zero because there are eo, an even number. The resulting value is e²+o²−2o≡(−1)^o mod 4. In particular the exponent of G divides 2d.

We prove by induction on d that the kernel of r↦r³τ(r) modulo 4 projects modulo 2 precisely onto the powers of ζ. The claim is automatic for d≤2, since those are already all mod-2 units. For d≥4, iterate τ(r)=r^(−3) through d/4 steps. Since v₂((-3)^(d/4)−1)=log₂ d, the resulting Galois map is σ:ζ↦−ζ, and σ(r)/r=r^d=±1 modulo 4. Thus r has only even or only odd powers of ζ modulo 2. After multiplying by a rotation phase (in the exact kernel), write
```
r = a + 2ζ b,       a,b ∈ Z[ζ²]/4, a a unit.
```
The even part of r³τ(r) is exactly a³τ(a): all terms using two odd factors vanish modulo 4, including products of distinct odd factors. It follows that a is in the same kernel in the subfield. By induction a modulo 2 is a power of ζ², proving the claim.

Equal packets imply that the mod-4 ratio of two roots lies in this kernel. Multiply by the inferred rotation phase. Now equality modulo 2 of the normalized half-words implies that π times their signed coefficient difference divided by 2 vanishes modulo 2. In F₂[ζ]/((ζ−1)^d), the annihilator of π is the line spanned by 1+ζ+⋯+ζ^(d−1). Thus the half-words either agree or have opposite signs, the latter being the antipodal rotation. This proves exact recovery with 2d residue bits. The argument does not require printing an algebraic integer or using its complex approximation.

## Constructive finite decoder

There is also a polynomial-size decoder. Filter G by U_i=1+π^i O mod 4 for 1≤i≤2d; the successive quotients have size 2 (π is an Eisenstein uniformizer and 4 generates π^(2d)). Use generators 1+π^i and apply the group homomorphism ψ(r)=r³τ(r). Insert their images with preimages into a table keyed by the first nonzero layer. When there is already a pivot at that layer, divide by it, increasing the layer; when inserting a new pivot, enqueue its square with the squared preimage. There are at most 2d pivots and one queued square per pivot. After processing them, products using each pivot at most once give exactly the image group, by elimination and closure under the recorded squares. Reduce the supplied U down this table to recover a preimage r. Any difference from the correct A is in the kernel, so r modulo 2 gives a rotation of A modulo 2. The displayed annihilator equation is a linear solve for the sign bits, with only the antipodal complement free.

## Modulo 2 is genuinely too little

At d=4 the half-words ++++ and +−++ have normalized packets 1 and −3+2ζ−2ζ³. These coincide modulo 2 but have respective longest runs 4 and 2 over the full clock (and thus are not rotations). Repeating each site by the same dyadic factor b substitutes ζ↦ζ^b on A exactly: the replication sum 1+ζ+⋯+ζ^(b−1) cancels π into 1−ζ^b. This preserves the collision modulo 2 and multiplies both longest runs by b. The finite replay verifies exact separation modulo 4 for all rotation classes through d=16 (2,048 classes at that depth).

```js
function small(d){
 const r=x=>(x%(2*d)+2*d)%(2*d), mask=(1<<d)-1;
 const rot=x=>((x<<1)&mask)|((x>>(d-1)^1)&1);
 function mul(x,y){const z=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)z[(i+j)%d]+=(i+j>=d?-1:1)*x[i]*y[j];return z;}
 function tau(x){const z=Array(d).fill(0);for(let i=0;i<d;i++){const j=r(-3*i);z[j%d]=(j>=d?-1:1)*x[i];}return z;}
 let S=[],seen=new Set();
 for(let u=0;u<1<<d;u++){
  if(seen.has(u))continue;
  let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
  const a=Array.from({length:d},(_,i)=>1-2*(u>>i&1));
  const b=mul(a,[1,-1,...Array(d-2).fill(0)]).map(x=>x/2);
  S.push([u,mul(mul(mul(b,b),b),tau(b))]);
 }
 for(let e=1;e<=12;e++){const mod=2**e,C=new Map(),cols=[];
 for(const [x,w] of S){const k=w.map(n=>n&(mod-1)).join();if(C.has(k)&&cols.length<4)cols.push([C.get(k),x]);C.set(k,x);}
 if(C.size===S.length)return {d,classes:S.length,precision:e,last};
 var last=cols;
 }
}
for(const d of [2,4,8,16])console.log(small(d));
```
