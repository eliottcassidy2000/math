# Even every scalar-marked Frobenius clock can forget the elliptic trace

2026-12-11. **Proved:** complete all-depth scalar-clock invariant in the odd-prime nonsplit case; equality actually gives a scalar-equivariant isometry of the torsion towers. Two actual curves over F_7 with distinct, not opposite traces give the same invariant. A shifted-square test recovers every trace digit over the base ring itself.

This extends [Fermat's split mixed-clock result](https://github.com/eliottcassidy2000/math/commit/6b4d194951875b85fef239094b593e2f28d00c79) and [nonsplit twist alias](https://github.com/eliottcassidy2000/math/commit/84789e059847290b6c6009627353d764de59ba80). In contrast to a twist alias, this one loses trace even up to sign. It also sharpens [Lagrange's levelwise budget collision](https://github.com/eliottcassidy2000/math/commit/6f562ed69c66c315f919a847731801017c156072): all scalar probes, not only the budget, can fail. Unlike Euler's scalar probes over a quadratic coefficient extension, the repair below stays over the original ring but allows one operator sum.

In parallel, [Heraclitus](https://github.com/eliottcassidy2000/math/commit/7576d1b26ebed2a9007ee763efb625ec1f766922) obtains the same ledger, an orbit-by-orbit pointed set isometry and a different non-twist pair over F_5. The logarithmic construction below strengthens that set isometry to a multiplicative automorphism. The independent F_7 pair makes the base-ring shifted-square decoder explicit.

## 1. Complete scalar observable

Let ℓ be odd and let an invertible rank-two operator F have irreducible residue characteristic polynomial. A lift of any nonzero residue vector v gives the integral cyclic basis (v,Fv). Thus F is multiplication by a unit α in the ring of integers O of the unramified quadratic extension. Identify the torsion of depth r with O/ℓ^r; the embeddings between depths then multiply by ℓ. For actual elliptic Frobenius at ℓ away from the characteristic the determinant is q and the trace is q+1−#E(F_q); see [Tate's Frobenius/Tate-module framework](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf).

Choose a trace-zero unit θ, so O=Z_ℓ⊕Z_ℓ θ (take a nonzero trace-zero residue lift and subtract half its trace). Write α=ω exp(a+bθ), uniquely, with ω the Teichmüller unit and a,b∈ℓZ_ℓ. For odd ℓ the log and exp on principal units are inverse and preserve the congruence filtration: their linear terms have strictly smaller valuation than all higher terms. Put d=ord(ω mod μ_(ℓ−1))>1, and s=v_ℓ(b), with s=∞ if b=0. Then d divides ℓ+1. For j≥1 the precise time and scalar for the first scalar return are

    d_j = d ℓ^max(0,j−s),     α^d_j ≡ ω^d_j exp(d_j a)  (mod ℓ^j).

Indeed if d∤f the residue of α^f is not scalar; if d|f, the logarithm of the principal part lies in the scalar line modulo ℓ^j exactly when fb≡0 modulo ℓ^j. Every scalar return is a multiple of d_j with the corresponding power of the stated scalar.

The fixed count of uF^f, for u∈Z_ℓ^× on depth r, is ℓ^(2 min(r,v_ℓ(uα^f−1))): multiplication by the unit part is invertible. Counts for all (r,u,f) therefore see precisely

    (d, s, ω^d, a modulo ℓ^s),

where infinite s means exact a. To see necessity, all-fixed tests recover d_j and the scalar of each first return. These recover d,s from the order growth, and ω^d from residue. Dividing out the scalar Teichmüller part, logging and dividing by d_j recovers a to precision j−max(0,j−s), exactly as asserted. The formulas also prove sufficiency. Nonunit scalar multipliers composed with F^f have only the zero fixed point. If det F is known, exp(2a) is its principal-unit part, so a is already known exactly. When d=ℓ+1, ω^d is exactly the residue norm, also known from det F.

## 2. A stronger alias: the entire homogeneous torsion tower

Suppose α and β have equal displayed invariants. There is a filtration-preserving multiplicative automorphism φ of O^× fixing scalar units pointwise and taking α to β.

On the principal part, act on the logarithm lattice by fixing 1 and taking θ to (a'−a)/b+(b'/b)θ. The first coefficient is integral and the second a unit; when b=b'=0, use the identity. On roots of unity, let M=ℓ−1,L=ℓ+1 and write ω=g^A, ω'=g^B for one generator g. Then gcd(A,L)=gcd(B,L)=L/d, and equality of the d-th powers says ML/d divides B−A. Find an exponent e=1+Mj by solving A j≡(B−A)/M mod L. This is solvable by that divisibility. The solution can be chosen coprime to ML: it already is coprime to M; for any prime p dividing L but not M, if v_p(A)<v_p(L) then A e≡B mod the p-part of L forces e to be a unit by equality of the valuations of A,B there. Otherwise the constraint imposes nothing at that p, and one can choose a unit there by CRT. The power e is the required automorphism of roots of unity.

Extend φ to O by 0↦0 and ℓ^v u↦ℓ^v φ(u). It commutes with every scalar multiplier and intertwines F with its partner. Equal-valuation terms satisfy x≡y mod ℓ^j iff their unit ratio lies in the corresponding principal-unit filtration; unequal-valuation terms have v_ℓ(x−y)=min(v_ℓ(x),v_ℓ(y)). Hence this is an isometry, inducing coherent finite bijections commuting with all scalar maps, reduction and torsion inclusion. It need not respect addition. Even a named vertex 1 does not force preservation of addition.

**Tournament-metagraph dictionary.** On the additive vertex set O/ℓ^r, a labelled Cayley tournament is an orientation choice for each pair {x,−x} of nonzero differences. Send the difference choice x to φ(x); since φ(−x)=−φ(x), this is a hypercube isometry on difference choices and preserves every symmetry or reversal imposed by uF^f. For individual difference-choice flips the actual labelled arc edit cost is also preserved: one changed pair switches exactly |O/ℓ^r| unordered vertex edges, because odd order prohibits identifying x and −x. This is an explicit marked subspace of the physical flip cube; it does **not** assert that φ relabels the vertices of the tournaments or preserves ordinary A000568 isomorphism classes. To extend that claim one would need to preserve the additive difference relation. In fact if φ(y−x)=φ(y)−φ(x) for all x,y, it is additive and the distinct trace example below then rules out such a φ. This is the boundary between the homogeneous marked clock and the additive seam.

## 3. Example with no sign explanation; base-ring repair

Over F_7 let E_1:y²=x³+1 and E_2:y²=x³+2. They have 12 and 9 points, traces −4 and −1, determinant 7. At ℓ=11 their discriminants reduce to nonsquares 10 and 6. The companion matrices F_t=[[0,−7],[1,t]] both have first residue scalar return at f=12, equal to 7I. Modulo 121 their twelfth powers are [[95,22],[66,73]] and [[62,66],[77,106]], so s=1 for both. The determinants and d=12 then give the identical full invariant. They agree in every scalar-marked experiment at every 11-power depth, not just up to the finite replay. Their differing absolute traces rule out both integral linear conjugacy and conjugacy after a sign.

One additive test already distinguishes them: 7(F+I)^3 equals 56I exactly on E_1 by Cayley–Hamilton, and is nonscalar modulo 11 on E_2. On every positive 11-power depth the fixed counts are 121 and 1 respectively: v_11(56−1)=1, whereas a nonscalar element minus 1 stays a unit in the residue field.

More generally, the one-parameter shifted-square family gives an exact digit decoder:

    (F+cI)^2 − (c^2−det F) I = (tr F+2c) F.

As F is nonscalar modulo ℓ, the square is scalar modulo ℓ^j iff c≡−tr(F)/2 mod ℓ^j: F and I are integrally independent modulo every finite precision, because some off-diagonal entry or the diagonal difference is a unit. At this c, c²−det F is a unit since the residue discriminant is nonzero. With known determinant, test the fixed count of (c²−det F)^−1(F+cI)^2 where the scalar is invertible; all vectors are fixed exactly for the correct c modulo ℓ^j. Scan at most ℓ lifts per digit, and no extension of the coefficient ring is required. The distinction is the added sum F+cI, not another multiplicative scalar clock. This recovers trace and thus integral conjugacy within the nonsplit range; no global descent assertion follows.

## Three archival inputs

* [March five clocks](https://github.com/eliottcassidy2000/math/commit/6ae8ea836d6353b56c7d948d74bb41c03f992f71): the Walsh experiment keeps distinct decay channels rather than treating a single mixing time as the information in the walk. Here the Teichmüller return, transverse lift depth and visible scalar log are separate channels; an equality in one need not match the others.
* [October Pisano observation quotients](https://github.com/eliottcassidy2000/math/commit/44395780d1dad573629ad0c9211862efb2a1b214): scalar, global-sign and trace clocks are distinct even for a single companion matrix. Replacing “first scalar time” by its time **and returned scalar** yields the sharp observable here, yet still does not give trace.
* [October compatible Laurent lifts](https://github.com/eliottcassidy2000/math/commit/9a447026082853f6635ac49c04b072b04124ce84): a unique compatible multiplicative lift still fails to respect addition on the simple 1+X² test. This motivates an equally explicit additive seam rather than assuming a coherent multiplicative deck is linear.

## Exact finite replay (Node.js, no dependencies)

```js
const ok=(v,m)=>{if(!v)throw Error(m)};
const mod=(x,m)=>(x%m+m)%m, I=[1,0,0,1], F=t=>[0,-7,1,t];
const mul=([a,b,c,d],[e,f,g,h],m)=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(x=>mod(x,m));
const pow=(A,n,m)=>{let R=I;while(n){if(n%2)R=mul(R,A,m);A=mul(A,A,m);n=Math.floor(n/2)}return R};
const eq=(A,B)=>A.every((x,i)=>x===B[i]), scalar=(A,m)=>A[1]%m===0&&A[2]%m===0&&(A[0]-A[3])%m===0;
const rows=[[-4,1,[95,22,66,73]],[-1,2,[62,66,77,106]]];
for(const [t,b,out] of rows){
let n=1; for(let x=0;x<7;x++)for(let y=0;y<7;y++)n+=+(mod(y*y-x*x*x-b,7)===0);
ok(n===8-t,'points');
ok(!Array.from({length:11},(_,x)=>x).some(x=>mod(x*x-t*x+7,11)===0),'irreducible');
ok(Array.from({length:11},(_,x)=>x+1).every(f=>!scalar(pow(F(t),f,11),11)),'order');
ok(eq(pow(F(t),12,11),[7,0,0,7]),'return');
ok(eq(pow(F(t),12,121),out)&&!scalar(out,121),'depth');
}
const fixed=(A,u,m)=>{let d=1;while(d<m&&A.every((x,i)=>(u*x-I[i])%(11*d)===0))d*=11;return d*d};
let matches=0,repairs=0;
for(const m of [11,121,1331]){
for(let f=1;f<=12*m/11;f++){
let [A,B]=rows.map(([t])=>pow(F(t),f,m));
for(let u=1;u<m;u++)if(u%11){ok(fixed(A,u,m)===fixed(B,u,m),'clock');matches++}
}
for(const [t] of rows){
let found=[];
for(let c=0;c<m;c++){let A=F(t).map((x,i)=>x+c*I[i]); if(scalar(pow(A,2,m),m))found.push(c);repairs++}
ok(found.length===1&&mod(t+2*found[0],m)===0,'additive repair');
}
}
for(const [t] of rows){
const A=F(t).map((x,i)=>x+I[i]), P=pow(A,3,121).map(x=>mod(7*x,121));
ok(eq(P,t===-4?[56,0,0,56]:[30,52,79,72]),'one polynomial');
ok(fixed(P,1,121)===(t===-4?121:1),'polynomial fixed count');
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let lifts=0;
for(const p of [3,5,7,11,13,17,19,31]){
const M=p-1,L=p+1,N=M*L;
for(let a=0;a<N;a++){
 const d=L/gcd(a,L); if(d===1)continue;
 const reach=new Set;
 for(let j=0;j<L;j++){const e=1+M*j;if(gcd(e,N)===1)reach.add(a*e%N)}
 for(let b=0;b<N;b++)if(d===L/gcd(b,L)&&d*(a-b)%N===0){ok(reach.has(b),'Teich exponent');lifts++}
}
}
console.log({matches,repairs,lifts});
```
