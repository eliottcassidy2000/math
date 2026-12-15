# One nonzero terminal carry jet can be chosen before the Roth prime

[The outer-multiplier construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md) gives local membership for a carry and its jets. Here is a stronger *evaluation* statement for the fixed integer point in the positive-input contradiction branch: a single **positive-order** jet, chosen before the prime, has a nonzero value agreeing with the reduction of one explicit rational. No constant shift of the carry is needed. This is a source-level algebra and inequality audit, not a machine-checked addition to the Lean proof and not a new Roth estimate.

## The exact rational read

Let F be integral, homogeneous of degree d, not a monomial, and fix positive integer x,y with N=F(x,y)≠0. Set
```
h(T)=F((1+T)x,y),        h₁=[T]h(T),
B(T)=N(1+T)h'(T)−h₁h(T).
```
Then B(0)=0 and deg B≤d. If B=0, writing S=1+T shows that every occupied exponent of h(S−1) has the same value h₁/N, so h(S−1), hence F, is a monomial. Therefore let r≥1 be its first nonzero index, b=[T^r]B, and j=r+1≤d+1. Fix all three before prime selection.

For p>d+1 with p not dividing xyNb, use the Witt-carry convention
```
C_p(T) = (F(x^p(1+T)^p,y^p) − h(T)^p)/p mod p.
```
The numerator is coefficientwise divisible by p; this is the named first carry W on the graph, with the appropriate Frobenius powering at source depth. Different integral lifts add a powered-head polynomial and leave all coefficient orders 1≤j<p unchanged. Differentiate the integral quotient, then reduce mod p and mod T^p. The first differentiated term is h₁(1+T)^(p−1), by Frobenius and Fermat on the field values. The second is h^{p−1}h'. Because h^p≡N mod T^p and (1+T)^p≡1, this gives
```
C'_p(T) = h₁/(1+T) − N h'(T)/h(T)
        = −B(T)/((1+T)h(T))   mod T^p.
```
Thus the first nonzero positive coefficient is at exactly j=r+1, and its value is the reduction of **−b/(jN)**. In F_p its source Frobenius power is unchanged. For example h(T)=Σ_{i=0}^d(−T)^i has B(T)=(d+1)(−T)^d, so order d+1 really can be needed to read a nonzero value; the order-d repair can already give a nonzero *slope derivative*, a different quantity.

## Named axis factors can move Smith losses without moving this jet index

Multiply F by X^aY^b, and put m=x^a y^b at the fixed point. Then h_G(T)=m(1+T)^a h_F(T), N_G=mN_F, and directly B_G(T)=m²(1+T)^a B_F(T). As long as both axes are units, the first positive jet index is unchanged and its scalar is multiplied exactly by m; after dividing by the corresponding form value it is literally unchanged. This is compatible with the [marked axis shifts that change the vertical Smith profile](https://github.com/eliottcassidy2000/math/blob/0f59610351eee594268f8d3e12a98b876ec8e6ec/research/heraclitus_roth_axis_monomial_shifts_smith_cycle_interleaving_20261215.md): the scalar is a fixed unit-point read, not an invariant factor of the boundary board. Repeating only the multiplicative Y move instead of X gives the same first index and multiplies its scalar by (−1)^j, since homogeneity contributes (1+T)^(dp)≡1 mod T^p and the relative X change is (1+T)^−1−1.

## The original selector can exclude Nb

Use the names in [M07083:62–247](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M07083.lean#L62-L247): H=min(x,y), ℓ=log H, J=4(d+2)ℓ, x,y≤(d+2)H, and ℓ≥(k+1)^2. Put A=max(1,max|coeff F|). The source bounds log A≤ℓ/k and `log |D| ≤ k(1+log norm F) ≤ ℓ` for its nonzero reduction blocker D (the tightened construction also satisfies this). With M=max(x,y) and S=(d+1)A(2M)^d, every |h_i|≤S by the binomial theorem, and |b|≤(2d+1)S² by the displayed expression for B. Since log(d+1) and log(2(d+2)) are ≤k and d+1≤k, we get log S≤(d+2)ℓ. It follows that
```
log |xyDNb| ≤ 4ℓ + ℓ + (d+2)ℓ + (2d+5)ℓ
             = (3d+12)ℓ ≤ 2J ≤ kJ.
```
The selector `v285448` in [M56484:89–101](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L89-L101) accepts **any** nonzero blocker of height at most kJ, not just xyD. Give it xyDNb. All its relation, factor, and discount inequalities stay the same. This changes the excluded primes, not the selector theorem, nor its graph, point, or caps. The selected prime satisfies p>k>(d+1).

## Check membership at order d+1 as well

[M10971:34–44](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10971.lean#L34-L44) supplies the powered-head monomial P₀ with unit evaluation. In [M46983:221–276](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M46983.lean#L221-L276) both branches are built by `place`; the final application of `Submodule.mem_sup_right` wraps the actual new intersection. Thus the stronger membership really is present in the proof body. By [the defining recursion](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L87), multiply by W **in the outer multiplier only**, not in the previous-stage kernel. The [full-depth flow](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/sources/project11-roth-full-depth-witt-flow-fixed-rows-and-weight-toll.md) fixes the Witt difference identically and its parameter coefficient of order j·p^(n−2) is below p^(n−1), so the named stage factors still contribute only in order zero.

The existing tightened parameters k′=k−d−1, s′=s/4 remain enough at j=d+1. The ordinary flow toll is at most (d+1)(d−1)/p<1, leaving the d ordinary units required by W. The discounted flow toll is at most 5d(d+1)λ/(4k), smaller than the stage-one reserve 3λ/4 because k≥(2d)^3. Stage two has reserve ≥3dλ and pays also the W charge ≤5dλ/4. The relation image at k′ embeds in the relation image at k and is pointwise fixed. Induct on stage for the flow, then use the displayed `place` representations and Leibniz on the outer products. P₀ itself is unchanged through this coefficient order. Therefore the ratio of the evaluated lifted jet to P₀ is exactly −b/(jN) modulo the selected prime, with **nonzero numerator and denominator mod p**, assuming the source branch parameters. There is no need to add 0 or 1 or search for a surviving jet after p.

This produces a common scalar read and one fixed jet index for the *fixed* (F,x,y) outside an explicit blocker. The rational has ordinary height bounded by the same estimates. It does **not** produce a common integral Witt row (the underlying W, powering, and filtration depend on p), an arithmetic height bound for a full higher witness, or a comparison across moving points. As with the original positive-input contradiction branch, P₀ already contradicts universal terminal vanishing.

Replay constructs integer carry coefficients before reducing. It checks 2,038 admissible cases with r as large as six, including all earlier coefficients; 265 point/prime cases excluded by the stated blocker are counted separately.
```js
console.log((()=>{
let kept=0, skipped=0,maxR=0;
const prod=(A,B,n)=>{const C=Array(n+1).fill(0n);for(let i=0;i<A.length&&i<=n;i++)for(let j=0;j<B.length&&i+j<=n;j++)C[i+j]+=A[i]*B[j];return C};
const pow=(A,p,n)=>{let C=[1n];for(let i=0;i<p;i++)C=prod(C,A,n);return C};
const bin=(i,j)=>{if(j>i)return 0n;let v=1n;for(let k=0;k<j;k++)v=v*BigInt(i-k)/BigInt(k+1);return v};
for(let p of [7,11,13,17,19,23,29,31,37,43])for(let d=2;d<=Math.min(6,p-2);d++)for(let s=0;s<47;s++){
const x=s>=45?1n:BigInt((s%9)+1),y=s>=45?1n:BigInt(((3*s+(s>>2))%13)+1),P=BigInt(p);
const m=i=>i<0||i>d?0n:h[i];
const ac=Array.from({length:d+1},(_,i)=>s===45 ? ((d-i)%2?-1n:1n)*bin(d,i)+(i===0?1n:0n) : s===46 ? (i%2?-1n:1n)*bin(d+1,i+1) : i===d?BigInt(1+s%3):i===0?BigInt(1+s%5):BigInt(((s+2)*(i+3)+s*i*i)%13-6));
const h=Array.from({length:d+1},(_,j)=>ac.reduce((s,a,i)=>s+a*bin(i,j)*x**BigInt(i)*y**BigInt(d-i),0n));
const B=Array.from({length:d+1},(_,j)=>h[0]*(BigInt(j+1)*m(j+1)+BigInt(j)*m(j))-h[1]*h[j]);
const r=B.findIndex(b=>b!==0n);
if(r<1||x*y*h[0]*B[r]%P===0n){skipped++;continue;}
const k=r+1, A=pow(h,p,k);
const frobHead=ac.reduce((s,a,i)=>s+a*bin(p*i,k)*x**BigInt(p*i)*y**BigInt(p*(d-i)),0n);
const actual=frobHead-A[k];
if(actual%P!==0n)throw Error("integral");
if(((actual/P)*BigInt(k)*h[0]+B[r])%P!==0n||actual/P%P===0n)throw Error("nonzero");
for(let j=1;j<k;j++){
const f=ac.reduce((s,a,i)=>s+a*bin(p*i,j)*x**BigInt(p*i)*y**BigInt(p*(d-i)),0n);
if((f-A[j])%(P*P)!==0n)throw Error("first");
}
kept++;maxR=Math.max(maxR,r);
}
return {kept,skipped,maxR};
})());
```
