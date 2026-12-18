# The Pollock offset chart at 2, 3, and 5: the three critical shells separate mod 32

This completes the [three-critical-shell local calculation](https://github.com/eliottcassidy2000/math/blob/9c645dbd5b3b347885c3b2f5d26792d1434b515d/research/pollock-three-critical-shells-petersen-probe.md) for the integral chart Σ rᵢ=−1, G=(1+Σ rᵢ³)/3. The [older zero-fiber result](https://github.com/eliottcassidy2000/math/blob/05d03d909b4dfc75c271d3d8a716c8f0c8274494/05-knowledge/results/gauss_pollock_virtual_segre_local_density_marked_petersen_20261211.md) sees the ten sign nodes modulo four. For arbitrary targets there are also *five and one* nodes at offsets 8/27 and 8/25. At 2 all sixteen source nodes occupy one mod-2 class and separate into the target classes **0, 24, 8 mod 32** respectively. This is exact local arithmetic in a marked fixed-sum chart, not an exact positive representation of an arbitrary integer.

## At 3 and 5

For 3, the counts for targets 0,1,2 are (45,30,6). The singular counts are (10,0,1), at t=0 and t≡8/25. For 5 the counts for targets 0,…,4 are (200,50,100,150,125); the singular counts are (10,0,0,0,5), at t=0 and t≡8/27. One obtains the singular counts directly from equal squares of the five slots, since ∂G/∂r_i=r_i²−r₅² even in the divided integral model. The d=3 critical configuration is not integral at 3 and the d=5 configuration is not integral at 5. For the available critical configurations the same odd-prime Hessian recursion as in the companion proof gives all higher powers: the ten-node type is split, and the second singular type is nonsplit (determinant classes 5 mod 3 and −3 mod 5 respectively). Thus both primes have smooth representations for every target.

## At 2

Every output is even. Modulo two the fifteen source classes that are not all-odd are smooth. For every even target at depth k they therefore contribute 15·2^{3(k−1)} solutions. The remaining class splits modulo four into the following actual critical points over Z₂:

| τ | number of mod-4 classes | reduction of τ mod 32 | sign ε of Q/2 |
|---|---:|---:|---:|
| 0 | 10 | 0 | +1 |
| 8/27 | 5 | 24 | −1 |
| 8/25 | 1 | 8 | −1 |

To see that these are all sixteen distinct classes, use the three sign multiplicities with d=1,3,5 and r_i=−ε_i/d. The number of negative entries in their mod-4 sign representatives is respectively 3,1,5; the five signs must sum to −1 mod 4. Choosing the negative positions therefore accounts for all sixteen choices of the first four odd residues.

Write r=r₀+4z in such a class, with Σ z_i=0. The exact expansion is 
```
G(r)−τ = 32[ Q(z)/2 + 2 C(z) ],
Q(z)=Σ (r₀)_i z_i²,      C(z)=(Σ z_i³)/3.
```
After eliminating z₅, the integral form Q/2 has polar matrix with zero diagonal and all off-diagonal entries one over F₂. It is nonsingular in four dimensions. The coefficient of z_i² is one modulo two exactly when (r₀)_i and (r₀)₅ have the same residue modulo four. For the ten-node type there are one or two such coefficients among the four. For the five-node type there are zero or three; for the singleton there are four. The number of zeros of this binary form is 10 in the first two cases (one or two diagonal coefficients), and 6 in the remaining cases (zero, three, or four). These counts, obtained by grouping the sixteen inputs by support, give ε=+1 and −1 respectively, with field counts 8+2ε at target zero and 8−2ε at one.

The full recurrence can now be stated in integer counts. Let H_j(y;ε) count the scalar equation Q/2 plus a homogeneous cubic divisible by two at depth j. Put H₀=1. For odd y and j≥1 the count is (8−2ε)2^{3(j−1)}; for even y at j=1 it is 8+2ε. At j≥2 and even y the smooth part is (7+2ε)2^{3(j−1)}, plus 16 H_(j−2)(y/4;ε) if y is divisible by four. The rescaled cubic remains even, and the origin is the only singular field point.

For k=1 the counts are (16,0). For 2≤k≤5, add n_τ·2^{4(k−2)} for each listed τ matching the target modulo 2^k, where n_τ is the table multiplicity. For k>5 add n_τ·2¹² H_(k−5)((t−τ)/32;ε) for each τ matching modulo 32. In both cases these contributions are in addition to the smooth count above; an odd target has zero total. The formulas recover the zero-target counts and explain why the five-node and one-node charts are indistinguishable modulo sixteen but not modulo thirty-two.

Thus the only local restriction on the targets of the fixed-offset-sum chart at all moduli is evenness when the modulus is even; all allowed targets lift, and the factors can be combined by CRT. This is not a lossless global lift: the required bound on five simultaneous positive tetrahedral indices is still missing. In particular changing from a degree-two Moore cycle to the ten Petersen sign directions explains exactly what separates here, not which positive integer height needles are hit.

## Exact replay

Directly enumerate all four free coordinates through modulus 64 and check the odd-prime base counts. The recurrence explains all higher moduli without enumeration.

```js
const mod=(x,m)=>(x%m+m)%m,inv=(x,m)=>{for(let a=1;a<m;a++)if(mod(x*a,m)===1)return a;throw Error("inverse");};
const count=(m)=>{
 const N=Array(m).fill(0);
 for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++)for(let d=0;d<m;d++)
  N[mod((1+a**3+b**3+c**3+d**3+(-1-a-b-c-d)**3)/3,m)]++;
 return N;
};
const Q=(j,t,eps)=>{
 if(j===0)return 1;
 if(t%2)return ((8-2*eps)*2**(3*(j-1)));
 if(j===1)return 8+2*eps;
 return (7+2*eps)*2**(3*(j-1))+(t%4===0?16*Q(j-2,t/4,eps):0);
};
for(let k=1;k<=6;k++){
 const M=2**k,N=count(M);
 for(let t=0;t<M;t++){
  let a=0;if(k===1)a=t===0?16:0;
  else if(t%2===0){
   a=15*2**(3*(k-1));
   for(const [n,e,c] of [[10,1,0],[5,-1,8*inv(27,M)],[1,-1,8*inv(25,M)]]){
    const r=mod(t-c,M);
    if(k<=5){if(r===0)a+=n*2**(4*(k-2));}
    else if(r%32===0)a+=n*4096*Q(k-5,r/32,e);
   }
  }
  if(a!==N[t])throw Error([k,t,a,N[t]]);
 }
}
if(count(3).join()!=="45,30,6"||count(5).join()!=="200,50,100,150,125")throw Error("odd base");
```
