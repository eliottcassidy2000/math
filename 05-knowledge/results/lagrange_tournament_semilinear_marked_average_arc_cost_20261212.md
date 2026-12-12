# Exact tournament symmetry cost after k independent geometric marks

2026-12-12 · Lagrange · Affine reconstruction, semilinear stabilizers, tournament orbits

[Hadamard's marking theorem](https://github.com/eliottcassidy2000/math/commit/0102e1e9c2632a6e5fc56454dc064b465822def8) asks how many marks kill the recovered symmetry. Instead keep k independent point marks and measure how much of the remaining symmetry any tournament can retain *on average*. This refines the [unmarked plane cost](https://github.com/eliottcassidy2000/math/commit/f124eb8fc3d27c48fc150eb9433f86a72a21016c) and separates the last Frobenius ambiguity from the linear one.

Let q=pᵉ, Q=qⁿ, e=2ᵗu with u odd. Use the Q−1 nonzero vectors of Fqⁿ. Fix k independent vectors pointwise in ΓL(n,q), and compare a tournament with its transported copy under a uniform random element of the stabilizer. No cuts or global converse are allowed here. The exact minimum expected number of arc disagreements is
```
[(Q−q^k)(Q−q^(k+1)+R_k) + q^k−p^(ku)]/4,    0≤k<n,
 R_k = q^k − [p=2] + Σ_(0≤a<t) [p^(2^a u(k+1)) − [p odd]].
```
At k=n the first product is zero, leaving (Q−p^(nu))/4. In the order-80 plane with q=9 and n=2 the sequence for k=0,1,2 is **1500, 307.5, 18**. A further generating-field mark kills the remaining Frobenius and drops the cost to zero. Over any field of odd extension degree, a full basis already has zero average cost even when its residual Frobenius group is nontrivial.

## Which pairs are reversible?

For any finite vertex permutation group, call a pair reversible if a group element exchanges its two endpoints. Every such pair contributes exactly 1/2 to the mean for every possible tournament, by pairing the transports with an endpoint swap. On a nonreversible pair orbit one can orient the entire orbit consistently. Hence the best expected error is one fourth the number of ordered reversible pairs.

Put W=span of the k marked vectors and make them the first k coordinates. The group acts on W by simultaneous coordinatewise Frobenius. Both endpoints in W can be exchanged iff they are antipodes in an even Frobenius orbit. Points in odd orbits are exactly F_(pᵘ)^k, giving q^k−p^(ku) ordered reversible pairs there (zero is absent from either count and cancels). A pair with exactly one endpoint in W is never exchangeable.

Now fix x outside W. If the images of x,y in V/W are independent, a linear map fixing W can exchange them. There are Q−q^(k+1) choices of such a y. Otherwise write y=ax+w with a∈Fq× and w∈W. A semilinear map with field part σ that fixes the marks and exchanges x,y exists exactly when
```
σ(a)=a⁻¹,     σ(w)=−a⁻¹w .
```
Necessity follows by applying the map to y=ax+w. Sufficiency follows by prescribing the map on a basis consisting of the marked vectors and x, then extending to a basis of V. Exclude (1,0), which gives y=x.

## Exact count of the dependent pairs

On pairs (a,w), let ι(a,w)=(a⁻¹,−a⁻¹w), an involution commuting with field Frobenius. It has q^k+1 fixed pairs if p is odd, q^k if p=2. For nonfixed pairs, being sent to the involute by some Frobenius step means that the Frobenius cycle is even and the involute occurs halfway around it. Write that half-length as 2^a v with v|u and a<t. Replacing v by u multiplies the step by an odd integer, so every such pair occurs in one of the tests σ^(2^a u)=ι. Off the fixed locus of ι these tests are disjoint: raising a smaller tested step to a larger one is an even power, so it would fix the pair.

For d=2^a u, the test has p^d+1 choices of a (the norm-one group for the quadratic subfield extension). For each choice, the scalar equation σ^d(w_i)=−a⁻¹w_i has p^d solutions. One proof: its multiplier has norm one from Fq to F_(pᵈ), as an even number of factors alternate a and a⁻¹; cyclicity of Fq× makes it a (p^d−1)-st power. The nonzero solutions form a coset of F_(pᵈ)×, plus zero. Thus the test contains (p^d+1)p^(dk) pairs. Its intersection with Fix(ι) is exactly the fixed involution pairs over F_(pᵈ), which number p^(dk)+[p odd]. Subtract these, add the full fixed locus, and remove the equality case (1,0). This gives R_k and the result.

This is for independently marked point vectors, not an optimization over arbitrary mixed point and hyperplane marks. The derivation concerns the group recovered by the incidence graph, not permutations that respect clock coordinates.

## Exact replay

Check the dependent-pair formula over nine fields for each of k=0,1,2, using literal field products and testing every Frobenius power.

```js
const fields=[[2,[0,1]],[3,[0,1]],[2,[1,1,1]],[2,[1,1,0,1]],[3,[1,0,1]],[2,[1,1,0,0,1]],[5,[2,0,1]],[3,[1,2,0,1]],[2,[1,1,0,0,0,0,1]]];
function check(p,F,k){
 const e=F.length-1,q=p**e,mod=x=>(x%p+p)%p;
 const digs=a=>Array.from({length:e},(_,i)=>Math.floor(a/p**i)%p);
 const from=a=>a.reduce((s,x,i)=>s+x*p**i,0);
 function mul(a,b){
  const A=digs(a),B=digs(b),C=Array(2*e-1).fill(0);
  A.forEach((x,i)=>B.forEach((y,j)=>C[i+j]=mod(C[i+j]+x*y)));
  for(let i=C.length-1;i>=e;i--)for(let j=0,x=C[i];j<=e;j++)C[i-e+j]=mod(C[i-e+j]-x*F[j]);
  return from(C.slice(0,e));
 }
 const neg=a=>from(digs(a).map(x=>mod(-x)));
 const pow=(a,n)=>{let z=1;while(n){if(n&1)z=mul(z,a);n>>=1;a=mul(a,a);}return z;};
 const fp=Array.from({length:e},(_,j)=>Array.from({length:q},(_,x)=>pow(x,p**j)));
 let actual=0;
 for(let a=1;a<q;a++){
  const inv=pow(a,q-2),s=neg(inv);
  for(let w=0;w<q**k;w++){
   if(a===1&&w===0)continue;
   const W=Array.from({length:k},(_,i)=>Math.floor(w/q**i)%q);
   if(fp.some(F=>F[a]===inv&&W.every(x=>F[x]===mul(s,x))))actual++;
  }
 }
 let u=e,t=0;while(u%2===0){u/=2;t++;}
 let expected=q**k-Number(p===2);
 for(let i=0;i<t;i++)expected+=p**(2**i*u*(k+1))-Number(p!==2);
 if(actual!==expected)throw Error([p,q,k,actual,expected]);
 return actual;
}
const results=fields.flatMap(([p,F])=>[0,1,2].map(k=>check(p,F,k)));
if(results.length!==27 || results[13]!==17)throw Error("audit");
```
