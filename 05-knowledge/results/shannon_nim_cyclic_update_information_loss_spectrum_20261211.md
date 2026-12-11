# Cyclic Nim updates can lose exactly any number of bits, even when reversible

The [coin-turning Nim tensor](nim_8x8_tartan_tournament_and_fractran_20261211.md) reads a binary tensor in d≥2 lanes by the linear map L(a₁⊗⋯⊗a_d)=a₁⋯a_d in the Nim field K. Write n=[K:F₂], a power of two. The [exact descent test](https://github.com/eliottcassidy2000/math/commit/d85c17c988e869773aba98d2c74ba99fbf76d598) asks whether the old Nim value determines the new one. Here the finer question is how many bits a new observer has to supply when it does not.

For any F₂-linear update T and a uniform binary tensor, put

    δ(T) = dim_F₂ L(T ker L).

Given any old value, the new value is uniform on a translate of this subspace, hence on exactly 2^δ values. The optimal prediction probability is 2^(−δ), and exactly δ further binary reports suffice and are necessary for an exact decoder. Indeed deterministic fibres of L are cosets of ker L, and applying LT gives equal-sized preimages within the displayed translate. A basis of its dual supplies the δ sufficient linear reads.

## A sharp independence test for separable updates

If T=C₁⊗⋯⊗C_d and at least one lane map is singular, the new Nim value is independent of the old. To see it, choose a nonzero vector killed by a singular lane; fix that lane and all but one other at nonzero inputs. Varying the last lane gives every old Nim value while all those tensors lie in ker T. Thus L(ker T)=K, which makes every old value equally likely over each fibre of LT. The new Nim value is uniform on the F₂-span of all products of vectors in the lane images, because pure tensors span the full input space.

If two image dimensions sum to more than n and the other lane maps are nonzero, that product span is K. Otherwise there would be a nonzero trace functional Tr(λ·) killing all products, forcing one image subspace into the orthogonal complement of the other for the nondegenerate pairing Tr(λuv). This is impossible by the dimension bound. Consequently cyclic Rule 90 applied on both lanes gives **all n new bits independent of the old** at widths n≥8: its polynomial is a unit times (ρ+1)², so the image has dimension n−2. At width four the image is 5·F₄ inside F₁₆ (span of the bit words 5,10), and the exact new entropy is two bits. Here ρ denotes raw cyclic rotation, not a Nim field automorphism.

For two arbitrary lane maps there is also an explicit formula. Write their unique linearized expansions as C(a)=Σ c_i a^(2^i), D(b)=Σ d_i b^(2^i), with i mod n. The twisted contractions L_t of a tensor are given by L_t(a⊗b)=a b^(2^t). Collectively L_t form a K-linear isomorphism onto K^n: for a basis of the second lane this is a Moore matrix, whose row relation would be a nonzero polynomial of degree <2^n vanishing on the whole field. Then

    L((C⊗D)X)=Σ_t E_t(L_t(X)),
    E_t(z)=Σ_i c_i d_(i+t) z^(2^i),
    δ(C⊗D)=dim_F₂ Σ_(t≠0) im E_t.

For example, retaining an identity lane and applying any nonzero raw cyclic linear map other than identity to the other lane loses all n bits. Such a map cannot be field multiplication: commuting with ρ forces a nonzero field multiplication to fix the unique nonzero raw rotation-invariant word J, hence to be identity. Thus a nonzero off-diagonal linearized coefficient exists and its corresponding E_t is a nonzero single Frobenius monomial, hence onto.

## Every intermediate entropy occurs for a reversible coupled convolution

Let Π=Σ_(i=0..n−1) ρ^i be the cyclic rank-one operator that sends a word to its bit parity times the nonzero all-ones word J. Then Π²=0 because n is even. For 1≤k≤n use the coupled cyclic operator

    T_k=I + Π⊗⋯⊗Π⊗(ρ+1)^(n−k)

with d−1 copies of Π. The added operator A is square-zero, so T_k is its own inverse. On ker L, the identity contributes no change, so δ(T_k)=δ(A). The separate-lane independence result gives δ(A)=dim im(LA). Its output span is J^(d−1) times the image of (ρ+1)^(n−k), of dimension k: the raw cyclic module is F₂[z]/(z^n), z=ρ+1. Thus every k=1,…,n is achieved by an involutive cyclic convolution. The identity realizes k=0. This distinguishes exact descent, one hidden bit, and total loss, without leaving reversible linear updates.

The exact replay tests two-lane kernel ranks at widths four, eight and sixteen and every intermediate value there. This is a uniform-board information theorem, not a claim about the distinguished Rule 30 seed or preservation of individual legal game turns.

```js
function prod(a,b,k){
 if(!k)return a&b;
 const s=2**(k-1),h=2**s,mask=h-1;
 const A=a&mask,B=a>>s,C=b&mask,D=b>>s,q=prod(B,D,k-1);
 return (prod(A,C,k-1)^prod(q,h>>1,k-1))+( (prod(A,D,k-1)^prod(B,C,k-1)^q)<<s);
}
const rank=(xs,m)=>{
 const p=Array(m).fill(0);let r=0;
 for(let x of xs)while(x){const i=31-Math.clz32(x);if(p[i])x^=p[i];else{p[i]=x;r++;break;}}
 return r;
};
function tests(k){
 const m=2**k,Q=2**m,J=Q-1,B=Array.from({length:m},(_,i)=>2**i);
 const rot=x=>(2*x%Q)+(x>=Q/2?1:0), Z=x=>x^rot(x);
 const pw=(T,d,x)=>{while(d-->0)x=T(x);return x;};
 const C=x=>rot(x)^pw(rot,m-1,x);
 function readRank(U){
  const out=B.flatMap(a=>B.map(b=>U(a,b)));
  const leak=B.flatMap(a=>B.map(b=>U(a,b)^U(1,prod(a,b,k))));
  return [rank(out,m),rank(leak,m)];
 }
 const q=readRank((a,b)=>prod(C(a),C(b),k));
 const rotBoth=readRank((a,b)=>prod(rot(a),rot(b),k));
 const one=readRank((a,b)=>prod(rot(a),b,k));
 if(one[1]!==m||q[0]!==q[1])throw Error([m,q,one]);
 if(m>=8&&q[1]!==m)throw Error("Rule90");
 let reached=[];
 for(let d=1;d<=m;d++){
  const P=x=>{let z=0;for(;x;x&=x-1)z^=J;return z;},A=x=>pw(Z,m-d,x);
  const v=readRank((a,b)=>prod(a,b,k)^prod(P(a),A(b),k));
  if(v[1]!==d||rank(B.map(A),m)!==d)throw Error([m,d,v]);
  if(B.flatMap(a=>B.map(b=>prod(P(P(a)),A(A(b)),k))).some(Boolean))throw Error("involution");
  reached.push(v[1]);
 }
 return {m,rule90:q,rotBoth,one,reached};
}
for(const k of [2,3,4])console.log(tests(k));
```
