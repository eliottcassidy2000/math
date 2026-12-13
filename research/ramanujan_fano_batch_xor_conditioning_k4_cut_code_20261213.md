# Adding batches in the Fano address chart: exact loss and the local K4 repair

**Atlas starting points.** [Riemann's binary XOR correction](https://github.com/eliottcassidy2000/abstract-structures/commit/572c016c8c3e7e0ea2a55775d12e267cde198241) identifies the correction as the alternating determinant covector. The [seven-versus-fourteen coordinate card](https://github.com/eliottcassidy2000/abstract-structures/blob/23c2a3efbd29c364442a2164bdef22b15be20dd2/abstract-concepts/farey-fano-registers-tiling-cube-equivariance-gap.md) says the address chart itself does not split equivariantly. This note separates a binary correction from a batch correction.

Let U = F₂³ and J(x,y)(z) = det(x,y,z). An input address has coordinates (x_i,λ_i) in the split register U ⊕ U*. Let s be the sum of the vector marks. The raw XOR decodes to `(s, sum λ_i + C)`, where
```
C = sum_{i<j} J(x_i,x_j).
```
The formula follows by induction using bilinearity and the binary atlas identity. When merging two streaming batches, add both saved corrections and add J of the batches' two vector sums. This is an exact correction register, not a linear seven-position encoding of the original Farey obstruction group.

## Three inputs are enough to lose the whole correction

For a pair and fixed s, C = J(x₁,s) lies in the two-dimensional annihilator of s, or vanishes if s=0. For three inputs put u=x₁+x₂ and x₃=s+u. Then C=J(u,x₁+s). **For any s and any covector η**, this can equal η. For η nonzero, pick any nonzero u in its kernel, and solve for x₁ using the surjection v ↦ J(u,v) onto that kernel plane in U*. For η=0 choose u=0. Add zero vector marks for longer batches. In every case the λ_i can be chosen with any prescribed sum, so *every one of the eight corrections occurs for every fixed raw XOR*, not merely for each s. Therefore **three extra bits are necessary and sufficient for all arities m≥3**, including s=0. The bit count applies to exact decoding of arbitrary addresses, not to a probabilistic decoder allowed to err.

## Six permutable positions when the nonzero vector sum is marked

With a fixed nonzero s, the subgroup fixing s acts as the full affine permutation group S₄ on A_s = {v in U*: v(s)=1}; the difference space of this affine four-set is the annihilator of s. Put six positions on the edges of the complete graph on A_s. Send a correction e with e(s)=1 to the three-edge star at the vertex e. Send a nonzero e with e(s)=0 to the cut obtained by XORing two stars at a,a+e. This is independent of a (complementing a two-vertex shore does not change its cut). Together with zero, these are the eight cuts of K₄. The map is linear because the only linear relation on the four vertices of A_s, viewed as vectors, is the sum of all four, and the four stars have exactly the same relation. This is equivariant even as a *family* over all marked nonzero s, without choosing a basis of the plane.

It is also sharp for **arbitrary** injective encodings when the group may only permute positions. If S₄ acts faithfully on at most five positions, it must have a four-point orbit: any action on at most three points kills the normal Klein four, and size five is not an orbit. Thus the other positions, if any, are fixed. The resulting subset space has no orbit of size three (on the four active positions the orbit sizes are 1,4,6,4,1), but the nonzero annihilator has three covectors in one orbit. This makes six positions necessary. For s=0 the stabilizer is the whole GL₃(2); its prime-order seven element acts nontrivially on the correction space and cannot permute fewer than seven positions. Evaluation on the seven Fano points attains seven. The marked K₄ cut code is not the separate order-four tournament fiber.

## Exact distribution under independent uniform inputs

For a test vector z≠0, put coordinates on U/⟨z⟩, writing each projected mark as (a_i,b_i). The exponent C(z) is the bilinear form aᵀ(I+11ᵀ)b over F₂. The averaging step is the same orthogonality mechanism as the atlas's [earlier vertex-cube quadratic Walsh law](https://github.com/eliottcassidy2000/math/blob/e8833192b7f9ebd044c13a1805ad6cdae78e747d/01-canon/theorems/THM-5127-heat-flow-reading-of-the-w-polynomial-tilted-ensemble-mean-and-the-mod-four-quadratic-form-law-of-a-vertex-cube.md), but the matrix here is an explicit deterministic one. Conditional on s with projected coordinates (A,B), eliminate the last a_i,b_i. With k=m−1 the exponent is now
```
aᵀ(I_k+11ᵀ)b + B aᵀ1 + A 1ᵀb.
```
For even k the matrix is invertible and fixes 1. Translating a by A1 and b by B1 removes the linear terms with constant AB·k=0. For odd k the kernel is span(1): the mean vanishes unless A=B=0, when the rank is k−1. Character orthogonality therefore gives the following complete conditional law for m≥2:

- **Odd m:** put ρ=2^(−(m−1)). Given any s, P(C=e) = (1+7ρ)/8 if e=0, and (1−ρ)/8 otherwise.
- **Even m, s=0:** the same formula with ρ=2^(−(m−2)).
- **Even m, s≠0:** P(C=e) = (1+ρ·(−1)^{e(s)})/8 with ρ=2^(−(m−2)).

The formulas hold conditional on the entire observed raw XOR as well: the independent uniform sum of the λ_i hides C equally for every raw covector. The unconditional probability raw XOR is already correct is `(1+7·2^(−2 floor(m/2)))/8`. It is 11/32 for two or three inputs, but the conditional support has already grown from four to eight at arity three. This explains why the same scalar success rate does not supply the same repair budget. No claim is made about keeping Farey matching moves or producing Chan–Pak counts.

## Exact replay
```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n}, dot=(a,b)=>pop(a&b)%2;
const U=[0,1,2,3,4,5,6,7];
const J=(a,b)=>{if(!a||!b||a===b)return 0;return U.find(c=>c&&dot(a,c)===0&&dot(b,c)===0);};
const test=(x,d)=>{if(!x)throw Error(d)};
let D=Array(64).fill(0n);D[0]=1n;let checks=0;
for(let m=1;m<=24;m++){
 const E=Array(64).fill(0n);
 for(const s of U)for(const e of U)for(const u of U)E[((s^u)<<3)|(e^J(s,u))]+=D[(s<<3)|e];
 D=E;const N=8n**BigInt(m-1);
 for(const s of U)for(const e of U){
  let adjust=0n;
  for(const z of U.slice(1)){
   let c=m%2?N/(2n**BigInt(m-1)):(!s||s===z)?N/(2n**BigInt(m-2)):0n;
   adjust+=dot(e,z)?-c:c;
  }
  test(8n*D[(s<<3)|e]===N+adjust,'conditional law '+[m,s,e]);checks++;
 }
}
const mul=(cols,x)=>cols.reduce((v,a,i)=>v^(x>>i&1?a:0),0);
const G=[];for(const a of U.slice(1))for(const b of U.slice(1))for(const c of U.slice(1)){const T=[a,b,c];if(new Set(U.map(x=>mul(T,x))).size===8)G.push(T)}
test(G.length===168,'GL');let permChecks=0;
for(const s of U.slice(1)){
 const A=U.filter(a=>dot(a,s)===1), E=A.flatMap((a,i)=>A.slice(i+1).map(b=>[a,b]));
 const enc=e=>E.map(([a,b])=>e===a||e===b?1:0).reduce((z,u,i)=>z|u<<i,0);
 const L=e=>e===0?0:dot(e,s)?enc(e):enc(A[0])^enc(A[0]^e);
 test(new Set(U.map(L)).size===8,'six positions');
 for(const e of U)for(const f of U)test((L(e)^L(f))===L(e^f),'linear');
 for(const T of G)if(mul(T,s)===s){
  const J=a=>U.find(b=>U.every(x=>dot(a,x)===dot(b,mul(T,x))));
  for(const e of U){
   let moved=0;E.forEach(([a,b],i)=>{if(L(e)>>i&1){let j=E.findIndex(([u,v])=>u===J(a)&&v===J(b)||u===J(b)&&v===J(a));moved|=1<<j}});
   test(moved===L(J(e)),'six position equivariance');permChecks++;
  }
 }
}
console.log({conditionalCells:checks,permutationChecks:permChecks});```
