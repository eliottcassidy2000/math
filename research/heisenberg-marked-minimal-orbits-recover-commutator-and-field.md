# Marked minimum orbits recover the commutator pencil and its field product

The [entire unmarked dyadic exterior homology tower](https://github.com/eliottcassidy2000/math/blob/a633abf3ab85acf1c102bc3ae2f85d45b1142887/research/heisenberg-latin-exterior-homology-towers-still-indistinguishable.md) agrees on the Heisenberg pair even after imposing boundary maps. That group's same formula applies to every field partition of fixed total D: the odd factor always has order N=p^(3D) and exponent p, so the order-polynomial and the parity-dependent reduction rules in the cited proof are unchanged. The [first separating unmarked permutation count](https://github.com/eliottcassidy2000/math/blob/5055512e4dc6c802ff3e3886dc6a00dd026e0800/research/heisenberg-latin-field-partition-first-permutation-gap.md) recovers the partition abstractly. The next question is what a minimum orbit can recover while keeping selected names. Compare the [older marked Frobenius and tensor transports](https://github.com/eliottcassidy2000/abstract-structures/blob/f5815283a906728023faa70ffdd4def04f65271f/affine-line-torsion-gluing/tournament-nerve-frobenius-probes-and-tensor-monodromy.md): stable ranks are not substitutes for the named glue.

## One packet, and what it retains

Fix an odd prime p and the single-field model G=UT₃(F_(p^d)), d≥2. Let V=G/Z(G) and W=Z(G) as **named additive vector spaces** over F_p (not as field spaces a priori). The bracket b:∧²V→W is the field determinant. A packet is indexed by a projective center functional [ℓ]∈P(W*) and lists, in the named V, the images of all subgroups H of index p^(d+1) with H∩W=ker ℓ. This is a deterministic list, not one yes/no measurement or one action. It discards all multiplicities of equal images.

By the earlier stabilizer theorem, this packet consists of exactly the Lagrangian subspaces of the nondegenerate alternating form f_ℓ=ℓb. Read `f_ℓ(x,y)=0` exactly when x and y lie together in a listed subspace: any isotropic span extends to a Lagrangian by symplectic reduction. Thus one packet recovers f_ℓ projectively. To see uniqueness, two nondegenerate forms having the same zeros at each x must have proportional covectors in the second variable. For independent x and x′ these covectors for the first form are independent; linearity at x+x′ forces the proportionality constants to agree. Dependent nonzero x also have the same constant by scaling. The whole form is therefore fixed up to one nonzero scalar.

## Sharp number of packets for the named pencil

Read [ℓ₁],…,[ℓ_d] for a basis of W*, then [ℓ₁+⋯+ℓ_d]. The basis reads give d projective forms. They are linearly independent because b is onto, so the last read determines their relative coefficients uniquely up to one common nonzero multiplier. The entire bracket b on the fixed V,W is now known up to that scalar. One extra exact nonzero bracket coordinate fixes it.

No strategy restricted to at most d packets can do this in general, even adaptively. On its transcript the queried lines either span properly (choose a nonscalar automorphism of W* that fixes their span pointwise), or are a basis (scale one coordinate by a different element of F_p^×). With no queried lines any nonscalar map works. Compose b with the dual automorphism of W. This is still a single-field Heisenberg bracket, by transporting the center identification; it gives exactly the same *sets* of named subspaces at all queried lines but is not globally proportional to b. This is a lower bound for the **named** problem, not for distinguishing abstract isomorphism classes: the two re-markings are isomorphic when names can change. The odd prime hypothesis matters for the independent-basis scaling lower bound.

## Multiplication, without inheriting the old field labels

Choose x₀,y₀∈V with e=b(x₀,y₀)≠0. Within the reconstructed pencil let U=ker b(x₀,−), T=ker b(y₀,−). These are d-dimensional over F_p. Identify U with W by x↦b(x,y₀), and T with W by y↦b(x₀,y). For a,b′∈W take their preimages x,y and set `a·b′=b(x,y)`. In a model field coordinate with x=αx₀ and y=βy₀, the new multiplication is `(αe)·(βe)=αβe`, with identity e. Replacing the reconstructed bracket by a common scalar changes the W-coordinates by that scalar and gives an isomorphic field operation. This reconstructs a field product *up to the stated coordinate choices*. It does not canonically choose x₀,y₀, an embedding, or a global arithmetic shtuka. It also does not commute with forgetting the names in V: the unmarked packet counts for each nonzero ℓ are identical even though their orthogonality relations differ.

The replay uses p=3,d=2. It recovers the zero relations for all 26,244 vector-pair/form tests from the four packets of forty planes and checks all 81 field products. This is not a search through unspecified unlabeled tournaments.

```js
const p=3,D=4,mod=x=>(x%p+p)%p;
const word=n=>Array.from({length:D},(_,i)=>Math.floor(n/p**i)%p);
const pack=w=>w.reduce((n,x,i)=>n+x*p**i,0);
const mult=([a,b],[c,d])=>[mod(a*c+2*b*d),mod(a*d+b*c)];
const sub=(a,b)=>a.map((x,i)=>mod(x-b[i]));
const bracket=(v,w)=>sub(mult(v.slice(0,2),w.slice(2)),mult(w.slice(0,2),v.slice(2)));
const forms=[[1,0],[0,1],[1,1],[1,2]], V=Array.from({length:p**D},(_,i)=>word(i));let n=0;
for(let L of forms){const f=(v,w)=>mod(bracket(v,w).reduce((t,x,i)=>t+x*L[i],0));let planes=new Set();for(let i=1;i<V.length;i++)for(let j=i+1;j<V.length;j++){let v=V[i],w=V[j];if(pack(v.map(x=>mod(2*x)))===j||f(v,w))continue;let S=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)S.push(pack(v.map((x,k)=>mod(a*x+b*w[k]))));planes.add(S.sort((a,b)=>a-b).join(","));}if(planes.size!==40)throw Error("planes");const pairs=new Set();for(const P of planes){const S=P.split(",").map(Number);for(let i of S)for(let j of S)pairs.add(i*V.length+j);}
for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++){if(pairs.has(i*V.length+j)!==(f(V[i],V[j])===0))throw Error("orthogonality");n++;}}
let vals=0;
for(let a=0;a<9;a++)for(let b=0;b<9;b++){const x=word(a).slice(0,2),y=word(b).slice(0,2);if(bracket([...x,0,0],[0,0,...y]).join()!==mult(x,y).join())throw Error("field product");vals++;}
console.log({n,vals});
```
