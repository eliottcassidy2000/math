# An exact tolerance and precision budget for the infinite squarefree mark

Fix odd p, b=−2 and G=∏_(r odd prime)(Z/r)^×. In [Gauss's norm-limit theorem](https://github.com/eliottcassidy2000/math/commit/8d1f72bd77c3b4a3ea9a0f86d6c76dee9294eedd), the module C=Z_p[[G]]/([b]−b) has no nonzero finite-rank continuous equivariant map while acting by the full deck, or even an open subgroup. Euler's sparse coherent lock restores one unit character. The following is an exact enlargement of that repair, giving the observation cost as bounded p-torsion is returned to the deck. This does not manufacture the separate noninvertible Frobenius arm.

Choose any infinite set S of witness primes for which j_r=v_p(ord_r b) is unbounded (Euler's sparse set is enough). Such a set can be taken arbitrarily sparse by the cyclotomic order witnesses. For r∈S let P_r be the p-Sylow of its deck, P=∏_(r∈S)P_r, and B the product of all other factors in G: all prime-to-p parts and the unrestricted p-parts outside S. Include the tame factor at conductor r=p in B. Let b_P and b_B be the parts of b. The procyclic H=closure of <b_P> is Z_p, with t mapping to b_P^t.

For integer h≥0 put
```
    D_h = ( H · P[p^h] ) × B.
```
H meets P[p^h] trivially: its only p-power torsion element is the identity. The multiplication from their product is a homeomorphism onto its compact image. Thus D_h allows independent order-≤p^h jitter at *every* locked coordinate, while leaving all the unselected coordinates free. Write b=ω(b)⟨b⟩ in Z_p^×. On b_P^t u ∈ H·P[p^h] set its character to ⟨b⟩^t, ignoring u. On B apply the Teichmüller character of its coordinate at conductor p. Together these give χ_h:D_h→Z_p^× with χ_h(b)=b. The characters agree under inclusions D_h⊂D_(h+1).

Every χ_h yields a genuine continuous rank-one quotient of C as a D_h-module. A direct proof is to choose a continuous section s of G→G/D_h with s(D_h)=1. For this countable profinite product a section is obtained by a sequence of compatible choices on finite quotient partitions: lift a child representative to any representative of its coset and adjust it by D_h to match the previously chosen parent residue. Then f(g)=χ_h(g / s(gD_h)) is continuous and D_h-equivariant and has f(1)=1. Integrating f against the completed group ring is Z_p-linear, kills ([b]−b) by equivariance and maps the identity element to 1. It is therefore the stated quotient. The section and rank-one quotient map can be noncanonical, but χ_h and the precision cost below do not depend on the section.

## Exact finite-read precision

Put β=v_p(b^(p−1)−1), so v_p(⟨b⟩^t−1)=β+v_p(t) for nonzero t∈Z_p (LTE and continuity). For a finite observation bank F⊂S put J=max_{r∈F}j_r, with J=0 for an empty bank. For the p-primary character alone the exact condition for recovering it modulo p^a from that bank, for a>β, is
```
                  J ≥ h+a−β.
```
If a≤β the principal-unit character is trivial modulo p^a, so no observation is needed. The tame character can separately be read at the p coordinate. The rule is independent of how much p-power order the entire deck at r has beyond the order of b.

Indeed H-elements b_P^t and b_P^(t') can be made identical on F by adjusting bounded jitter iff the difference b_P^(t−t') has order ≤p^h on every coordinate in F. This is exactly the congruence t≡t' mod p^((J−h)_+). Thus an adversary can hide exactly the exponent precision that LTE turns into the displayed threshold; the same calculation proves sufficiency. E.g. at p=3, β=1, and with h=1, a root-order-9 prime such as 19 suffices modulo 9 but not modulo 27; order 27 at 87211 suffices modulo 27.

Finally D_h is closed and the union of the D_h is dense in G, since it contains the finite-support p-primary elements and all of B. For each fixed a>β there is no continuous extension of the compatible χ_h mod p^a to G. In fact any prescribed finite bank becomes unable to distinguish b_P from an element of bounded torsion once h≥J, although their pro-p characters mod p^a differ. Thus the rank-one repair works with arbitrarily large bounded error allowance, but no uniform finite bank survives forgetting the bound. This is a concrete joint-marking budget, not an assertion of finite-rank absolute geometry.

## Replay at p=3

```js
const ord=r=>{let n=0,x=1;do{x=(r-2)*x%r;n++;}while(x!==1);return n;};
if(ord(19)!==9||ord(87211)!==27)throw Error("orders");
for(let j=1;j<=7;j++)for(let h=0;h<=8;h++){
 const p=3,m=p**j,seen=new Map(),bound=p**Math.max(j-h,0);
 const tameFreeReturn=BigInt(-2), mod=3n**9n;
 for(let t=0;t<m;t++){
  const mark=t%bound;
  const val=(t===0?1n:(tameFreeReturn**BigInt(t)%mod+mod)%mod);
  for(let a=1;a<=9;a++){
   const q=3n**BigInt(a),key=a+":"+mark,value=val%q;
   if(!seen.has(key))seen.set(key,new Set());
   seen.get(key).add(value);
  }
 }
 // Finite replay of exponent residues; the infinite lift criterion uses
 // the extra representatives t+bound as well, even when bound=m.
 for(let a=2;a<=9;a++){
  const clash=(tameFreeReturn**BigInt(bound)-1n)%(3n**BigInt(a))!==0n;
  if(clash!==(Math.max(j-h,0)+1<a))throw Error([j,h,a]);
 }
}
```
