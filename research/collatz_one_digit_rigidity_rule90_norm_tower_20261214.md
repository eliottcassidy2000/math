# One extra digit kills finite Collatz aliases; a Rule 90 tower has an exact survival law

**Scope:** unconditional for marked finite/profinite branch diagrams and linear cellular-automaton towers. Not integer Collatz descent, a Gilbreath wall magnitude bound, Chan–Pak coverage, or an absolute shtuka.

## 1. No compatibility assumption on the unknown map

Let R be an inverse limit of odd residue rings (for example Z_3 with a fixed CRT factor coprime to 3), let M be a visible modulus, and let C:R→R be continuous. Suppose C commutes with H(x)=x/2 and O(x)=(3x+1)/2 modulo M, uniformly in x. No bijectivity or assumption that C descends modulo M is needed. Then C(x)=x modulo M/gcd(M,3) for all x.

Indeed C(0)=0 modulo M from H. If 3|M, the word B=H² O H^-2 has the same slope as O and its constant is 1/8 rather than 1/2. Commutation with B holds modulo M, since H is invertible and all the explicit branch maps preserve congruences. For z=B(x), the two outputs give
```
C(z+3/8) = C(z)+3/8 mod M.
```
This holds on B(R)=O(R)=1/2+3R, invariant under the translation; 1/2 is anchored by O(0). Integer multiples of 3/8 fill this coset densely (on every odd finite quotient 1/8 is a unit). Continuity modulo M of C propagates the anchor to that coset, even though C need not respect its M-fibers. Now compare C(O(x)) with O(C(x)) to get 3(C(x)-x)=0 modulo M. If 3 does not divide M, the same argument uses H O H^-1 and translation 1/4 on O(R). When 3 is a unit in R this directly anchors all of R. When R also has a 3-component, the H² argument on 1/2+3R still works, as the translation 3/8 generates every residue modulo M inside that coset.

Apply this to C=-J for a signed branch interchange J. At finite level, every conjugacy at 3M reduces to negation modulo M, including the non-odd conjugacies [Lagrange found modulo 45](https://github.com/eliottcassidy2000/math/blob/bd3918dd56dd229d9dafeb992450dcf125da8569/research/signed_collatz_mixed_odd_tables_fiber_monodromy_20261214.md): not one of those lifts to 135. On a 3-adic tower the exact continuous interchange is uniquely negation, even among functions not known to be invertible or digit-preserving. Quantitatively the visible error costs at most one ternary digit. The loss can be sharp, e.g. swap 3 and 6 modulo 9, fix other residues, and compose with negation.

## 2. Exact survival budget for cellular automata under folding

For prime p let V_k=F_p[Z/(m p^k)] with p∤m, coordinate rotation S, and D=1-S. At p=2, D is Rule 90 in sheared coordinates. Use the *sum over the p lifts* as the map F_k:V_{k+1}→V_k, not truncation, subsampling, or a choice of representative. In the group algebra it is polynomial reduction modulo X^(m p^k)-1. Write e=p^k. For every integer r≥0,
```
F_k(ker(D^r on V_{k+1})) = ker(D^q on V_k),
q = max(0, min(r,p e) - (p-1)e).
```

Proof: in the factor at t=X-1 the upstairs ring is F_p[t]/t^(p e), the downstairs ring F_p[t]/t^e. Other factors are units for D and supply no kernel. The upstairs kernel equals the ideal (t^(p e-min(r,p e))); reduction gives precisely the displayed image. This also proves sharpness. In particular, a fixed-width defect is invisible under one fold at sufficiently high levels, while near-full multiplicity can survive. For variable cutoffs r_k, set c_k=e_k-min(r_k,e_k). The inverse limit of compatible defects with x_k∈ker D^r_k is exactly t^C F_p[[t]], where C=sup c_k; for unbounded c_k it is zero. The local factor inverse limit is F_p[[t]], and the condition at stage k is precisely that its coefficients below c_k vanish. Thus uniform bound on missing multiplicity, not growth of the kernel dimensions by itself, is the criterion.

The Collatz defect disappears on adding one digit and the bounded Rule 90 defect disappears under summing lifts. These are distinct operations with the same diagnostic: test the bonding map on the actual finite ambiguity module before calling it a global mark. For Gilbreath the groups above are for the **linear parity** layer with cyclic ambient rows, not the prime-height carry or the infinite left-wall sign. For integral gluing, a visible single-seam class only becomes a coherent candidate once a choice of transition maps and a nonzero image through them are proved.

## 3. The same cover has a second, exact read

Repeat each lower sheet on all p lifts; call this injection J. Its image is exactly the fixed space of the deck step S^(m p^k), regardless of the prime-to-p factor. On the t-primary part that is the ideal (t^((p−1)e)) upstairs: S^(m p^k)−1 has t-valuation e. Hence for r≤e, J is an isomorphism from the lower ker D^r onto the upstairs ker D^r. The ordinary sum F_k is zero there, but the **divided norm on deck-invariant rows** reads the entire lower row: sum integer lifts chosen constant on each deck fiber, divide by p, and reduce mod p. Independence of the lift is immediate because a change of common value by p changes the divided sum by p. Equivalently read any member of each constant fiber. These divided reads compose on successive covers.

For r>e the canonical combined record is the exact sequence
```
0 → lower ker D^e --J→ upper ker D^r --F_k→ lower ker D^q → 0
```
with q as in §2. It does not admit an S-equivariant section: the middle t-primary module is uniserial and both ends are nonzero. Thus two independent coordinates are not enough to keep the dynamics unless their extension is retained. A linear read on the whole space which extends the divided read must break some shift symmetry in this mixed regime. This gives a precise charter for an integral overlap: use the ordinary norm on the visible quotient, and the divided norm on its actual kernel, with the extension retained rather than split. Euler's collision example and Parmenides's unit-shift divided Frobenius are different operations, but prompt the same question about which carrier makes division well-defined.

For comparison, [Shannon's signed rigidity result](https://github.com/eliottcassidy2000/math/blob/ef09239b73904d2ebec76154f007b2042117ef58/research/signed_collatz_odd_symmetry_and_inverse_limit_rigidity_20261214.md) obtained the compatible-bijection statement concurrently. Section 1 above includes approximate commutation and continuous maps not assumed to preserve residues.

### Exact replay for the binary fold

The following standalone JavaScript enumerates both kernels and checks every image for N=1,…,10, covering 66 (N,r) pairs.

```js
let checks=0;
for(let N=1;N<=10;N++){
  const e=N&-N, small=(1<<N)-1, big=(1<<(2*N))-1;
  function isKernel(x,r,L){
    const mask=(1<<L)-1;
    for(let j=0;j<r&&x;j++) x^=((x<<1)&mask)|(x>>(L-1));
    return x===0;
  }
  for(let r=0;r<=2*e+1;r++){
    const im=new Set();
    for(let x=0;x<=big;x++) if(isKernel(x,r,2*N)) im.add((x&small)^(x>>N));
    const q=Math.max(0,Math.min(r,2*e)-e);
    for(let z=0;z<=small;z++)
      if(im.has(z)!==isKernel(z,q,N)) throw Error([N,r,z]);
    checks++;
  }
}
console.log(checks);
```
