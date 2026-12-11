# Four homometric choices per radix-seven stage: larger Ferrers response fibers

**Proved.** A common two-clone response can have Ω(n^(log_7 4)) distinct strong starting heights among equal-order boards of size at most n, with exponent log_7 4≈0.7124. This beats log_3 2 from independently reversing carry-free three-term factors. The new choice is **four whole motifs**, not two orientations of one factor. No absolute Chan–Pak coverage is claimed.

## A complete-residue homometric motif

Take degree-16 supports

    S = {0,1,5,10,11,13,16},
    T = {0,1,3,6,11,12,16}.

They each contain one representative of every class modulo seven. They are not reflections of one another. Their positive differences, with multiplicity, both sort to

    1,1,2,3,3,4,5,5,5,6,6,8,9,10,10,11,11,12,13,15,16.

Thus the four support polynomials P for S, T, and their reflections 16−S,16−T have the same P(X)P*(X), where P*=X^16 P(1/X). This is an explicit instance of the standard [polynomial encoding of homometric sets](https://epubs.siam.org/doi/10.1137/0603035); the modulus-seven complete-residue property is what makes this motif usable here.

For k independently chosen motifs form

    W(X)=∏_(j=0)^(k−1) P_j(X^(7^j)).

Its coefficients are all 0 or 1. Indeed each exponent is a sum d_0+7d_1+⋯; reducing it modulo 7 gives the unique valid d_0 in the first motif, then subtract and divide by 7, and continue. “No collisions” refers to coefficients, not to the exponents being written with digits ≤6. All 4^k resulting polynomials are distinct even across motif choices: the smallest exponent in each mod-seven residue slice is the corresponding d_0, since every later factor has constant coefficient one. Recover the first motif, divide it out, and repeat at the next scale. The binary word z=W(2) has length ℓ=1+16(7^k−1)/6 and is odd. The reciprocal product W W* is identical across choices, and in particular so is K=z rev_ℓ(z).

## Physical realization and exact height order

Use E=G=K in [the two-mark inverse](hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md), so Q=rev_ℓ(z), V=z, J=2^ℓ K and A=2J−K. Both outside words have length ℓ (z−1 and rev(z) retain their top bit). By [the exact autocorrelation height identity](hadamard_ferrers_exact_autocorrelation_fiber_spacing_20261211.md), the entire common reciprocal polynomial freezes the intercepts D(z),D(Q), leaving

    H(z)=constant+(3z−1)/2 + ((z−1)/2 mod 2).

Hence every z gives a different exact height. Its physical word starts L and ends R, so the board and clone variants are strong. They all have exactly 3ℓ+3=8·7^k−2 vertices, excluding any optional old source. Choose k by this order bound to obtain the exponent.

This separates two competing definitions of a “digit factor.” An independently reversed nonpalindromic 0/1 factor costs at least three support points for two choices. The present motif trades seven support points for four choices while keeping both the autocorrelation and the complete residue tag. It does not assert optimality across all admissible homometric motifs.

## Exact replay

~~~js
const A=[0,1,5,10,11,13,16],B=[0,1,3,6,11,12,16];
const refl=S=>S.map(x=>16-x).reverse();
const motifs=[A,B,refl(A),refl(B)];
function ds(S){return S.flatMap((a,i)=>S.slice(0,i).map(b=>a-b)).sort((a,b)=>a-b).join(",");}
const ok=(b)=>{if(!b)throw Error("motif");};
ok(new Set(motifs.map(S=>S.join(","))).size===4);
ok(motifs.every(S=>ds(S)===ds(A)&&new Set(S.map(x=>x%7)).size===7));
function rev(q){let x=0n;for(;q;q>>=1n)x=x*2n+(q&1n);return x;}
function D(q){let d=1n;while(q){const v=q>>1n;if(q&1n)d-=v+(v&1n);q=v;}return d;}
let zs=[1n],s=1n;
for(let k=1;k<=4;k++,s*=7n){
  const pow=motifs.map(S=>S.reduce((v,d)=>v+(1n<<(s*BigInt(d))),0n));
  zs=zs.flatMap(z=>pow.map(x=>z*x));
  const l=1+16*(7**k-1)/6,K=zs[0]*rev(zs[0]),A0=((1n<<BigInt(l+1))-1n)*K;
  const D0=D(zs[0]);
  ok(new Set(zs).size===4**k);
  const H=zs.map(z=>{
    const q=rev(z),U=((1n<<BigInt(l+1))-1n)*z-1n;
    ok(z*q===K&&z.toString(2).length===l&&D(z)===D0&&D(q)===D0);
    const h=2n*A0-1n+D(q)+U+D(U)-(U&1n), v=(z-1n)>>1n;
    ok(h===2n*A0+2n*K-3n+3n*D0+(3n*z-1n)/2n+(v&1n));
    return h;
  });
  ok(new Set(H).size===zs.length);
  console.log(k,zs.length,3*l+3);
}
~~~

## Fresh archive lenses

* [Radix relation-carry descent](../../01-canon/theorems/THM-2163-radix-relation-carry-descent.md): an exponent can carry and still be decoded from each forced residue; coefficient merging is the obstruction to prevent.
* [Shared-root radix lattice](shared_root_radix_lattice_20261210.md): count actual distinct absolute heights after fixing an inventory-like interaction report, not just different syntactic words.
* [Binary–ternary CRT fiber product](../../07-reflections/lrc14-q6-is-the-binary-ternary-crt-fibre-product-codex-20260814.md): distinguish the physical binary word from the auxiliary modulus behind the address.
