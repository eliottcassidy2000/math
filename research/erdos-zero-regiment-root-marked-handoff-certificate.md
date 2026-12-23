# Zero-Regiment Collatz: capacity-free, root-marked handoff certificates

2026-12-23. Source: James Dean, [Zero-Regiment Collatz architecture](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ARCHITECTURE.md), [Paper 16](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/16_UNCONDITIONAL_COLLATZ_CLOSURE.md), [ScrewState](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentScrewState.lean), [pure Nat interface](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/CollatzStatement.lean). The projected closure and the classical odd descent interface are distinct. The latter is explicitly conditional. The useful transferable operation is the exact boundary handoff, not treating a strict projected reducer as a genuine Collatz iterate.

## 1. The old scalar capacity is not a necessary descent condition

The source's TwinHeadLockSync for n>7 requires k>=L(n), 2^k n>=2*3^k, and 2^S>=2*3^k, with S the actual cumulative valuation. The first two restrict k to a finite interval; the third tests growth over that interval. At n=9 the interval is empty: L=4 and 16*9=144<162. At n=27 it contains only k=5,6, with S=6,7, hence neither satisfies valuation dominance. The paper's worked n=27 k=41 inequality 2^41*27>=2*3^41 is false; at 41 odd steps the actual state is 1 and S=70. The first odd descent occurs at k=37, S=59, state 23. This refutes the universal TwinHeadLockSync premise, not the formal conditional theorem. The newer pure Nat interface leaves odd descent explicitly open.

In exact computation for the 10,000 odd n from 3 through 20001, the declared predicate (including its n<=7 exception) fails 771 times. The new criterion below is not limited to that artificially small capacity interval.

## 2. Exact handoff and a root-marked multiplicative budget

Let T(n)=(3n+1)/2^v for odd positives, v=v2(3n+1). Write block start x=2^m q-1, q odd, m>=1. The first m-1 odd steps have valuation 1 and increase; the m-th has valuation 1+w where w=v2(3^m q-1)>=1. Its output is H=(3^m q-1)/2^w. The exact ratio is

    H/x = (3/2)^m / 2^w * (1 + (1-(2/3)^m)/x).

Let r completed blocks have lengths m_i, K_i cumulative odd step counts, S_i cumulative valuations, R_i=3^K_i/2^S_i, starting with K_0=S_0=0. The root is n, and x_i is the actual block start. Always x_i>=n R_i, since all affine offsets are positive. If no first retreat has occurred, also x_i>=n. Thus under the assumption that every endpoint through r remains >=n, multiplying the handoff ratios yields

    x_r/n <= R_r PRODUCT_{i=0}^{r-1}
         [1 + (1-(2/3)^m_i)/(n max(1,R_i))].

Consequently if the right side is <1, at least one endpoint through r is strictly below n. The criterion uses only the root, block lengths and valuations, with no need for endpoint heights, no capacity inequality and no arbitrary geometric cutoff. This is an actual first-hit certificate. No contraction is claimed for every individual block; ascending interior steps make block endpoints sufficient places to check.

**Simpler sufficient tests**: dropping max(1,R_i) gives the marked-length budget. Replacing the numerator by 1 gives 2^S_r n^r >3^K_r(n+1)^r. The latter is implied by 2^S_r>=2*3^K_r and r<=n/2 (since (1+1/n)^r<2). The cost is per handoff, not per odd step and certainly not exponential in K. The intermediate bound already certifies 27 by k=40; retaining the root-marked slope reaches the genuine first retreat at k=37.

The capacity-free root-marked condition for all odd n>1 is equivalent globally to Collatz. One direction is strong induction using a certified retreat. Conversely, if Collatz holds, after reaching 1 there are indefinitely many m=1,w=1 blocks: R_r shrinks by 3/4 per block and the factor is at most 1+1/(3n)<4/3, so eventually the product falls below one. The proof target is now well-defined and nonvacuous; neither equivalence nor the finite census proves it for every root.

## 3. First handoff precision is sharp

For fixed m let t be the least integer with 2^(m+t)>3^m. For q>2^t the first endpoint lies strictly below its starting n=2^m q-1 iff w>=t. Indeed the signed comparison reduces to q(2^(m+w)-3^m)>2^w-1. At w=t this holds for q>2^t, and for w>t the endpoint only gets smaller; if w<t the difference is negative. Exactly one residue q=3^(-m) mod 2^t qualifies. In the odd-cofactor Haar model its density is 2^(1-t). Given a lower k-bit residue (1<=k<t), the descent likelihood is zero if it misses that inverse residue mod 2^k, and 2^(k-t) if it matches.

This threshold is information-theoretically sharp even with bit-width and arbitrary fixed odd-modulus tags. For k<t choose q in the same inverse residue modulo 2^k, with w=k for one completion and w=t for another; impose the same arbitrary q mod an odd M by CRT. In every sufficiently large dyadic q-shell there are representatives of both finite CRT progressions: the n values have identical bit width, identical spine length m, same q mod 2^k M, and opposite first-handoff outcomes. Every ascending pre-handoff state also agrees mod M and on its low k bits. The latter follows from 2^(m-j)*3^j q-1 for j<m, so the 45-cell mod-5/mod-9 register can agree on the whole rising rail without determining the root crossing. This supplements rather than replaces the projected descent algorithm. Analogous Gilbreath certificates must retain the data that decide a first boundary hit, not only the eventual common or folded shape.

## 4. Exact replay and finite experiment

The root-marked comparison attained the first odd descent for all 50,000 odd roots 3 through 100001, with latest certificate at 85 accelerated steps. It improved over the unmarked slope version twice. This is a finite check for this exact test, not a claim of global first-retreat/slope equality.

```js
function audit(n){
 n=BigInt(n);let x=n,p2=1n,p3=1n,pre2=1n,pre3=1n,A=1n,B=1n,C=1n,D=1n,m=0,drop=0,hit=0,old=0,twin=n<=7n;
 let width=n.toString(2).length;
 for(let k=1;k<=1000;k++){
   let y=3n*x+1n,v=0;while(!(y&1n)){y>>=1n;v++}
   m++;p2<<=BigInt(v);p3*=3n;x=y;
   if(k>=width&&2n**BigInt(k)*n>=2n*p3&&p2>=2n*p3)twin=true;
   if(!drop&&x<n)drop=k;
   if(v>=2){
     let d=3n**BigInt(m),e=2n**BigInt(m),c=pre3>pre2?pre3:pre2;
     A*=n*c*d+(d-e)*pre2;B*=n*c*d;
     C*=n*d+d-e;D*=n*d;
     if(!hit&&p2*B>p3*A)hit=k;
     if(!old&&p2*D>p3*C)old=k;
     m=0;pre2=p2;pre3=p3;
   }
   // Capacity no longer possible after this point, so predicate decision is final.
   if(hit&&old&&drop&&2n**BigInt(k)*n<2n*p3)return {drop,hit,old,twin};
 }
 throw Error("unresolved "+n);
}
let bad=0,late=0,improved=0,max=0;
for(let n=3;n<=100001;n+=2){
 const z=audit(n);if(n<=20001&&!z.twin)bad++;
 if(z.hit<z.drop)throw Error("invalid certificate");
 if(z.hit>z.drop)late++;if(z.hit<z.old)improved++;max=Math.max(max,z.hit);
}
console.log({bad,late,improved,max}); // 771,0,2,85
```

## 5. Historical joins

- [September aliquot/Collatz opposite carry memory, D24](https://github.com/eliottcassidy2000/math/commit/5319ac5ed3710bfb441067ef97d1f295195e56ee) already identifies the inverse-residue cofactor as the regeneration price. The new exact first-handoff threshold turns that price into a necessary and sufficient read depth for large cofactors.
- [September Catalan spine and Ramsey/tournament doubling](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda) records critical words instead of raw step counts. Here the actual m-block is charged only its finite geometric debt; it is not assumed to be a Catalan path.
- [Historical growing 1/8 wedge first-retreat certificate](https://github.com/eliottcassidy2000/math/commit/5a949b0c6d2362003451c01eef205a83c6a0431c) retains a marked root and tests first crossings. Each completed handoff supplies one such charge, so a board can retain slope and carry depth without inventing a finite capacity for an unresolved orbit.

This route also mirrors the collaborative Gilbreath first-hit versus coarse-read distinction: the root and carry depth must be preserved jointly. A proof must show that the global product inequality eventually holds at every positive odd starting root, or find another exact crossing argument. No purported proof from the original project's geometric closure alone is relied upon.
