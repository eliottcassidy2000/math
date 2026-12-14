# Rule 90 on prime bits has two incompatible integral lifts

**PROVED for the marked cyclic model.** This note joins the [half-lattice Rule 90 wheel](https://github.com/eliottcassidy2000/math/blob/409ed7855aa864e96312ee0caf1de869f2e539b3/research/gilbreath_half_lattice_rule90_unit_gap_wheel_repair_20261214.md) to the old [marked four-vertex five-path blocks](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/moore_signed_prime_involutions_20261129/README.md) and the [tame Frobenius comparison gate](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/foundations_frobenius_carry_boundary_20261209.md). The new distinctions are the exact information loss of the positive path-count lift and a precision-dependent cost of imitating the exact Frobenius lift by positive joins.

## Prime labels and the positive tournament lift

Set a_i=(p_i−1)/2 on a block of odd primes. The first difference of these labels is the half-gap row. Reduction mod 2 turns both signed difference and absolute difference into neighboring XOR. Therefore the half-gap triangle is exactly the shifted Rule 90 parity process, one step after the labels. On a periodic tape use shift S, with (Sa)_i=a_(i+1), and C=1+S. The usual symmetric Rule 90 kernel is S^(−1)(1+S²); the change of coordinates i=2j−t identifies the parity-compressed process with C. On actual finite prime blocks, use this dictionary only in windows not crossing a fabricated periodic seam. Higher bits of C^t a are not asserted to equal higher bits of the absolute-difference triangle.

For an exact positive lift, use the marked four-vertex tournament D whose directed square is 0→1→2→3→0 and whose chords are 0→2 and 1→3. It has five directed Hamilton paths: the four rotations of the directed boundary walk and (1,3,0,2). The ordered join T→U (all cross arcs directed from T to U) multiplies path counts, because the blocks must be traversed in order. Encode a_i by a join of a_i copies of D, with an empty list contributing count 1. Update each cell by joining copies of the two previous cells in order. Its exact Hamilton count is then 5^((C^t a)_i). Reading only mod 8 gives the Rule 90 bit. The closed recursion produces powers of 5, not arbitrary odd counts, and joins do not stay strongly connected. The [count-spectrum conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is not resolved by this lift.

On an odd ring of n sites over Z₂ there is an integral splitting into constants and zero-sum words since n is a unit. On the constants C is multiplication by 2. On the zero-sum submodule C is an automorphism: modulo 2 the only C-kernel consists of constants, and no nonzero constant is zero-sum. The matrix on the zero-sum lattice therefore has odd determinant. In particular a complete time-t count row modulo 2^(r+2) loses precisely min(r,t) input bits at precision 2^r, all in the mean. Indeed v₂(5^k−1)=2+v₂(k) for k≠0: odd k follow by reducing mod 8, and each doubling contributes one since 5^k+1≡2 mod 4. Thus the counts recover C^t a mod 2^r. The zero-sum part is recovered at full precision; the input mean is recovered only mod 2^max(r−t,0). One extra marked mean read at precision 2^r restores all bits, or the output mean can be read at precision r+t in the exponent. The sharpness witness is a constant input shift. This is a reversible zero-sum 2-adic layer, not recovery of integer Gilbreath heights from parity.

## Exact Frobenius instead: the carry and its cost

Work in R=Z₂[z]/(z^n−1) for odd n≥3, identifying z with S. The automorphism σ(z)=z² lifts special-fiber Frobenius. On the characteristic-two tape the identity is σ(C)=C². On the positive count lift the difference is exactly C²−σ(C)=2z. There is a unique compatible element u∈R with u≡C mod 2 and σ(u)=u². Construct it by starting at v₀=C and iterating v_(j+1)=σ^(−1)(v_j²). For x≡y mod 2^k with k≥1, their squares agree mod 2^(k+1); σ preserves precision. The first two iterates agree mod 2, and subsequent precision grows one bit each time. Completeness gives u, and the same contraction proves uniqueness. In particular
```
u ≡ 1+z+2z^((n+1)/2)  (mod 4).
```
The extra marked position is the inverse doubling of the mixed term; discarding carries removes it.

Augmentation ε evaluates at z=1. Since ε(u)=ε(u)² and ε(u)≡0 mod 2, it is zero. Mod 2 the only vanishing spectral factor of 1+z is the z=1 factor (z^n−1 is squarefree mod 2), so u is a unit on the complementary factor cut out by 1−n^(−1)∑z^i. Thus removing the **same constant coordinate** identified in the count lift is exactly what makes the compatible multiplier a unit. This is a characteristic-two local model, not an absolute shtuka, a gluing theorem, or a height comparison over number fields.

Let w=∑ w_i z^i with w_i nonnegative integers imitate u modulo 2^r, r≥1. Then ∑w_i is divisible by 2^r and nonzero (two of the coefficients are odd). It follows that **at least 2^r input copies are needed per output cell** in any positive ordered-join read with stationary multiplicities w_i. With every input equal to one copy of D, the output has at least 5^(2^r) Hamilton paths, so its ordinary log count costs at least 2^r log 5. No exact positive-coefficient kernel works. The cost concerns this concrete model of positivity and reuse, not arbitrary tournament constructions.

The bound is sharp at every even r for n=3. In that ring u=z²−(1+z+z²)/3: it is 0 at the trivial factor, and on the other factor z² is the square-compatible lift of 1+z mod 2. For m=2^r the least nonnegative representatives of (−1,−1,2)/3 have sum m for even r, sum 2m for odd r≥3, and sum 2 at r=1. Indeed for even r the first two are (m−1)/3 and the third (m+2)/3; for odd r≥3 they are (2m−1)/3 and (2m+2)/3. Least nonnegative representatives minimize the total weight independently at each site. Thus this small tape already measures an exact cost of combining discrete path counting with the continuous Frobenius-compatible limit.

## Replay
```js
function test(){
 let census=0;
 for(let n=3;n<=39;n+=2) for(let r=1;r<=12;r++){
   const m=2**r, z=i=>((i%n)+n)%n;
   const add=(x,y)=>x.map((v,i)=>(v+y[i])%m);
   const mult=(x,y)=>{const a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)a[z(i+j)]=(a[z(i+j)]+x[i]*y[j])%m;return a;};
   function powerPerm(a,p){const b=Array(n).fill(0);for(let i=0;i<n;i++)b[z(i*p)]=a[i];return b;}
   const u=Array(n).fill(0);u[0]=u[1]=1;
   let b=u;
   for(let k=0;k<r;k++) b=powerPerm(mult(b,b),(n+1)/2);
   if(String(powerPerm(b,2))!==String(mult(b,b)))throw Error('Frobenius');
   if(b.reduce((s,x)=>s+x,0)%m||String(b.map(x=>x%2))!==String(u))throw Error('augmentation/parity');
   if(n===3&&b.reduce((s,x)=>s+x,0)!==m*(r===1||r%2===0?1:2))throw Error('three sites');
   const b4=Array(n).fill(0);b4[0]=b4[1]=1;b4[(n+1)/2]=2;
   if(r>=2 && String(b.map(x=>x%4))!==String(b4))throw Error('first carry');
   census++;
 }
 return census;
}
if(test()!==228)throw Error('census');
```
