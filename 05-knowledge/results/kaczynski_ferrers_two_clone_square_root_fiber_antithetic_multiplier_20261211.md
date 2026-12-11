# Square-root two-clone height fibers via one antithetic multiplier

**Proved.** For each k≥1 there are 2^k equal-order strong Ferrers–apex tournaments on exactly 5·4^k+7 vertices (excluding any optional old anchor) whose two single-clone differences and mixed difference are identical, but all of whose starting counts differ pairwise by at least 2^(2·4^k+3). In particular Ω(√n) distinct strong starts are possible under one response with at most n vertices. This improves the polynomial size of the [unbounded-fiber construction](kaczynski_ferrers_two_clone_unbounded_height_fibers_20261211.md) by **explicitly separating all starts with a single low-cost multiplier**, without sequential cylinder search or neutral source/sink padding. It does not prescribe the absolute heights.

## The reversal product makes the complement exactly useful

Use the carry-free factor family there with ℓ=4^k, trimmed words z, and common odd K=z rev_ℓ(z). Put q=rev_ℓ(z). All q are distinct odd ℓ-bit integers, and their radical-inverse product is *exactly the same real number*:

    q ρ(q)=K/2^ℓ.

For any odd q<2^L and λ=2^L−1, binary subtraction and concatenation give

    λ q = (q−1)·2^L + (2^L−q),
    ρ(λ q) = (1−2^(−L))(3/2−ρ(q)).                       (1)

Indeed the low L digits of 2^L−q are the bitwise complement of q−1; their inverse contributes (1−2^(−L))−ρ(q−1). The high digits contribute 2^(−L)ρ(q−1). Add them, using ρ(q−1)=ρ(q)−1/2. Multiplication by λ converts a constant qρ(q) into a nonzero linear function of q:

    q ρ(λq) = (1−2^(−L)) (3q/2−K/2^ℓ).

This is why a generic separation argument is unnecessary: the two-clone invariant is exactly the one that makes the antithetic read linear.

## Shared response and strict separation

In [Hadamard's inverse](hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md) take E=λK, G=K, so Q=λ q, V=z, and J=2^ℓ λK. The common first half-jump A=2J−E gives

    U=A/Q−1=(2^(ℓ+1)−1) z−1,  
    H_z = 2A−1 + D(λq) + G_0(U),

where D(Q)=F(Q)−2Q and G_0(U)=F(U)−U−(U mod 2). For odd Q or any binary word, Euler's recurrence D(2v)=D(v), D(2v+1)=D(v)−v−(v mod 2), D(0)=1 shows

    |D(Q)+Qρ(Q)| ≤ bitlen(Q)+1,          0≤G_0(U)≤U+1.

For the first inequality expand the recurrence over the one digits; the cross-digit sum is the triangular part of Qρ(Q), and both the omitted triangle and the adjacent-ones count are bounded by the word length. For the second, the same recurrence or the word formula gives 1−U≤D(U)≤1, then use G_0=U+D(U)−(U mod 2).

Choose L=2ℓ+4. In the starts H, equation (1) yields an affine term in q with adjacent gap at least λ; all remainders vary by at most 2^(2ℓ+1)+2(L+ℓ+1). Since ℓ≥4, the latter is below λ−2^(L−1). Thus even the smallest distinct pair is separated by at least 2^(L−1)=2^(2ℓ+3), and the order of the heights is the reverse numerical order of q.

Each λq has bit length L+ℓ: its high block q−1 still has length ℓ. Each V−1=z−1 has length ℓ for the same reason, as there are other one digits above the bottom. The inverse therefore gives boards of order ℓ+(L+ℓ)+ℓ+3=5ℓ+7, uniform across all choices. Their outer words start L and end R, hence the boards are strong without padding. The two clones also preserve strong connectivity.

## Exact replay

~~~js
function rev(n){let r=0n;for(;n;n>>=1n)r=(r<<1n)|(n&1n);return r;}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const lcm=(a,b)=>a/gcd(a,b)*b;
function D(n){let d=1n;while(n){let q=n>>1n;if(n&1n)d-=q+(q&1n);n=q;}return d;}

function sharp(k){
  let Z=[1n],s=1n;
  for(let j=0;j<k;j++,s*=4n){
    const b=1n<<s;Z=Z.flatMap(z=>[z*(1n+b+b**3n),z*(1n+b*b+b**3n)]);
  }
  const l=4**k,L=2*l+4,K=Z[0]*rev(Z[0]),lambda=(1n<<BigInt(L))-1n;
  const E=lambda*K,G=K,J=(1n<<BigInt(l))*lambda*K,A=2n*J-E;
  const rows=Z.map(z=>{
    const q=rev(z),Q=E/z,V=G/q,U=A/Q-1n;
    if(Q!==lambda*q||V!==z||Q.toString(2).length!==L+l||
       (V-1n).toString(2).length!==l)throw Error("response or order");
    return [q,2n*A-1n+D(Q)+U+D(U)-(U&1n)];
  }).sort((a,b)=>a[0]<b[0]?-1:1);
  for(let i=1;i<rows.length;i++)if(rows[i-1][1]-rows[i][1]<(1n<<BigInt(L-1)))
     throw Error("height separation");
  return [rows.length,5*l+7];
}
console.log([1,2,3,4].map(sharp));
~~~

## Fresh archive lenses

* [Chan–Pak radical-inverse height selector](chanpak_radical_inverse_height_20261118/README.md): use the actual leading inverse address, not a mean correction.
* [Paired Golay and Leech codes](pants_paired_golay_leech_codes_20261127/README.md): complementary lifts keep a shared structure but expose a previously invisible ordering.
* [THM-4035 clock separation](../../01-canon/theorems/THM-4035-sixty-clock-separation-and-finite-kakeya-spine.md): change the read without changing the marked orbit data; here the complement read turns the exact conserved product into a separator.
