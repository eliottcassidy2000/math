# The two Gilbreath ribs have the same last paid depth

2026-12-14. This augments [Lagrange's two-toll bound](https://github.com/eliottcassidy2000/math/blob/aecfb2835a7f7774a010171f5942eafa83b36af6/research/gilbreath_hot_rib_two_toll_prime_bound_20261214.md), [Euclid's two residue-distance cap](https://github.com/eliottcassidy2000/math/blob/bfc3330b84c3394213bc23db5338287f010d920f/research/gilbreath_hot_rib_two_sided_cap_deficit_20261214.md), and [Hardy's seam collision](https://github.com/eliottcassidy2000/math/blob/fe27d770c262129673517bfcafbe2b6453785a2f/research/hardy_gilbreath_hot_rib_seam_color_collision_20261214.md). We keep the actual interior cells charged along each rib until the first meeting, not just the individual floors.

**Bilateral terminal mark.** For a nonzero tape a of n nonnegative integers, put L_j=(D^j a)_0 and R_j=(D^j a)_(n-1-j), for 0≤j<n. The last nonzero entries of the two toll columns occur at the same depth r, with the same value c. The entire row D^r a is constant c, and higher rows are zero. To see this, if the remainder of the left boundary of a triangular array is zero, the top row of that smaller array is all zero: induct on its length by applying the assertion to the difference row, then using its top-left zero. Thus the first identically zero row is exactly one after the last left mark, with the convention of an empty row at depth n. The preceding row is constant (including the case of a singleton). Reflection gives the right mark. The argument needs only that the local difference is zero exactly at equal inputs; it does not track fold signs.

**Equality case on actual primes.** Let a be the internal half-gap tape of n+1 consecutive primes all in a common class modulo 2m, so its positive entries are multiples of m. Let ell be the least odd prime not dividing m, and assume these primes are all >ell and n≥ell−1. If both toll columns sum to at most 2m, then each sum is 2m, and each column has exactly two nonzero marks, m at depth 0 and m at the same depth r with 1≤r≤ell−2. Moreover n≡r mod 2. Proof: a single depth-zero mark of size m or 2m gives a constant half-gap tape by the terminal-mark result. Then ell consecutive terms of the prime AP with difference 2m or 4m cover all classes modulo ell, impossible. So each column has its two marks m. The first r interior half-gaps on each side must all be m: apply the same zero-boundary result to the first r entries of the corresponding side. The AP obstruction already forbids r≥ell−1. At row r−1 adjacent values differ by m and the two endpoints are equal, namely m if r=1 and zero otherwise. Thus there are an even number n−r of edges in this walk. This proves the parity test. In particular a length n for which one side's candidate mark r has unmatched parity forces the other side to pay at least 3m if the first pays 2m. In fact the argument that row r−1 is a walk from its two endpoints proves the more general necessary relation
```
(L_(r-1) - R_(r-1))/c == n-r (mod 2),  provided r>=1.
```
The quotient is integral, as it is the sum of signed unit steps.

For the first seam, the tolls are exactly the columns of the interior gap tape above. If both column sums take the two-mark minimum 2m, the entire effect on either exterior seed G is the same double fold F(G)=||G−m|−m|, because the zero tolls act by identity. The first seam is exactly |F(G_left)−F(G_right)| even if either rib reflects. In particular F(G)=G on [0,m], F(G)=2m−G on [m,2m], and F(G)=G−2m on [2m,∞). In either common increasing branch, this reduces to the original exterior gap difference in absolute value. Do not subtract the full column toll along a path that reflects. This is a classification of potential low-budget seams, not a theorem that a wall spine reaches one.

**Reusable readout.** Left-to-right transport through an interior tape with left edge e also supplies a magnitude bound a_j≤sum_k binom(j,k)e_k. For each row, use x_(j+1)≤x_j+|x_(j+1)−x_j|, and then iterate Pascal's recursion. It is sharp simultaneously for every j on tapes seeded by a nonnegative e using equality (all rows weakly increasing). The unweighted edge sum alone does not upper-bound the maximum: tape (0,1,2) has edge sum 1. This distinguishes the ledger that prices a path from the one that bounds the heights it sees.

Archive draws: [quartic code support](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) suggested carrying a nonlocal terminal mark; [Farey coloring of Collatz characters](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) suggested recording the mark independently of the orientation path; [8/9 reflection-port lift](https://github.com/eliottcassidy2000/math/commit/765f3eb596da2284bf1f2201e2b37fdc35ee6d71) supplies the distinction between apparently symmetric endpoint probes and their shared lift.

## Bilateral finite-wheel obstruction

[Weil's one-sided ramp](https://github.com/eliottcassidy2000/math/blob/d1e6afd4add446a0fdbe8af0cb4b4f5d1ff298e2/research/weil_gilbreath_two_toll_sharp_on_every_finite_prime_wheel_20261214.md) can be made simultaneously sharp from both ends. For any finite nonempty set of odd screening primes coprime to 2m, let W be their product and K=(W−1)/2. In units of m use the palindrome

    (1,2,...,K−1,K, (K+1,K)^j, K−1,...,2,1)

for arbitrarily large j. Both first-difference rows are entirely 1, so both toll columns are (1,1,0,...). The total T=K²+jW ≡1/4 at each screening prime. Modulo W, all prefix sums belong to the two sets of triangular positions t_k=k(k+1)/2 and T−t_k: the two middle states are t_K and t_(K+1), and reflection handles the descending part.

Write the modeled positions as 2m(b+prefix sum) modulo W. For each q|W it suffices that 1−8b and 1+8b+8T are both nonresidues modulo q. They sum to 4. Exactly (q−chi_q(−1))/4 ordered pairs of nonresidues sum to 4: expand the product of the two indicators on x≠0,4, use the two linear character sums −1 and the quadratic sum −chi_q(−1). The latter follows by counting y²=x(x−4): after completing the square, (x−2−y)(x−2+y)=4 has q−1 solutions. In particular there is a choice at every q, and CRT produces b. Choose a starting integer with this phase and any compatible prescribed odd reduced class modulo 2m; subsequent steps are 2m times the positive normalized gaps. Thus even a joint two-rib test plus any fixed finite wheel on inside positions cannot force a third toll (nor distinguish an arbitrarily long bilateral minimum). The modeled positions need not be prime or consecutive primes.

## Exact Lucas filter for the common second toll

Complements [Shannon's dyadic exclusion](https://github.com/eliottcassidy2000/math/commit/3084301562f99f752ab0629af91e0f6c045e0794). In a nonconstant positive tape with both normalized edge charges at most two, both edge words equal e_0=e_r=1 (all other entries zero). The inverse binary Pascal transform is itself, so the top parity is 1+binom(j,r) mod 2. The right edge yields the same word in reverse. More precisely the possible depths are **the nonzero low-bit truncations of n at each non-leading set bit**: for L the least power of two >r, the condition is n≥L+r and n≡r mod L.

Indeed the binary sequence s_j=binom(j,r) mod 2 first takes value 1 at r. A palindromic length-n prefix must have n≥2r+1>L. The support modulo L consists of masks containing r and is symmetric under j↦L−1+r−j, which reflects the free bits. It has minimal period L: a proper period on the cyclic group would imply period L/2, impossible since r has its highest bit at L/2, whereas the sequence has at least one 1. A reflection on the prefix of length n is thus a reflection of the entire cyclic support; composing it with the named reflection gives a translation, forcing n≡r mod L. Conversely these conditions give the palindrome, and the exact positive tape a_j=1+s_j in {1,2} attains both edge charges: its positive-depth rows are all binary, so the Pascal bits specify exact values. Thus each listed r is attainable on formal tapes. On the actual prime runs above keep only r≤ell−2. In particular at lengths divisible by a power of two ≥ell−1, at least one rib pays a third unit, whether or not the length itself is a power of two. This is a local result, not a guarantee of meeting a wall spine.

## Exact finite replay (JS)

Checks the magnitude read and the matched-depth/parity conditions on 9,840 positive tapes. The prime AP exclusion and infinite statements use the proofs above, not this scan.

```js
function D(a){return a.slice(1).map((v,j)=>Math.abs(v-a[j]))}
function edge(a){const e=[];while(a.length){e.push(a[0]);a=D(a)}return e}
function audit(a){
 const n=a.length,l=edge(a),r=edge(a.slice().reverse()),pair=[l,r];
 for(const e of pair)for(let j=0;j<n;j++){
   let c=1,s=0;for(let k=0;k<=j;k++){s+=c*e[k];c=c*(j-k)/(k+1)}
   const v=e===l?a[j]:a[n-1-j];if(v>s)throw Error("Pascal");
 }
 let marks=pair.map(e=>e.findIndex((x,j)=>j&&x>0));
 if(pair.every(e=>e.reduce((a,b)=>a+b,0)===2)&&marks.every(j=>j>0)){
   if(marks[0]!==marks[1]||(n-marks[0])%2!==0)throw Error("matched mark");
 }
}
let cases=0;for(let n=1;n<=8;n++)for(let w=0;w<3**n;w++){
 let v=w;const a=Array.from({length:n},()=>{let x=1+v%3;v=Math.floor(v/3);return x});
 audit(a);cases++;
}console.log(cases);
```

Additional Lucas replay (32,640 exact pairs):

```js
let count=0;
for(let n=2;n<=256;n++)for(let r=1;r<n;r++){
  let L=1;while(L<=r)L*=2;
  const pal=Array.from({length:n},(_,j)=>(j&r)===r)
    .every((v,j)=>v===(((n-1-j)&r)===r));
  if(pal!==(n>=L+r&&n%L===r))throw Error(`${n},${r}`);
  count++;
}
console.log(count);
```
