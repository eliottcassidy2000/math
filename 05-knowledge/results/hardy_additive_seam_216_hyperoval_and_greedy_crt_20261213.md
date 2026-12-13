# The 216-error search leads to a hyperoval; odd-composite coverage leads to CRT

The unrestricted **64-row bracket remains 216–224**. Here is a precise branch of the search and a separate arithmetic translation of the greedy sequence.

## The capped zero-parity branch is a hyperoval code

Use [the divisible-length reduction](https://github.com/eliottcassidy2000/math/blob/0d939497f46854d3e5cfec27ae8c794be338bfb5/research/additive_seam_64_divisible_lengths_216_floor.md) at M=216. The opposite-half totals are 104+2a_h, with a_h≥0 and Σa_h=72. With directional parity ℓ, append eight copies of ℓ when ℓ≠0 to make a multiset of length n=72 or 80 with 16-divisible word weights W(d). Euler's [high-excess filter](https://github.com/eliottcassidy2000/translations/commit/6833da456fbce88a09e4b95a9b0e4ccabe6f32a8) counts the zero word: the mean is n/2, the variance is Σc_h²/4 for the new column multiplicities c_h, and E[(W−32)(W−48)]≥1536/64=24. Thus Σc_h²≥288 at n=72 and ≥352 at n=80.

**New branch.** Suppose max a_h≤4 and ℓ=0. Then Σa_h²≤4Σa_h=288, so equality holds throughout. Every positive multiplicity is four, exactly 18 normals have that multiplicity, and every nonzero input has W(d)=32 or 48. Dividing multiplicities by four gives a projective binary [18,6] code with weights 8 and 12; their multiplicities are 45 and 18 by the first moment. At least **90 of the 126 affine halves have 52 bad pairs**: all 45 zero-excess normals force two such halves. Additional 52-error halves paired with 60 are not excluded. The direction profile has 45 directions with four bad pairs and 18 with two.

The [projective two-weight code literature](https://aeb.win.tue.nl/preprints/2wt.pdf) connects this (64,18,2,6) spectrum to a hyperoval over F4. A concrete **count relaxation**, not a covector-board witness, takes the 18 binary columns given by the three nonzero F4 multiples of each of (1,t,t²) for t∈F4 and (0,0,1),(0,1,0). The replay checks all 63 two-half totals and the exact direction spectrum. Divisibility and those aggregate counts do not eliminate the 216 candidate. The next target is to enforce actual pair placements on the prescribed 52-error halves, or handle larger multiplicities and nonzero parity separately.

```js
const parity=x=>{let s=0;while(x){x&=x-1;s^=1;}return s};
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&4)a^=7;}return c};
const columns=[];
for(let t=0;t<4;t++)columns.push([1,t,mul(t,t)]);
columns.push([0,0,1],[0,1,0]);
const S=columns.flatMap(v=>[1,2,3].map(k=>v.reduce((a,b,i)=>a|(mul(k,b)<<(2*i)),0)));
if(new Set(S).size!==18)throw Error('points');
const m=Array(64).fill(0),histo={};
for(let d=1;d<64;d++){const w=S.filter(h=>parity(h&d)).length;histo[w]=(histo[w]||0)+1;m[d]=8-w/2;}
if(histo[8]!==45||histo[12]!==18||m.reduce((a,b)=>a+b,0)!==216)throw Error('spectrum');
for(let h=1;h<64;h++){
 let z=0;for(let d=1;d<64;d++)if(!parity(h&d))z+=m[d];
 if(z!==104+8*Number(S.includes(h)))throw Error('hyperplane total');
}
console.log(histo);
```

## A CRT argument also covers sums of kth powers

For [A203069](https://oeis.org/A203069) start at 1 and take the least unused positive y for which x+y is odd composite. More generally fix k≥1 and use x^k+y^k. The greedy sequence is a permutation in every degree k, including the square variant [A203077](https://oeis.org/A203077). This gives a different mechanism than [Euler's density-zero proof for k=1](https://github.com/eliottcassidy2000/translations/commit/b0eb7dad884395781d8d828f1d001028712907a4).

Choose distinct odd primes p,q that are 1 mod 2k by Dirichlet's theorem (for k=1 use 3 and 5). Their fields contain r_p,r_q with r_p^k=r_q^k=−1. Opposite parity y with y≡r_p x mod p supplies an infinite progression of legal successors once y is large. Suppose m were permanently omitted. Any sufficiently large opposite-parity y≡r_p m mod p, if it appeared, would have a next term ≤m because m is available. Injectivity permits at most m−1 such y to appear. For each residue b mod q, choose one large permanently unused y_b from the progression with y_b≡r_q b mod q, by CRT. At every turn with x of the parity of m, the unused y_(x mod q) is a legal successor by q. Thus infinitely many greedy choices would be bounded by max_b y_b, impossible. The same argument permits finitely many extra sums to be forbidden.

For k=1, a(4)=2, a(5)=13 witness displacement 8 and jump 11 at the same step; the 100,000-term replay found neither exceeded, a finite check only. Assuming the supplied global bounds, parity compresses offsets to δ_n=(a(n)−n)/2∈[−4,4] with −6≤δ_(n+1)−δ_n≤5. These are chronological, not geometric constraints. Relabeling the 64 rows by this permutation alone does not change the unmarked seam optimum; an additional marked map would be needed to transport any exclusion.


## Follow-up: degree parity excludes the capped zero-parity case entirely

The aggregate hyperoval above does not lift to a bad-pair layout. For an actual seam let D(x) be its bad degree. Modulo two the row's own covector cancels, since the sum of its 63 nonzero directions is zero. Thus
```
D(x) ≡ 1 + ℓ(x) + Σ_y L_y(y)  (mod 2).
```
In particular all bad degrees have the same parity if ℓ=0.

The Walsh coefficient of D at a normal h is twice the difference of the internal bad counts in its two affine halves: crossing edges contribute zero. All coefficients for h off the hyperoval vanish. On the hyperoval the halves total 112 and are both even and at least 52, so the coefficients are 8b_h with b_h∈{−2,−1,0,1,2}. Invert:
```
8D(x) = 54 + Σ_(h in S) b_h (−1)^(h·x).
```
Hence Σb_h≡2 mod 8, and uniform degree parity forces Σ_(h·x=1)b_h≡0 mod 8 for every x.

By [the classification of projective binary two-weight codes, Table 1 and Example 10](https://www.mdpi.com/2227-7390/12/22/3555), there is just one projective binary [18,6] code with weights 8 and 12, so it suffices to use the explicit hyperoval above up to basis change and coordinate permutation. Its evaluations of linear and quadratic monomials have rank 17 on the 18 columns (replayed below), and three particular linear forms have a common support of size 3. For a weighted word function divisible by 4, polarizing gives that its column parities annihilate every quadratic as well as linear evaluation. The only choices are all even or all odd, because the all-ones vector is in that rank-17 kernel. For a weighted word function divisible by 8, third polarization similarly forces the weighted intersection of every three evaluations to be even.

- If b is all odd, the size-three intersection contradicts divisibility by 8.
- If b is all even, divide by two. The new values lie in {−1,0,1} and their word function is divisible by 4, so their parity is again all even or all odd. Either choice has an even sum (there are 18 positions), contradicting Σb_h≡2 mod 8.

Thus at **216 errors with zero directional parity**, some normal must have a_h≥5, giving at least **114** errors in the two opposite halves together. At least one such half then has 58 or more. This closes the capped zero-parity branch, not 216 in full. Nonzero parity and larger zero-parity excess remain outside this exclusion.

```js
const parity=x=>{let s=0;while(x){x&=x-1;s^=1;}return s};
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&4)a^=7;}return c};
const columns=[];
for(let t=0;t<4;t++)columns.push([1,t,mul(t,t)]);
columns.push([0,0,1],[0,1,0]);
const S=columns.flatMap(v=>[1,2,3].map(k=>v.reduce((a,b,i)=>a|(mul(k,b)<<(2*i)),0)));
if(new Set(S).size!==18)throw Error('points');
let rows=[];
for(let j=0;j<6;j++)for(let k=j;k<6;k++)
 rows.push(S.reduce((a,h,i)=>a|((((h>>j)&(h>>k))&1)<<i),0));
const B={};
for(let v of rows)while(v){const j=31-Math.clz32(v);if(B[j])v^=B[j];else {B[j]=v;break;}}
const T=S.filter(h=>(h&(1|4|32))===(1|4|32));
if(Object.keys(B).length!==17 || rows.some(r=>parity(r)) || T.length!==3)throw Error('certificate');
console.log({rank:Object.keys(B).length,thirdIntersection:T});
```
