# Which cutoffs at 60 are structural?

This note starts with the [divisor balance](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/arithmetic_braids_20260917_divisors.md), the [prime-area ratio](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/level11_prime_area_2_3_11_20261204/README.md), and the [fixed-port ternary dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md). It distinguishes exact mechanisms, structural cutoffs in a specified family, and numerical agreement without a transfer theorem.

## 1. Order 60 is the sole balanced projective linear order

Use the archive convention: F counts all proper nontrivial divisors, S counts the squarefree ones, U counts the prime ones. The inherited balance classification F=S+U gives n=p, p^3, or p²qr with distinct prime labels in the last case. The first mixed instance is 2²·3·5=60, with counts 10=7+3; the prime and prime-cube shapes give 0=0+0 and 2=1+1 respectively.

**Exact classification.** For every prime power Q>=2, the number |PSL₂(F_Q)| is divisor-balanced iff Q=4 or 5, in both cases giving order 60. For odd Q=p^f write Q=2m+1. Its order is Q(Q²−1)/2=2Qm(m+1), so it is divisible by four and odd p is a separate prime with valuation f. The prime and prime-cube shapes are impossible. Therefore the repeated prime is 2, f=1, and after removing Q and the full factor 4, the remaining factor must be one odd prime. Of m,m+1, the even member has precisely one factor 2. Dividing it by 2 leaves two odd factors, so one must be 1. The consecutive pairs allowing that are (1,2), which leaves no prime, and (2,3), which gives Q=5. If Q=2^f, the order is Q(Q−1)(Q+1); Q=2 gives 6, and for Q>=4 the two odd factors are coprime and exceed 1. Thus f=2 and Q=4. These are the two realizations PSL₂(F₄)≅PSL₂(F₅)≅A₅.

**Where −1/12 actually enters.** The [Bass–Serre computation](https://www.math.uni-bonn.de/people/schwede/character_orbispace.pdf#page=38) weights the two vertices and edge of SL₂(Z)=C₄ *_(C₂) C₆ by reciprocal stabilizer orders: 1/4+1/6−1/2=−1/12=ζ(−1). Analytically, the same value is the constant term of ∑_{n>=1} n exp(−nt)=exp(t)/(exp(t)−1)²=t^(−2)−1/12+O(t²), not the ordinary sum of positive integers. Projectivizing doubles the orbifold Euler characteristic to −1/6; the level-five congruence covering has index 60 because its quotient is PSL₂(F₅). Its torsion-free kernel has Euler characteristic −10 (free rank 11), not −5. In the double cover SL₂(Z), the level-five kernel has index 120 and Euler characteristic again −10. Thus the multiplication by the modular index is an exact group-theoretic link, while [deck scale 60](https://github.com/eliottcassidy2000/math/blob/1101510396cf710e585ceb24f9416e22b83d994c/research/deck-orientation-seven-sheet-exact-universal-sixty.md) is independently forced by local periods 3,4,5. Both see the same smallest prime-power stock; no map between the two packing problems is assumed. Separately, if Q=2m+1 is odd then |PSL₂(F_Q)|/12=m(m+1)(2m+1)/6, exactly the square-pyramidal number ∑_{j=1}^m j².

## 2. The 60-area Pythagorean triangle and the Fermat ray

The old q,r prime-area chart uses m=(r+q)/2, n=(r−q)/2, and its area divided by 4qr is (r²−q²)/16. Ratio one forces (r−q)(r+q)=16, hence q=3,r=5. This gives the arithmetic packet
```
4qr=60; (m,n)=(4,1); legs 15 and 8; hypotenuse 17; area 60.
```
For all Fermat indices j>=1 put u=2^(2^(j−1)). The corresponding primitive triangle has parameters (u,1), legs u²−1 and 2u, hypotenuse F_j=u²+1. These lie on one literal ray in the [Hall–Berggren ternary tree](https://arxiv.org/abs/1201.4418): its step (u,v)→(u+2v,v) starts at (2,1), and F_j occurs at depth u/2−1. From j=2 onward, u is divisible by four and u²≡1 modulo 3 and 5. Thus the area u(u²−1) is always a multiple of 60, and F_j≡17 modulo 60. This is a natural cutoff at F₂ for the wheel and the area divisibility, **not a primality cutoff**: the composite F₅ lies on the same ray and has the same residue. [Fermat-factor source](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf); only five Fermat primes are known and their exhaustiveness is open.

## 3. Ternary Pythagorean transport versus degree-two Moore cycles

Let R be Z with the primes congruent to 1 mod 4 inverted. The graph retaining only **rational displacement vectors** of Euclidean length one, on the whole real plane, has components exactly the cosets of R² and is bipartite. Indeed any rational unit displacement clears to a primitive Pythagorean triple, apart from the axial moves. No prime 3 mod 4 divides a primitive hypotenuse, because −1 is not a square at such a prime; and the hypotenuse is odd. Hence the displacement belongs to R². Conversely for any p≡1 mod 4 take a Gaussian prime π of norm p; real and imaginary parts A,B of π^(2k) give a rational unit step (A/p^k,B/p^k), with p∤A (if p divided one part it would divide both, contrary to Gaussian factorization). Adding its conjugate gives (2A/p^k,0). Along with the axial unit step, Bézout gives (1/p^k,0); swap the axes and combine coprime denominators. This generates R². In each component the parity of x+y relative to an origin is well defined modulo 2, and changes on every unit step.

The degree-two diameter-r Moore graph is C_(2r+1): the two nonbacktracking rails have one continuation each and close in an odd cycle. The Berggren tree instead has three continuing choices after taking out its parent edge. More importantly, the rational directions arising from **all** its branches cannot realize any odd Moore cycle as a unit-distance graph with rational edge displacements. Regular odd polygons show that the same finite cycle can occur in the real unit-distance graph. Thus the distinction is the edge displacement, not merely how branches were enumerated. This is not a full-plane coloring; the [recent six-color lower-bound manuscript](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026) concerns the unrestricted plane, leaving its exact value open.

## 4. Pollock: the exact local cutoff is two, for both tetrahedral and octahedral numbers

Put T(x)=(x³−x)/6 and O(x)=(2x³+x)/3. For either family, every residue modulo every modulus is a sum of **two** values at positive integral inputs. One value suffices for every residue exactly when the modulus has no prime factor >=5. This proves that a congruence-only search, however wide its wheel, cannot yield a Pollock obstruction.

For prime p>=5, multiplying either polynomial by a nonzero constant gives g(x)=x³+a x with a≠0. For distinct x,y having the same image, x²+xy+y²=−a. This smooth conic has p−χ(−3) affine points (complete the square and count the norm conic). Let r be the number of critical points of g. Removing the r diagonal points leaves p−χ(−3)−r ordered collisions. Exactly r image values have two distinct roots: a critical double root t has the additional simple root −2t, and the two critical values, if present, are distinct. All other nontrivial fibers have size three. If n_j counts size-j fibers, then n_2=r and 2n_2+6n_3=p−χ(−3)−r, giving
```
|image(g)| = p − n_2 − 2n_3 = (2p + χ(−3))/3 > p/2.
```
Each attained value has a simple root, even at a two-root value. For any target, its translate of the negated image intersects the image, so it is a sum of two image values and the representing variables lift by Hensel to every p-power. The image is strictly smaller than p, so one cannot suffice for all targets at p.

At 2, T(2u)=u(4u²−1)/3 and O(u) reduce to a bijective linear function and have odd derivative. At 3, T(3u)=u(9u²−1)/2 and O(3u)=u+18u³ reduce to bijective linear functions with unit derivative. These parametrizations lift one value to every 2- or 3-power. Combine the positive inputs by CRT, with x taken modulo 2^(k+1) or 3^(k+1) if it was constrained to a multiple of the bad prime. For other factors add any sufficiently large common period to make both inputs positive.

This does not control the sizes of the two terms or force an exact integer representation. The tetrahedral five-term problem remains open. [Brady’s seven-octahedral theorem](https://arxiv.org/abs/1509.04316) gives a sufficiently-large result, with explicit cutoff exp(10^7); [Basak–Dong–Saettone–Zaharescu](https://academic.oup.com/imrn/article-abstract/2025/13/rnaf180/8176578) proved the icosahedral and dodecahedral versions. For an integer proof of the remaining cases, the local calculation says where not to spend effort: further residue exclusions cannot replace archimedean bounds or a controlled finite transition.

## Exact finite consistency checks

```js
const T=x=>(x*x*x-x)/6,O=x=>(2*x*x*x+x)/3;
const mod=(a,m)=>(a%m+m)%m;let caps=[],min=1e6,cases=0;
for(let m=2;m<=256;m++)for(const [f,typ] of [[T,"T"],[O,"O"]]){
 const S=new Set(Array.from({length:6*m},(_,x)=>mod(f(x),m))),D=new Set;
 for(const a of S)for(const b of S)D.add((a+b)%m);
 let z=m;while(z%2===0)z/=2;while(z%3===0)z/=3;
 if(D.size!==m||(S.size===m)!==(z===1))throw [typ,m,S.size,D.size];
 cases++;
 if(m>=5&&Array.from({length:Math.floor(Math.sqrt(m))-1},(_,j)=>j+2).every(d=>m%d)){
  const chi=Array.from({length:m},(_,x)=>x).some(x=>mod(x*x+3,m)===0)?1:-1;
  if(S.size!==(2*m+chi)/3)throw [typ,m,S.size,chi];caps.push(m);
 }
}
const balanced=(n)=>{let F=0,S=0,U=0;for(let d=2;d<n;d++)if(n%d===0){F++;if(Array.from({length:Math.floor(Math.sqrt(d))-1},(_,j)=>j+2).every(q=>d%(q*q)!==0))S++;if(Array.from({length:Math.floor(Math.sqrt(d))-1},(_,j)=>j+2).every(q=>d%q!==0))U++;}return F===S+U;};
for(const [q,n] of [[2,6],[3,12],[4,60],[5,60],[7,168],[8,504],[9,360],[11,660],[13,1092],[16,4080],[17,2448],[25,7800]])if(balanced(n)!==([4,5].includes(q)))throw [q,n];
console.log({modulusFamilyChecks:cases,primeFamilyChecks:caps.length});
```
