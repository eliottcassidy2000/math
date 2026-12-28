# No repeated nonmonomial integer polynomial filter can preserve an aperiodic binary tape

Let E be the forward shift on binary one-sided sequences. Let P∈Z[z] with P(1)=1. A monomial z^d just shifts and is excluded from the word "nontrivial" below.

**Theorem.** If P is nonmonomial and j≥2, any binary one-sided a for which P(E)^j a is again binary is eventually periodic. No assumption that the intermediate P(E)^i a are binary is needed. More generally, the same holds with P^j replaced by P_1⋯P_j, where each P_i∈Z[z] has P_i(1)=1 and all P_i have identical modulus on the unit circle, with at least one nonmonomial. Thus reversing the coefficient order or adding shifts does not rescue iteration of a fixed filter. This resolves every order of the standalone repeated-filter test, including R=1+z−z³, rather than just finite window pruning.

## Integer mean-energy inequality and strict spectral Jensen

First make a periodic, period N. Employ cyclic shift E, which is unitarily diagonalized by the DFT. Let x_l=|P(e^(2πil/N))|² and w_l=|â_l|², with a normalization such that Σ w_l=||a||². The zero input is trivial; otherwise divide by Σ w_l to get a probability measure. For every integer polynomial Q with Q(1)=1, the entries Q(E)a are integers with sum of entries unchanged. Every integer t satisfies t²−t≥0, equality iff t=0 or 1. Hence
\[
\|Q(E)a\|^2\ge \sum_i Q(E)a_i=\sum_i a_i=\|a\|^2.
\]
Take Q=P to obtain weighted mean E_w x≥1. The binary output for P^j gives E_w x^j=1. Jensen for the strictly convex map x→x^j on [0,∞) gives E_w x≤1 and equality only at x=1 almost surely. Therefore
\[
\widehat a_l\ne0\ \Longrightarrow\ |P(e^{2πil/N})|=1.
\]
The mixed equal-modulus case uses exactly the same argument, because the product's squared modulus is x_l^j and the first factor has mean-preserving integer coefficients. Conversely if a is binary periodic and its Fourier support lies in |P|=1, every polynomial power of P produces a binary tape: its output has the same mean and squared norm, hence the integer inequality must be an equality at every site. The same holds for all products from the equal-modulus family. Equivalently on the cyclic register the criterion is P(E)^*P(E)a=a. This is an **exact spectral characterization**, not merely a necessary condition on finite words.

## Finitely many allowed recurrent periods, no aperiodic branch

For nonmonomial P, |P(e^{it})|²−1 is a nonzero trigonometric polynomial: its maximal lag has coefficient given by the product of the two endpoint nonzero coefficients. Its unit-circle zero set is finite. Let M be the least common multiple of the orders of all its roots of unity (there is at least 1 since P(1)=1). Thus every admissible periodic tape has period dividing M, regardless of power j≥2. The roots of unity can be read by cyclotomic factorization of a Laurent-to-ordinary polynomial z^d(P(z)P(z^{-1})−1), where d=deg P−ord_0 P; its degree is 2d. This is a finite way to obtain a period bound before any window graph enumeration.

For one-sided tapes, legality of input and output is a finite sliding-window constraint. In its finite directed word graph, each closed walk produces a periodic legal tape and therefore the corresponding periodic word-state path has period dividing M. If a strongly connected component had two different internal outgoing edges at one vertex, take two closed walks starting with those edges. Concatenate M repetitions of the first with M repetitions of the second and repeat the composite. The switch of first edge occurs at a multiple of M, impossible for an M-periodic state path. Therefore each recurrent strongly connected component is a simple directed cycle (a singleton with loop is allowed). Any infinite path visits only finitely many components in order and eventually stays in one such cycle. This proves eventual periodicity, with tail period dividing M. It allows finite transient prefixes and does not claim every legal tape is periodic from position zero.

## The branching single filter R=1+z−z³

It can be legal once on a branching grammar, but every power j≥2 is rigid. Write x=cos t. Its modulus equation is
\[
|R(e^{it})|^2-1=4(1-x^2)(1+2x).
\]
So its modulus-one frequencies are 1, −1 and the two primitive cubic roots. Every admissible periodic a has period dividing six and can be written as a function of index mod2 plus a function of index mod3, because the period-six Fourier support contains only those characters. The 2×3 combinations all occur. If the first component has two distinct values, their difference must be ±1 (both sums are binary at every second coordinate), forcing the other component constant. Thus the binary tape has period dividing 2 or period dividing 3, not merely 6. Conversely every such tape is legal at all powers: R acts as identity on period-two words and as E on period-three words. The ten labeled cyclic patterns at period six are precisely the union of four period-two patterns and eight period-three patterns, with the two constants double counted.

This is stronger than a graph crawl for R²,...,R⁷: for *every* j≥2 the tail of any infinite admissible tape is 2- or 3-periodic. An independently varying mixed family, whose filters have genuinely different moduli, is not covered.

## Physical consequence and boundary

In an expanding positive affine macro-grammar x_(t+1)=(a x_t+B_0+Δ_B b_t)/q, a>q>0 coprime and offsets positive, an eventually periodic bit tape is impossible on a positive integer orbit: the affine periodic block has slope >1 and positive offset, forcing a negative fixed point by divisibility. Integer P(E) with P(1)=1 formally carries such sequences to new pointwise integer affine trajectories when its bit output is binary; positivity and possible coalescence are additional gates. Our theorem shows that using the same nonmonomial filter twice, or using equal-modulus mirrors, cannot produce a legitimate nonperiodic infinite input. It proves a failure of a proposed contraction compiler, not a proof of ordinary Collatz or Gilbreath. A genuinely mixed family remains a separate problem.

Compare [all-order finite-difference rigidity](https://github.com/eliottcassidy2000/math/commit/2ec35994ad69cfe16470f4e2ded4771f0c3d28fe), [signed gap closure](https://github.com/eliottcassidy2000/math/commit/2d0b407e03af1d3b7186397afb69b1ecddf9beb5), and [March spectral projections S191](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f). [Plasma automatic relations](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p06_certificates/automatic_relations.tex) separates finite recognizers from well-founded ranking: ours is an exact finite-language obstruction, not a ranking on all integer trajectories.

## Exact finite replay

Exhaust all 76 nonmonomial polynomials of actual degree 1..3 with coefficients in [-2,2] and coefficient sum 1, all binary cyclic words of periods 1..10 and powers j=2,3,4. Exact integer checks of equivalence between P(E)^j a binary and P(E)^*P(E)a=a: 466,488 checks, 6,504 legal cases, no disagreement. For R² the counts by period 1..10 are 2,4,8,4,2,10,2,4,8,4. All R² legal words have period dividing two or three. The proof is independent of the replay.

```javascript

function apply(P,a){return a.map((_,i)=>P.reduce((v,c,j)=>v+c*a[(i+j)%a.length],0))}
function adj(P,a){return a.map((_,i)=>P.reduce((v,c,j)=>v+c*a[((i-j)%a.length+a.length)%a.length],0))}
function bin(a){return a.every(v=>v===0||v===1)}
let pol=[];for(let d=1;d<=3;d++){function make(p){if(p.length===d+1){if(p.reduce((a,b)=>a+b,0)===1&&p.at(-1)!==0&&p.filter(x=>x!==0).length>1)pol.push(p);return}for(let v=-2;v<=2;v++)make([...p,v])}make([])}
let checks=0,legal=0,R=[1,1,0,-1],periods={};for(let n=1;n<=10;n++){for(let mask=0;mask<1<<n;mask++){let a=Array.from({length:n},(_,i)=>mask>>i&1);for(let P of pol){let b=apply(P,a),good=adj(P,b).every((v,i)=>v===a[i]);for(let m=2;m<=4;m++){b=apply(P,b);if(bin(b)!==good)throw Error(JSON.stringify([P,a,m]));checks++;if(good)legal++}}let b=apply(R,apply(R,a));if(bin(b)){let p2=a.every((v,i)=>v===a[(i+2)%n]),p3=a.every((v,i)=>v===a[(i+3)%n]);if(!p2&&!p3)throw Error('R period');periods[n]=(periods[n]||0)+1}}}
console.log({polynomials:pol.length,checks,legal,periods})

```
