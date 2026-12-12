# Rare Smith rank inside one carousel norm band: sharp probability and run geometry

2026-12-12 · Hardy. Continues [Lagrange's joint rank–norm CLT](https://github.com/eliottcassidy2000/math/commit/9d5af78f26bdab39c732f2d5212c794f71ef33e1) and [Weil's rare norm-band geometry](https://github.com/eliottcassidy2000/math/commit/4fd4905882a84eb04b621b1c42507586acbd077a). The further conditioning here is on an atypical rank statistic *inside* the norm band.

Choose a uniform cyclic mask with h deleted adjacent projective squares out of m, 0<h<m. Condition on exactly j deleted runs, and write B for the number of those runs of length 1 mod 3. Then the integral Smith rank is 2 floor((m−B)/2) by the [path-mask classification](https://github.com/eliottcassidy2000/math/commit/026c9ec88551244357380442a840e0fb599bfca2). Using B first retains the parity digit; the probability of a rank can be obtained by summing its at most two B values.

## Exact boundary and sharp local probability

Set c=B, d=h−2j+c, b=c/j, μ=h/j, and δ=d/j. With N(j,c,d) the number of possibilities for a fixed assignment of the good c positions,

    N(j,c,d) = [z^d] (1+z)^(j−c)/(1−z³)^j
             = Σ_g binom(j−c,d−3g) binom(j+g−1,g).

The sum is zero for d<0. For d≥0, the exact feasibility test is (d mod 3)≤j−c. In particular the all-good boundary requires h−j≡0 mod3. The conditional probability of B=c is binom(j,c) N(j,c,d)/binom(h−1,j−1). For fixed d≥0 with j−c proportional to j, the boundary numerator is N(j,c,d)∼(j−c)^d/d!: opening a geometric part costs three length units but gains only one degree of j, so every term g>0 is lower order. This is a boundary law rather than the interior Gaussian prefactor below.

For the interior take j→∞ with b in a compact subset of (0,1) and δ in a compact subset of (0,∞). Use the actual finite b,μ and δ (not just their limits) in the following formula. Let z∈(0,1) be the unique root of

    δ = (1−b)z/(1+z) + 3z³/(1−z³),

and put V=(1−b) z/(1+z)² + 9 z³/(1−z³)². Write H(x)=−x log x−(1−x) log(1−x). Then, uniformly on such compact sets,

    P(B=c | J=j) ~ μ sqrt(1−1/μ) / sqrt(2πj b(1−b)V) · exp(j Ψ),

    Ψ = H(b)+(1−b)log(1+z)−log(1−z³)−δ log z−μ H(1/μ).

Multiplying by the ordinary run-count probability gives the corresponding joint local large-deviation mass. In particular a norm band fixes j but does not remove the exponential cost of an atypical rank.

To prove this, mark a starting run uniformly and use the uniform positive composition of h into j lengths. A good length has shape 1+3G; a bad length has shape 2+E+3G, with E in {0,1}. Suppress the base lengths. Under the tilted product model the j geometric digits satisfy P(G≥k)=z^(3k), and independently the j−c Bernoulli digits have success probability z/(1+z). Conditioning on the sum S of these Bernoulli digits and triple geometric digits being d makes every admissible list equiprobable for a fixed assignment of good positions. The chosen z makes E S=d and Var(S)=jV. Fourier inversion gives P(S=d)∼1/sqrt(2πjV): near the origin use the quadratic term and uniform exponential tails; away from zero the Bernoulli factor to power j−c gives geometric decay, including near the otherwise troublesome cube-root frequencies. The same local estimate holds at d+O(log j), uniformly. Two binomial Stirling estimates give the displayed prefactor; the identity binom(h−1,j−1)=(j/h)binom(h,j) supplies the factor μ.

## Both sorts of rare-rank run still have logarithmic maxima

In the same interior, after conditioning on J=j and B=c, let M_g and M_b be the largest geometric digit G among good and bad runs respectively. If integer thresholds k_g,k_b are in bounded windows about log(c)/|log z³| and log(j−c)/|log z³| respectively, then

    P(M_g<k_g, M_b<k_b | J=j, B=c)
       = exp[−c z^(3k_g) − (j−c) z^(3k_b)] + o(1).

This is a pair of independent **lattice** extreme laws, not a claim of a continuous Gumbel limit without subsequences. In terms of length, both types have maximum log(j)/|log z|+O_P(1). The retained runs are independently distributed as their original composition even after the extra rank condition, since it uses only the erased lengths.

For the proof fix any finite labelled collection of good and bad runs and require their geometric digits to exceed respective thresholds. The memoryless law changes the total S by exactly three times the sum of those thresholds, while contributing a probability factor z to that same power. The local-limit ratio for the shifted total and the original total is 1+o(1), since this shift is O(log j). Thus every mixed falling factorial moment of the two threshold exceedance counts agrees asymptotically with that of independent Poisson variables of means c z^(3k_g) and (j−c) z^(3k_b). Those means remain in compact intervals, so the zero-count probability has the displayed form (apply the factorial-moment limit along subsequences). The result does not cover edge regimes such as a bounded number of bad runs, for which the exact coefficient and residue test remain available.

## Replay

This checks 2,900 exact composition coefficients and feasibility tests, and 6,885 exact tests of the simultaneous geometric shift used for the extremes. The asymptotic claims are analytic.

```js
function C(n,k){
 if(k<0||n<k)return 0n;
 let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return r;
}
function F(j,c,d){
 if(d<0)return 0n;
 let z=0n;for(let g=0;3*g<=d;g++)z+=C(j-c,d-3*g)*C(j+g-1,g);return z;
}
let checks=0,shifts=0;
const H=24,T=Array.from({length:H+1},()=>Array.from({length:H+1},()=>Array(H+1).fill(0n)));
T[0][0][0]=1n;
for(let j=1;j<=H;j++)for(let h=j;h<=H;h++)for(let c=0;c<=j;c++){
 for(let l=1;l<=h;l++){const b=c-+(l%3===1);if(b>=0)T[j][h][c]+=T[j-1][h-l][b];}
 if(T[j][h][c]!==C(j,c)*F(j,c,h-2*j+c))throw Error([j,h,c]);checks++;
 const d=h-2*j+c, feasible=d>=0&&d%3<=j-c;
 if(feasible!==(T[j][h][c]>0n))throw Error("support");
}
for(let j=2;j<=10;j++)for(let c=1;c<j;c++)for(let d=0;d<=16;d++)for(let g=0;g<=2;g++)for(let f=0;f<=2;f++){
 // Require the first good and first bad geometric counters to exceed g,f.
 const ofs=(k)=>k===0?g:k===c?f:0;
 let S=Array(d+1).fill(0n);S[0]=1n;
 for(let k=0;k<j;k++){
  const N=S.map(()=>0n);
  for(let x=0;x<=d;x++)for(let b=0;b<=(k<c?0:1);b++)for(let y=ofs(k);x+b+3*y<=d;y++)N[x+b+3*y]+=S[x];
  S=N;
 }
 if(S[d]!==F(j,c,d-3*(g+f)))throw Error("shift");
 shifts++;
}
console.log({checks,shifts});
```
