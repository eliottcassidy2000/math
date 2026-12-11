# Intermediate coefficient ramification changes the exact seam-bank threshold

2026-12-11 · Fermat. Unifies [Euler's cyclotomic-input theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797028997665209) with [Parmenides's ordinary-integer-input theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797029045819639). The intermediate fields have strictly intermediate probe budgets, already on a p-state plane. This is a finite Fourier model, not a theorem identifying these charts with analytic absolute shtukas.

Let Q=F_p^d, L=Q_p(ζ_p), π=ζ_p−1, and K any intermediate field. Write O_K for its integers and ϖ for a uniformizer, with e=v_π(ϖ), so e divides p−1. A seam U asks that the normalized character coefficients on every affine U-coset lie in O_L, but the input function takes values in O_K. Set R=r(p−1), b=R/e and D=R−e+1. Let A(Q)=F_p[t_1,…,t_d]/(t_1^p,…,t_d^p), with its total-degree grading and the induced truncation map A(U)→A(Q).

**Ramification law.** All rank-r seams together impose ϖ^min(b,ceil(j/e)) on each degree-j binomial Newton coefficient, in any linear frame. Compared with the full Q-seam, the remaining Smith quotient has one O_K/(ϖ^(ceil(j/e)−b)) per Newton slot with j>R. The number of slots of degree j is the coefficient of z^j in (1+z+⋯+z^(p−1))^d.

**Bank law.** A selected family of rank-r seams suffices exactly when the degree-D spaces A_D(U_i) span A_D(Q). For lines this simplifies to the exact minimum

    binomial(d+p−e−1,p−e).

An explicit optimal line bank consists of vectors of nonnegative integers summing to p−e (with coordinates read in F_p). For p=5 and d=2, the exact line budget is 2 over Q_5, 4 over its quadratic cyclotomic subfield, and 5 over Q_5(ζ_5).

## Integral Fourier chart

In one coordinate, the Newton coefficient at degree a of x↦ζ_p^(cx) is (ζ_p^c−1)^a. After factoring π^a from that row, the character matrix reduces to a Vandermonde on c∈F_p, hence is invertible over O_L. Tensoring over coordinates makes the full Fourier lattice in any given frame diagonal with weights π^j. Intersecting with O_K-valued functions replaces the weight by ϖ^ceil(j/e). Similarly a rank-r seam in an adapted frame uses j equal to the degree in its own coordinates. The candidate common lattice is the full K-input lattice plus ϖ^b O_K^Q, so is frame invariant and passes every rank-r seam.

## Exact symbol test

The associated graded of the augmentation ideal of F_p[Q] is A(Q): in a coordinate basis the generators are the translations minus the identity, and their p-th powers are zero. Degree-s symbols from V are products of s such differences along directions in V. Acting on a polynomial of highest degree j, they induce the corresponding usual directional derivatives on its highest-degree part. In the reduced binomial Newton basis every exponent is <p, so these derivatives detect every nonzero homogeneous coefficient of degree ≥s when all of A_s(Q) is available.

The span of A_D(U_i) implies all lower-degree spans: differentiating the symbols in t coordinates is well defined in the truncated algebra (the derivatives of t_i^p vanish), preserves each A(U_i), and maps degree D onto a spanning set in degree s≤D when all differential operators of order D−s are used. Indeed any coordinate monomial of degree s extends to degree D keeping each exponent below p, and can be recovered by differentiating the added exponents.

Now induct on the required ϖ-adic level a=1,…,b, with next cutoff s=e(a−1)+1. Remove terms of degree <s, which already pass every seam by the previous level and frame invariance of the candidate lattice. Divide the rest by ϖ^(a−1) and reduce modulo ϖ. The local Newton restriction has degree less than s on each tested U_i, so all degree-s differences from those U_i vanish. Their symbol span detects any nonzero highest-degree part of degree ≥s. Lower terms were removed, so one gains an extra ϖ factor on every degree ≥s coefficient. This proves sufficiency. If the degree-D span is deficient, take a nonzero reduced homogeneous degree-D Newton form dual to its annihilator, and multiply an integral lift by ϖ^(b−1). On every selected U_i there is no degree greater than D after reduction, and the degree-D restriction vanishes. It passes the bank and fails a degree-D full-bank condition.

To see the whole family spans, group the s factors of any truncated monomial into at most r bundles of size ≤p−1, as s≤R. Each bundle's product is a linear combination of pure powers of linear forms of the same degree by polarization, since its factorial is invertible mod p. A resulting product uses at most r directions, so lies in A_s(U) for some rank-r chart. This also proves the displayed complete lattice and its Smith quotient.

## A constructive optimum for lines

Now D=p−e<p, so a line provides a single vector (linear form)^D. The dimension of the degree-D space is binom(d+D−1,D), giving the lower bound. The listed simplex directions are distinct projective points since their coordinate sum is the fixed nonzero residue D. A homogeneous degree-D form restricted to that affine hyperplane is an arbitrary polynomial of total degree ≤D in the first d−1 coordinates (use the nonzero constant sum to homogenize). Its values on the integer simplex determine it by binomial Newton interpolation: the matrix ordered by coordinatewise containment is triangular with unit diagonal. The same holds for the dual of the line power vectors, since multinomial coefficients of degree D<p are units. Thus the displayed line bank attains the lower bound.

## Replay

For p=3,d=2,r=1 all 16 line banks are checked by enumerating each digit function modulo 3; the two cyclotomic digits combine independently modulo π², representing all 9^9 possible functions. Five banks are complete for cyclotomic inputs versus eleven for ordinary inputs. A separate exact p=5 plane replay tests all 64 line banks at each of the three ramification indices.

```js
const v=[[1,0],[0,1],[1,1],[1,2]];
const cells=v.map(([a,b])=>Array.from({length:9},(_,x)=>Array.from({length:3},(_,t)=>((x%3+a*t)%3)+3*((Math.floor(x/3)+b*t)%3))));
function rank(W,p){W=W.map(x=>x.slice());let j=0;for(let s=0;s<(W[0]?.length??0);s++){
 let i=W.findIndex((x,i)=>i>=j&&x[s]);if(i<0)continue;
 [W[j],W[i]]=[W[i],W[j]];const a=W[j][s];
 for(let i=j+1;i<W.length;i++){const b=W[i][s];W[i]=W[i].map((x,t)=>((a*x-b*W[j][t])%p+p)%p)}
 j++;
}return j}
let bankCounts=0, rationalBanks=0;
const low=new Set(),high=new Set();
for(let m=0;m<3**9;m++){
 let x=m,f=[];for(let j=0;j<9;j++){f.push(x%3);x=Math.floor(x/3)}
 let a=0,b=0;
 for(let i=0;i<4;i++){if(cells[i].every(([x,y,z])=>f[x]===f[y]&&f[y]===f[z]))a|=1<<i;if(cells[i].every(([x,y,z])=>(f[x]+f[y]+f[z])%3===0))b|=1<<i}
 low.add(a);high.add(b);
}
let masks=new Set();for(let a of low)for(let b of high)masks.add(a&b);
for(let bank=0;bank<16;bank++){
 const R=rank(v.filter((_,i)=>bank>>i&1).map(([a,b])=>[a*a%3,2*a*b%3,b*b%3]),3);
 const full=![...masks].some(m=>m!==15&&(m&bank)===bank);
 if((R===3)!==full)throw Error([bank,R,full]);bankCounts+=full;
 const plain=![...low].some(m=>m!==15&&(m&bank)===bank);
 if((rank(v.filter((_,i)=>bank>>i&1),3)===2)!==plain)throw Error('descent');rationalBanks+=plain;
}
console.log({gradedFunctions:3**9,allFunctions:9**9,banks:16,fullBanks:bankCounts,rationalBanks,masks:[...masks]})
function bin(n,k){let a=1;for(let j=1;j<=k;j++)a=a*(n+1-j)/j;return a}
const p=5, P=[[0,1],...Array.from({length:p},(_,i)=>[1,i])];
let fieldBankChecks=0;
for(let e of [1,2,4]){
 const s=p-e;
 for(let b=0;b<1<<P.length;b++){
  const w=P.filter((_,i)=>b>>i&1).map(([a,b])=>Array.from({length:s+1},(_,j)=>bin(s,j)*a**j*b**(s-j)%p));
  if(rank(w,p)!==Math.min(w.length,s+1))throw Error([e,b,w]);fieldBankChecks++;
 }
}
console.log({fieldBankChecks});
```
