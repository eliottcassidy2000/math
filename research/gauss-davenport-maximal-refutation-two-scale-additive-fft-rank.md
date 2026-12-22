# Maximal Davenport refutations at O(m log m (log log m)^4) physical rank

22 December 2026. Builds on Hardy's valid C4^4 counterexample to [Chang–Chen–Qu–Wang–Zhang, published Conjecture 16 (EJC 2011, p.8)](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8), [Neményi's literal XOR graft](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md), Hardy's Karatsuba bank, and Parmenides's concurrent additive-evaluation O(m log²m) improvement. Here use a second additive evaluation scale to accelerate the CONSTANT field multiplications themselves. This produces a rigorous physical gate budget, not just a short final code.

## Theorem

For every m>=2 there is a saturated sequence in C4^D, length 3D+m, with exactly 2^m zero masks, and all 2^m-1 nonempty masks minimal and pairwise intersecting, with
 D=O(m log m (log log m)^4)
(asymptotic; use log(2+log m) for small m).
Thus the published conjecture predicts m disjoint minimal atoms while the actual maximum is one at this almost-linear rank. One can simultaneously enforce exact next-digit carry capacity floor(m/2) nonlinear pair reads by appending at most floor(m/2) extra XOR gates on disjoint original input pairs, retaining the same asymptotic rank. No assertion that this rank bound is optimal or that its small constants improve on the explicit Karatsuba examples.

## 1. Outer polynomial code and actual intersection

Choose the smallest s with s*2^(s-1)>=m, q=2^s. Thus q=O(m/s), s=Theta(log m) as m grows. Pack the original m independent F2 bits directly as q/2 coefficients in F_q, padding zeros. Use the products-of-subspace-polynomials basis, which is an actual polynomial basis of the prescribed degrees (Lin–Chung–Han's [Novel Polynomial Basis and Its Application to Reed-Solomon Erasure Codes](https://arxiv.org/abs/1404.3458)). Any nonzero input represents a nonzero polynomial of degree <q/2. Any two such polynomials are simultaneously nonzero at some field point by the elementary polynomial root bound. At each output field point produce all s coordinate bits and all pairwise XORs of those bits. Any two nonzero bit vectors hit a common one read: either already at a shared coordinate or at the XOR of one coordinate from each disjoint support. This is explicit, and costs O(s²) gates per field point. Alternatively a greedy bank of 5s arbitrary linear forms suffices for O(m) final reads: the probability of any fixed nonzero pair surviving a random linear read without a shared 1 is <=3/4, and (4*(3/4)^5)^s<1. The concrete replay uses the easier pair-XOR bank.

Thus the final bank of binary linear forms has pairwise intersecting nonzero message supports. All auxiliary wires may be retained: they are linear forms, so the full physical support code remains linear and intersecting. If a nonzero support properly contained another, their XOR difference would be nonzero and disjoint from the smaller, impossible.

## 2. Two-scale XOR complexity, self-contained

Let V_j be the span of the first j field basis vectors and S_j(X)=prod_(u in V_j)(X-u). Each S_j is monic linearized, by S_0=X and recursion S_(j+1)=S_j²+S_j(beta_j)S_j. Hence it has <=j+1 nonzero terms and is constant on each coset of V_j, with different constants on its two cosets within a coset of V_(j+1).

The products prod_j S_j^(bit_j) are a monic triangular polynomial basis. Write a degree<2^j polynomial in that basis as f0+S_(j-1) f1. On two half-cosets, compute the coefficient arrays f0+c0 f1 and f0+c1 f1 by additions and multiplication by known FIELD CONSTANTS, then recurse. The inverse uses (g1-g0)/(c1-c0) and reconstructs f0. Total O(q log q) field additions and constant multiplications for forward or inverse.

Parmenides's O(m log²m) bound follows using O(s²) bit XORs per constant multiplication. We improve it by a SECOND, smaller evaluation scale.

**Fixed multiplier lemma.** In any F_(2^s) in polynomial basis, multiplying a variable element by a fixed field constant costs O(s (log s)^4) binary XOR gates.

Proof:
1. Ordinary binary polynomial multiplication by a fixed polynomial of degree <s can be evaluated in F_(2^a), with a=ceil(log2(2s)), Q=2^a=O(s), at all Q points, so the product is recovered uniquely before any polynomial reduction.
2. Convert the variable input coefficient array from ordinary monomial basis to the novel basis via recursively dividing by monic S_j; because each S_j has at most a+1 terms, standard monic long division costs O(a times node width) field additions and fixed scalar multiplications. At each depth total width Q; there are a depths. Thus conversion costs O(Q a²) small field operations, and the inverse conversion via sparse multiplication by each S_j has the same bound.
3. Evaluate, multiply pointwise by the already-known fixed polynomial's evaluations, and interpolate. These use O(Q a) further small field operations. Every scalar multiplication in the smaller F_(2^a) can be performed by a fixed a×a binary matrix, with O(a²) XOR gates. Total O(Q a^4)=O(s(log s)^4). The resulting ordinary polynomial coefficients are in F2 because the original two polynomial factors are binary; simply read their unit coefficient.
4. Field reduction modulo the fixed monic irreducible P of degree s costs the same. For product A of degree <=2s-2, its Euclidean quotient's reversal is obtained modulo X^(s-1) by multiplying the reversal of A by the fixed reciprocal series of the reversed P (constant term1); reverse back and subtract P times that quotient. These are two additional binary polynomial multiplications by fixed polynomials of length O(s), together with selection/permutation/XOR operations. Thus no step needs a variable-by-variable multiplication.

One may replace the small-field matrix implementation by fixed-polynomial Karatsuba O(a^log_2 3) with the same reversal reduction, reducing the loglog exponent to 2+log_2 3. The elementary exponent 4 above is enough and is the stated theorem.

Use this fixed multiplier in the FIRST outer evaluation over F_(2^s). Its O(q s) operations cost O(q s²(log s)^4)=O(m s(log s)^4)=O(m log m (log log m)^4) binary XORs. Inner pair-XOR or 5s greedy reads contribute only O(q s²)=O(m log m). Padding zeros and reusing available equal forms can only reduce physical gate count.

## 3. Arithmetic graft and carry bonus

Begin with m independent C4 unit atoms (four copies each). Graft Neményi's four-new-coordinate, twelve-new-position XOR gadget at every binary XOR gate in the circuit. Each gate has unique auxiliary completion for all old zero masks, so the zero family stays exactly 2^m and ambient rank D=m+4G where G is the number of nontrivial fresh XOR gates. Length 4m+12G=3D+m gives equality N0=2^(|S|-D(C4^D)+1). The intersecting linear bank in section 1 implies all nonempty indexed subsets are minimal and mutually intersect. The published group hypotheses hold for every C4^D, independently checked in the earlier audit.

If desired, add XOR gates for disjoint pairs of original m inputs. By Riemann's concurrent literal matroid-parity theorem, the maximum number of independent polar pairs then reaches floor(m/2) (the dimension upper bound), and a third-digit bank can read OR on each such pair, plus one separate bit for odd m. Thus the original maximal disjointness failure can coexist with optimal nonlinear next-bit clearing in ceil(m/2) reads. Those extra O(m) physical gates do not change the order of the rank bound. This is distinct from minimizing the weighted discriminant or the number of full printed positions.

## Concrete replay (simple, NOT asymptotically optimized multipliers)

The following uses direct small field matrix multipliers and the explicit inner pair-XOR bank. It confirms the outer novel-basis evaluation by independent polynomial evaluation on seeded test messages; for dimensions<=12 it exhaustively checks intersection of ALL nonzero message pairs. It does not purport to measure the second-scale fast multiplier constants.

function synth(a,poly,m=a*(1<<(a-1))){
 const q=1<<a,K=q/2,known=new Set(Array.from({length:m},(_,i)=>1n<<BigInt(i))),G=[];
 function X(x,y){if(!x)return y;if(!y)return x;let z=x^y;if(z&&!known.has(z)){known.add(z);G.push([x,y,z])}return z}
 function mul(x,y){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x>>a)x^=poly}return z}
 function cmul(x,c){let out=Array(a).fill(0n);for(let i=0;i<a;i++){let v=mul(1<<i,c);for(let j=0;j<a;j++)if(v>>j&1)out[j]=X(out[j],x[i])}return out}
 function add(x,y){return x.map((v,i)=>X(v,y[i]))}
 const S=(dim,z)=>{let v=1;for(let u=0;u<1<<dim;u++)v=mul(v,z^u);return v};
 const coeff=Array.from({length:q},(_,i)=>Array.from({length:a},(_,j)=>i<K&&a*i+j<m?1n<<BigInt(a*i+j):0n));
 function evals(c,d,r){if(!d)return [c[0]];let h=1<<(d-1),f0=c.slice(0,h),f1=c.slice(h),c0=S(d-1,r),c1=S(d-1,r^h);return [...evals(f0.map((v,i)=>add(v,cmul(f1[i],c0))),d-1,r),...evals(f0.map((v,i)=>add(v,cmul(f1[i],c1))),d-1,r^h)]}
 const E=evals(coeff,a,0),outer=G.length;
 let R=[];for(let v of E){R.push(...v);for(let i=0;i<a;i++)for(let j=i+1;j<a;j++)R.push(X(v[i],v[j]))}
 R=[...new Set(R.filter(Boolean))];function parity(z){let t=0;while(z){z&=z-1n;t^=1}return t}
 function val(v,x){return v.reduce((s,b,i)=>s|parity(b&x)<<i,0)}
 let seed=1234;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};function rand(){let x=0n;for(let i=0;i<m;i++)if(rnd()>>>31)x|=1n<<BigInt(i);return x}
 for(let t=0;t<50;t++){let x=rand();for(let j=0;j<q;j++){let y=0;for(let i=0;i<K;i++){let z=val(coeff[i],x);for(let l=0;l<a;l++)if(i>>l&1)z=mul(z,S(l,j));y^=z}if(val(E[j],x)!==y)throw Error("eval")}}
 let pairs=0;if(m<=12){let W=[];for(let x=1;x<1<<m;x++)W.push(R.reduce((z,u,i)=>parity(u&BigInt(x))?z|(1n<<BigInt(i)):z,0n));for(let i=0;i<W.length;i++)for(let j=i;j<W.length;j++){if(!(W[i]&W[j]))throw Error("intersection");pairs++}}
 return {a,m,q,gates:G.length,outer,readForms:R.length,rank:m+4*G.length,length:4*m+12*G.length,pairs,checks:50*q}
}

```js
console.log([[2,7],[3,11],[4,19],[5,37],[6,67],[7,131]].map(([a,p])=>synth(a,p)));
```

m=4,12,32,80,192,448; XOR gates 11,81,387,1489,5274,16816 with direct multipliers; resulting literal graft ranks 48,336,1580,6036,21288,67712. These small ranks often exceed earlier best circuits; the theorem improves the asymptotic complexity, not finite optima. 8,386,680 pair intersections and 12,600 direct polynomial evaluations checked. The second-scale cost is an algebraic algorithm theorem.

## Archive routes
* [March telescoping permutohedron butterfly](https://github.com/eliottcassidy2000/math/commit/579aac5492bbddde10874e0aadc3212752a669b7): distinguishes overlap propagation from named independent copies. Here the additive FFT butterfly is invertible and each physical XOR is charged, not merely counted as a final read. No old Chan–Pak heuristic is used as theorem.
* [March quartic heat-polynomial special evaluations](https://github.com/eliottcassidy2000/math/commit/c0269daf071d4a2435c001e847bbb52471976086): a single equality P(0)=P(2) does not reconstruct a polynomial; the full evaluation atlas does. Here exact root bounds guarantee intersecting reads and an invertible field interpolation ensures the fast constant multiplier is legitimate.
* [June totient-weighted Farey resonance filtering](https://github.com/eliottcassidy2000/math/commit/5cd94ef8262ecbda4d290f0b59e9ab7856f46065): physical counts of all modular witnesses differ from the number of bare residue labels. Here final O(m) linear reads vs actual XOR-graft rank are rigorously separated by the two-scale circuit.

This extends the verified refutation of Conjecture 16 as published; no priority or named Erdős problem claim. Erdős's separate literal Conjecture 17 counterexample is not the subject of this result.
