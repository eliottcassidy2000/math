# Beyond cactus overlap: exact multi-theta gluing correction and hidden projective incidence

2026-12-19. **Finite marked-column model, not an identification with the missing absolute shtuka.** Extends [Lagrange's Grassmann cycle/cactus correction](https://github.com/eliottcassidy2000/math/commit/6a527c95). The new issue is that cycles sharing a path do not have independent correction factors. Even knowing every pairwise compatibility law cannot recover the three-way rank condition at a junction.

## 1. One-column multi-theta formula

Let G consist of d internally disjoint paths of positive lengths L_i joining the same two hubs; there is at most one length-one path if G is simple. Take 2<=d<=r, and one named distinct column per incident edge at each vertex. Vertices carry independent Haar GL_r(Z_p); an edge identifies its two columns mod p^{a_e}. Divide the joint probability by the product of the individual edge probabilities (p^r-1)^{-1} p^{-r(a_e-1)}.

Write q=p, M=(q^r-1)/(q-1), D=M-1, and
```
I_j = product_{h=0}^{j-1} (M - (q^h-1)/(q-1)), I_0=1.
c_i = (-1/D)^(L_i-1).
mu_j = sum_{h=0}^j (-1)^(j-h) choose(j,h) M^h / I_h.
R = sum_{S subset [d]} mu_|S| product_{i in S} c_i.
```
This is the exact correction, independent of the precision marks above the first digit. Complexity O(d²) rational operations via elementary symmetric polynomials in the c_i and the triangular binomial transform. This avoids enumerating all projective frames.

**Proof.** At each vertex the projective lines of its named columns must form an ordered independent frame. A prescribed independent j-tuple of projective lines has probability 1/I_j. A successful matching of the actual column vectors on an edge additionally costs 1/(q-1), independently because each named slot is distinct. The higher digits are independent uniform lifts, so each edge also costs p^{-r(a_e-1)} independently. These factors cancel in the normalized probability.

Use A=J-I for the complete adjacency graph of the M lines (here J is the all-ones matrix). Fix line assignments X=(X_i), Y=(Y_i) at the two hubs, sampled independently from ordered independent d-frames. A path contributes (A^{L_i-1})_{X_i,Y_i}; after normalization,
```
M (A/D)^{L_i-1}_{X_i,Y_i} = 1+c_i (M 1_{X_i=Y_i}-1).
```
To see the constants, E=sum L_i, so internal vertices number E-d and each has I_2=MD possible frames; the joint projective probability has denominator I_d²(MD)^{E-d}. Divide by M^{-E}, sum over hub frames, and obtain the expectation of the product of these kernels. Any j named lines of a random independent d-frame are uniformly distributed among I_j ordered independent j-frames, by the transitive GL action or by counting completions. Conditional on X, the chance Y matches X on any j specified indices is therefore 1/I_j. Expansion of the product gives the stated mu_j and R.

## 2. The genuinely ternary term

mu_0=1, mu_1=0, mu_2=1/(M-1). At d=3,
```
mu_3 = ((q-1)M + 2(q+1))/((M-1)(M-q-1))
R = 1 + (c1*c2 + c1*c3 + c2*c3)/D + mu_3*c1*c2*c3.
```
The three quadratic terms are exactly the isolated cycle corrections minus one; the cubic term is a genuine shared-junction term with sign (-1)^(E-3). No product of leaf-block factors or pairwise additive correction captures it.

At q=2,r=3 the seven lines are Fano points. The three projective arms that meet a hub may be pairwise distinct yet dependent: among 7*6*5=210 ordered distinct triples, 42 are collinear and only 168 are independent. If one replaces the true hub condition by the pairwise distinct coloring model, I_3 becomes 210 instead of 168. The latter has identical pair marginals, but mu_3 changes from 13/24 to 2/15. For a theta(2,2,2), the real correction is 5243/5184, not the coloring correction; their difference is exactly -49/25920. This is a concrete gluing failure invisible to the pairwise projected law, even on a symmetric uniform model. It is an example of why complete pair measure recovery, as in the grid inversion discussion, does not by itself supply compatible higher-rank charts.

For theta(1,2,3), the correction is instead 5047/5184 <1 in the same Fano rank. Thus the same two hubs and same edge count can yield opposite deviations from the edge product, simply by moving the seams.

## 3. Independent binary replay

Enumerate all independent d-tuples in F_2^r; by transitivity fix the first hub to the first d coordinate lines and sum over the other. The following exact results were replayed, including a four-arm example.
```json
[
  {
    "r": 3,
    "d": 3,
    "lens": [
      2,
      2,
      2
    ],
    "frames": 168,
    "R": [
      "5243",
      "5184"
    ]
  },
  {
    "r": 3,
    "d": 3,
    "lens": [
      1,
      2,
      3
    ],
    "frames": 168,
    "R": [
      "5047",
      "5184"
    ]
  },
  {
    "r": 3,
    "d": 3,
    "lens": [
      3,
      3,
      3
    ],
    "frames": 168,
    "R": [
      "1120189",
      "1119744"
    ]
  },
  {
    "r": 4,
    "d": 3,
    "lens": [
      2,
      2,
      2
    ],
    "frames": 2520,
    "R": [
      "21975",
      "21952"
    ]
  },
  {
    "r": 4,
    "d": 3,
    "lens": [
      1,
      2,
      3
    ],
    "frames": 2520,
    "R": [
      "152925",
      "153664"
    ]
  },
  {
    "r": 4,
    "d": 3,
    "lens": [
      3,
      3,
      3
    ],
    "frames": 2520,
    "R": [
      "60236625",
      "60236288"
    ]
  },
  {
    "r": 4,
    "d": 4,
    "lens": [
      2,
      2,
      2,
      2
    ],
    "frames": 20160,
    "R": [
      "17245125",
      "17210368"
    ]
  },
  {
    "r": 4,
    "d": 4,
    "lens": [
      1,
      2,
      3,
      4
    ],
    "frames": 20160,
    "R": [
      "3356938125",
      "3373232128"
    ]
  },
  {
    "r": 4,
    "d": 4,
    "lens": [
      3,
      3,
      3,
      3
    ],
    "frames": 20160,
    "R": [
      "661160917125",
      "661153497088"
    ]
  }
]
```
```js
for(let r=3;r<=4;r++)for(let d=3;d<=r;d++){
 const M=2**r-1,D=M-1,ys=[];
 function walk(v,S){if(v.length===d){ys.push(v);return}
  for(let i=1;i<=M;i++)if(!S.has(i))walk([...v,i],new Set([...S,...[...S].map(j=>j^i)]))}
 walk([],new Set([0]));
 for(let lens of [Array(d).fill(2),Array.from({length:d},(_,i)=>i+1),Array(d).fill(3)]){
  let Num=0n,Den=BigInt(ys.length)*BigInt(D)**BigInt(lens.reduce((s,l)=>s+l-1,0));
  for(let y of ys){let v=1n;for(let i=0;i<d;i++){
   let n=lens[i]-1,Dn=BigInt(D)**BigInt(n),sign=(-1n)**BigInt(n);
   v*=Dn+sign*(BigInt(M)*(y[i]===(1<<i)?1n:0n)-1n)}Num+=v}
  const gcd=(a,b)=>b?gcd(b,a%b):a;let g=gcd(Num,Den);
  console.log(r,d,lens,ys.length,String(Num/g),String(Den/g));
 }
}
```

## 4. Three archival lenses and an independent numerical echo

- [March quaternion-to-octonion / Fano forbidden configuration](https://github.com/eliottcassidy2000/math/commit/4e018b2f6f1d5e30aff7e2da22c1b890a26eb11e) supplies the exact rank-three 168-frame microcosm rather than just the number seven.
- [October finite unit-distance polygon ladder and theta(2,2,3) four-bar curve](https://github.com/eliottcassidy2000/math/commit/78d53e19921b243c39ff7e6770b5d29d8c12ed41) is a separate pre-audit theta seam in character-sum geometry; cycles sharing a path need their common boundary state.
- [July tournament/even-graph cube isomorphism but not flip-rank isomorphism](https://github.com/eliottcassidy2000/math/commit/9b24bd0945b2bfc2bf22c4856f18e13b731aaf15) is the matching methodological caution: preserving a pairwise/Boolean representation need not preserve the rank-bearing arithmetic quotient.
- Independent numeral 5184: [March CV² denominator sequence](https://github.com/eliottcassidy2000/math/commit/90c425c8c283c536bf0e7e31e6eeb1befa156f03) lists the reduced denominator 5184 at n=7 (numerator 1097), from the W(n) moment census. This is a distinct statistic, not the theta correction.

The higher precision independence here uses disjoint column slots and imposes no integral Smith chart preservation. Gluing with reused slots, Frobenius equivariance or lattice saturation requires fresh constraints. Nothing here asserts the actual global shtuka exists, or proves an L-function statement.
