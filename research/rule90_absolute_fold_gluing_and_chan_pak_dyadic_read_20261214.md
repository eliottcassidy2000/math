# Rule 90, the integer fold, and a two-chart Frobenius test

## 1. Parity is the only nontrivial exact finite cell quotient

Let D(a,b)=|a−b| on nonnegative integers. Suppose a cell labeling into any alphabet can update exactly from only the two parent labels. Its equality relation is a congruence for D. If a≠b have equal labels then d=|a−b| has the label of 0. For every x≥0, compare D(d,x+d)=x and D(0,x+d)=x+d. Thus translation by any positive member of the zero class preserves labels. The least such member m consequently identifies all pairs congruent modulo m. Conversely any equal-label pair has difference in the zero class; reducing that difference modulo m forces remainder zero by minimality. The relation is exactly residue mod m. But D(0,1)=1 and D(m,1)=m−1 must be congruent, so m divides 2. Thus the only non-injective quotients are triviality and parity. This includes any uniformly clipped palette: it cannot run the exact integer evolution by itself, even if used to certify a known array. This is a statement about cellwise quotients on all nonnegative inputs, not a prohibition on wider context or a special prime-only invariant.

On a prime half-gap row the parity is the XOR of adjacent labels b_i=(p_i−1)/2 mod 2. Subsequent rows are Rule 90 after shearing the spacetime diagram: D modulo two is 1+S, and its 2^h-th power is 1+S^(2^h). The known [mod-four ordered-source chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-mod-four-tournament-source-pascal.md) recovers the next bit by retaining which mixed-parity parent is smaller. The quotient theorem explains why this source cannot simply be eliminated in favor of more autonomous cell colors.

## 2. The two integer branches and their integral overlap

The closure of (a,b,|a−b|), for nonnegative integers a,b, inside Z₂³ is exactly z=±(x−y). Both branches can be approximated by representatives in the given residue classes with either ordering: add a sufficiently large multiple of the precision to the desired larger input. The two values coincide in Z₂ only when x=y; modulo 2^k the exact collision condition is 2^(k−1) divides x−y. Hence the ordinary absolute fold has no continuous single-branch extension away from the 2-adic diagonal. This does not prevent a continuous correspondence.

Write R=Z[x,y], d=x−y and B=R[z]/(z²−d²). Evaluation at the two branches identifies
`B ≅ R ×_(R/(2d)) R`.
Indeed a+bz evaluates to (a+db,a−db). Conversely if two entries differ by 2d times b, subtract db from the first entry for a. Injectivity follows from R being a domain. The two branch evaluations have comparison determinant ±2d. This makes the precise overlap ideal visible; passing to mod 2 gives the square-zero direction z−d rather than two disjoint scalar pieces.

For any odd prime p, the lift x↦x^p, y↦y^p, z↦((x^p−y^p)/(x−y))z is a ring endomorphism and reduces to Frobenius: modulo p the quotient factor is d^(p−1) and z^p=d^(p−1)z. At 2 a stronger obstruction holds. Let any endomorphism of B preserve R and induce Frobenius on B/2B. Write z↦a+bz, d↦d'. The relation forces 2ab=0 and a²+b²d²=(d')². If a=0, then bd=±d'; reduction gives b=d mod 2 in the polynomial ring. But Frobenius sends z to z²=d² mod 2, requiring b=0 mod 2. Contradiction. Therefore b=0 and a=±d': every such lift factors through one branch and loses generic rank. The rank-losing lifts exist for x↦x², y↦y². This is an explicit local obstruction for preserving the two-chart comparison algebra, not a construction of a shtuka over Spec Z. It says exactly what an integral comparison must retain instead of replacing it by a Frobenius self-map at 2.

## 3. Four strong tournament families give a dyadic size decoder

Take a six-vertex tournament with marked vertex 0 and replace only that vertex by a transitive block of s vertices. Compress the consecutive visits into j runs. A directed skeleton visits each of the other five vertices once and visits vertex 0 exactly j times with no consecutive repeats. Its block realizations are the surjections to the j ordered runs (each run has a unique internal order). At most three visits are possible: each return needs at least two other vertices.

Let c_j count the skeletons. The Hamiltonian path count is exactly
`H_s = c_1+c_2(2^s−2)+c_3(3^s−3·2^s+3) = A+B·2^s+C·3^s.`
Here are four strong seeds. Number increasing pairs (i,j), i<j, in lexicographic order from bit 0; a set bit chooses i→j and an unset bit j→i. Direct skeleton enumeration gives:

| Seed mask | c_1,c_2,c_3 | A,B,C | H_s mod 16 for even, odd s≥4 |
|--:|--|--|--|
| 18 | 15,22,6 | −11,4,6 | 11,7 |
| 89 | 25,42,14 | −17,0,14 | 13,9 |
| 152 | 37,54,18 | −17,0,18 | 1,5 |
| 401 | 41,41,10 | −11,11,10 | 15,3 |

A blow-up of a strong tournament by a nonempty transitive block is strong: projected paths join distinct modules, and to travel within a module in the wrong direction use a directed return walk via other modules. On a fixed parity write s=2u+epsilon. For u≠v, successive squaring of 9 gives v₂(9^(u−v)−1)=3+v₂(u−v). Since v₂(C)=1, the difference of the odd-exponential terms has valuation exactly 4+v₂(u−v). For any k≥4, choose s≥k so the B·2^s term vanishes mod 2^k. As u runs through one period of length 2^(k−4), these counts assume each residue in the indicated mod-16 class exactly once. Thus **every odd residue modulo 2^k** can be decoded into a block size in one of four explicitly strong families, one new size bit per extra target bit. The two-point operator f(s+2^h)−f(s) has the same support as the dyadic Rule-90 stencil; the lift has an exact valuation rather than only a parity. This is a modular Chan–Pak construction, not an exact path-count representation theorem.

## Skeleton replay

```js
for(const m of [18,89,152,401]){
 const n=6,A=Array.from({length:n},()=>new Uint8Array(n));
 let bit=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
   if((m>>bit++)&1)A[i][j]=1;else A[j][i]=1;
 for(const rev of [0,1]){
   const seen=new Set([0]);
   for(const i of seen)for(let j=0;j<n;j++)if(rev?A[j][i]:A[i][j])seen.add(j);
   if(seen.size!==n)throw Error("not strong");
 }
 const c=new Uint32Array(4);
 function visit(i,S,j){
   if(S===62&&j)c[j]++;
   for(let y=0;y<n;y++)if((i<0||A[i][y])&&!(S&(1<<y)))
     visit(y,S|(y?1<<y:0),j+Number(y===0));
 }
 visit(-1,0,0);
 console.log(m,[...c.slice(1)]);
}
```

Archive bridges: [Petersen's physical-versus-scalar Rule-90 modes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-fifteen-rule90-physical-versus-scalar.md) separate an exact cellular clock from the physical edges it models; [arc-equivariant Frobenius carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/arc-equivariant-frobenius-carry.md) retains a carry instead of assuming an equivariant self-map; [marked Witt ghosts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/2026-12-14-witt-ghosts-and-vertex-marks.md) distinguish what is recorded during composition from the scalar read afterward. The [uniform transitive-lift digit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/dyadic-transitive-lift-hamilton-collatz-digit.md) supplies the skeleton count; retaining only one repeated block gives the full odd-exponential decoder here.
