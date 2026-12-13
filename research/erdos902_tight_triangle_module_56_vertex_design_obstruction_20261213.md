# Erdős #902: a 24-in-degree triangle module forces at least 56 vertices

**PROVED, restricted.** An S₄ tournament containing a directed-triangle module with exactly 23 common beaters has at least **56 vertices**. Equivalently, in an S₄ tournament of order at most 55, every directed-triangle module has in-degree at least 25 at all three of its vertices. This rules out a marked branch of the order-52 search, not all tight pairs or unrestricted [Erdős #902](https://www.erdosproblems.com/902).

Let M be the module, R the 23 vertices beating all of M, and O the vertices beaten by M. For a target set U write D(U) for its common beaters. We use the Szekeres bound |D(U)|≥5 for triples in an S₄ tournament, implying at least 11 for pairs by minimum in-degree inside a pair's beater set. See [Mukunda, §2](https://raw.githubusercontent.com/Vittal-Mukunda/erdos-902-schutte/schutte-paper-v1/paper/schutte_lower_bounds.tex). For a fixed m∈M and r∈R, D(m,r)=N⁻_R(r). Hence R is 11-regular at its order 23; applying the triple bound to m and two R vertices gives at least five common beaters in R for each pair. The mean is exactly five, so R is doubly regular, as in the [module boundary lemma](https://github.com/eliottcassidy2000/math/commit/ab6247c17f3ad2bfa2e414aa4141c9ac16da6b13). It is also S₃, by applying S₄ to m and three vertices of R. Write N⁺_R(i) and N⁻_R(i) for the two open neighborhoods inside R.

## 1. A tight external band is a closed out-neighborhood

For x∈O put B_x=N⁺(x)∩R, and A_x=R∖B_x. Applying the lower bound five to (m,x,r), for all r∈R, gives
```
|A_x ∩ N⁻_R(r)| ≥ 5,    hence    |B_x ∩ N⁻_R(r)| ≤ 6.
```
Any beater of r that also beats m is in R; this justifies the equality between the triple's beater count and the left side. Summing over r gives 11|A_x|≥115, so |B_x|≤12.

The equality |B_x|=12 forces B_x=C_i:={i}∪N⁺_R(i) for one i∈R. Indeed write |A_x∩N⁻_R(r)|=5+δ_r. For |A_x|=11 the first and second moments give
```
sum δ_r = 6,     sum binom(5+δ_r,2) = 5 binom(11,2),
sum binom(δ_r,2) = 15.
```
The second identity counts common out-neighbors of pairs in A_x (also exactly five for a doubly regular tournament). Equality in the convex bound binom(6,2) forces all six surplus units at one vertex i, so A_x=N⁻_R(i). In fact this saturation statement holds in every doubly regular tournament of order 4λ+3 with λ≥1: hitting every open in-neighborhood at least λ times needs a set of size at least 2λ+1, and that size forces the set to be one open in-neighborhood. The same calculation has surplus sum λ+1 and second factorial moment binom(λ+1,2).

Use C for the 23×23 matrix of columns 1_(C_i). Its row and column sums are 12, and distinct columns intersect in six points (five common out-neighbors plus the loser of their arc). Therefore
```
Cᵀ C = 6I+6J.
```

## 2. Every core pair needs at least seven external beaters

Fix distinct r,s∈R, and put D=D_R(r,s), a five-set. All 21 triples (r,s,u) with u∈R∖{r,s} need at least five beaters in the full tournament. The five vertices of D supply exactly 5·9=45 incidences, since each beats 11 core vertices including r,s. No member of M beats a vertex of R. Every outside beater of r,s supplies at most 12−2=10 incidences. Thus at least six outside beaters are necessary.

If there are exactly six, all six must have 12-point bands, and every one of the 21 triple counts must equal five. Let z count the six selected closed-neighborhood types with multiplicity. Their coverage vector is Cz. The internal contribution as u varies is C 1_D−1_D, the sum of the five **open** out-neighborhood indicators. Including the two marked coordinates r,s (where the sum of the two counts is 11), write
```
C(z+1_D) = 5·1 + 6e_r + 6e_s + 1_D.
```
Multiplication by Cᵀ makes the left side divisible by six, as are the first three terms on the right. This would make all entries of Cᵀ1_D divisible by six, despite lying in [0,5] and with at least one positive entry (take a column rooted in D). Contradiction.

## 3. Every core vertex needs at least fifteen external beaters

For r∈R, sum the outside pair-beater counts over the other 22 core vertices. The sum is at least 22·7=154, while each outside beater of r contributes at most 11. Thus r has at least 14 outside beaters. If it has exactly 14, all their bands are closed neighborhoods and every pair count involving r is exactly seven. Let z count those 14 types. Their coverage vector is then
```
Cz = 7·1 + 7e_r.
```
Again multiply by Cᵀ. Modulo six, the right hand side is Cᵀe_r, a nonzero 0–1 vector, impossible. Hence each of the 23 core vertices needs at least 15 beaters from O.

## 4. The last small order fails by saturation

Counting O→R arcs gives 15·23=345≤12|O|, so |O|≥29. If |O|=29 there are at most 348 such arcs, leaving deficit at most three from a 12-point band per outside vertex. At least 26 outside vertices therefore have closed-neighborhood types. A type C_i cannot occur twice: every core vertex in N⁻_R(i) needs at least 15 external beaters, requiring 165 total incidences on this 11-set. Any B_x meets it in at most six points, and the type C_i contributes zero. Two copies of that type would leave at most 27·6=162 incidences. Thus there are at most 23 twelve-point bands, contradiction. It follows |O|≥30 and |V|≥3+23+30=56.

This proof uses no classification or machine assumption. It leaves modules with at least 24 common beaters and prime (indecomposable) tournaments unexcluded. The next local difficulty is replacing the exact Gram relation when the common-beater shore has 24 or more vertices.

## Independent catalogue control

For the tight shore itself, [McKay's complete catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html) of 37 order-23 doubly regular tournaments has exactly **two** entries with S₃ (positions 35 and 36 in the [data file](https://users.cecs.anu.edu.au/~bdm/data/drtourn23.txt), counting from one). This is not used in the proof. A tiny replay reads that upper-triangle data file in the format documented by the catalogue.

```js
const rows=require("fs").readFileSync("drtourn23.txt","utf8").trim().split(/\s+/);
if(rows.length!==37||rows.some(s=>!/^[01]{253}$/.test(s)))throw Error("catalogue");
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const ok=[];
for(let k=0;k<rows.length;k++){
 const s=rows[k],M=Array(23).fill(0);let j=0;
 for(let a=0;a<23;a++)for(let b=a+1;b<23;b++)
   if(s[j++]==="1")M[b]|=1<<a;else M[a]|=1<<b;
 if(M.some(a=>pc(a)!==11))throw Error("degree");
 let s3=true;
 for(let a=0;a<23;a++)for(let b=a+1;b<23;b++){
  if(pc(M[a]&M[b])!==5)throw Error("pair");
  for(let c=b+1;c<23;c++)if(!(M[a]&M[b]&M[c]))s3=false;
 }
 if(s3)ok.push(k+1);
}
if(ok.join()!=="35,36")throw Error("positions");
console.log(ok);
```
