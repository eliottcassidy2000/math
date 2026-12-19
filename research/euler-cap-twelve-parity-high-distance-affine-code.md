# At high distance the cap-twelve parity problem has a finite linear-code construction

The [exact finite augmentation budgets through distance 30](https://github.com/eliottcassidy2000/math/blob/72442c136b07172d487f0faf981455e67f3bd2e8/research/gilbreath-cap-twelve-parity-triangle-sharp-25-through-30.md) optimize both report count and fan-in. Here is a finite deterministic construction for **arbitrary target distance**, with leading report rate at most two per unit distance. It is not a sharp high-distance budget.

The 32 normalized source words have affine dimension 23 over $\mathbb F_2$, and the all-one vector is outside their difference span. Thus with unknown starting phase their 64 raw words have affine dimension 24. Select 24 coordinate functions whose restrictions to this difference span are linearly independent (ordinary Gaussian elimination of the 24-by-165 matrix of differences). Those 24 true coordinates distinguish all raw words. Any linear form in these coordinates becomes a parity report with fan-in at most 24.

Choose $R$ independent uniformly random parity forms on those 24 coordinates. For each of the $\binom{64}{2}=2016$ distinct pairs, its added distance is a binomial $\mathrm{Bin}(R,1/2)$, since its restricted difference is nonzero. No independence between different pairs is needed. The union bound and the fair-binomial tail estimate (obtained by the exponential moment bound $\cosh(t)\le e^{t^2/2}$) give failure probability at most $2016\exp[-2(R/2-(D-3))^2/R]$ whenever $R/2>D-3$. Hence
$$
R=\left\lceil 2(D-3)+8\sqrt{D}+32\right\rceil
$$
suffices, with probability bounded below by a positive absolute constant for $D\ge4$. Indeed put $x=\sqrt D$ and $R_0=2x^2+8x+26$, so $2(R_0/2-D+3)^2/R_0=(8x+32)^2/(2R_0)> 16>\log(2016)$; the exponent is increasing in $R$ on this range. For a deterministic version use conditional expectations. After each report, the expected number of bad pairs is a sum of 2016 binomial tail probabilities with the remaining report count. Try each of the $2^{24}$ possible parity forms, retaining one that does not increase this expectation. At the end the expectation is an integer below one, so every pair passes. This costs a fixed amount per report for this family and does not depend on assuming independence between different pairs. The leading report rate is at most 2, versus the triangle lower rate $3/2$ (factor $4/3$), regardless of the target distance. The total fan-in is at most $24R$. All statements allow separately measured parity reports that happen to use the same parity function.

## Affine-rank replay

With A the final certified wheel map of 32 shapes:
~~~js
const W=[...A.values()];
const words=W.map(w=>w.reduce((s,b,j)=>s|(BigInt((b>>1)&1)<<BigInt(j)),0n));
const basis=new Map();
function add(x){
 while(x){
  const j=x.toString(2).length-1;
  if(basis.has(j))x^=basis.get(j);
  else {basis.set(j,x);return;}
 }
}
for(const x of words.slice(1))add(x^words[0]);
if(basis.size!==23)throw Error("normalized affine dimension");
add((1n<<165n)-1n);
if(basis.size!==24)throw Error("raw affine dimension");
console.log([...basis.keys()].sort((a,b)=>a-b));
~~~
The pivot positions are valid separating source coordinates. This concerns the finite admissible family and does not assume those longest prime runs occur.
