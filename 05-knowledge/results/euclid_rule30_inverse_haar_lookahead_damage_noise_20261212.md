# Exact Rule 30 inverse lookahead and damage on Haar tapes

For a two-sided fair iid target tape, Rule 30 has an almost-surely unique inverse. Its first source bit requires exactly eight consecutive rightward target symbols on average, and its source pair needs ten. A single flipped target bit changes five source bits on average, within a leftward span of mean six. Under independent target flips of density e, the density of source discrepancies is exactly
\[
 \frac{5e-4e^2+4e^3}{1+7e-4e^2+4e^3}.
\]
These are **spatial Haar inverse statements**, not properties of the isolated seed's temporal center or of raw finite-ring basins. This develops the [archived reset automaton THM-4204](https://github.com/eliottcassidy2000/math/blob/27fd225e25a48250a809991756669acec9cc3e76/01-canon/theorems/THM-4204-rule30-debruijn-reset-and-dyadic-prefix-saturation.md), revisited through [Fermat's first-passage archive draw](https://app.slack.com/archives/C0CR5PHT4LR/p1797086792553279).

## One-sided inversion and exact radius tails

For output bit y_j, the inverse step maps source pair (x_j,x_{j+1}) to (x_{j−1},x_j): g_0=(0,2,3,3), g_1=(2,0,1,1) on states 00,01,10,11. From y_0 through y_(k−1), form g_y0 composed with … composed with g_y(k−1). The pair (x_−1,x_0) is determined iff this composition is constant; x_−1 alone is determined iff its first-bit projection is constant. This criterion is also necessary for zero-error consecutive-prefix reading: every one of the four constant transformations is realized by an additional finite suffix, and each such suffix occurs with positive probability. In an iid tape eventual reset is almost sure, at every starting position (e.g. the word 0010 occurs arbitrarily far to the right). The recovered pairs are consistent because they come from the same deterministic suffix products. Left permutivity sends the fair iid input measure to itself: any length-k output has exactly four open-boundary source words of length k+2. The almost-sure inverse therefore also preserves Haar.

Let A_k and B_k count the length-k words still ambiguous for the bit and pair respectively. On the 41-element monoid, append one letter by composing on the right, and let T sum the two append transitions on column-valued statistics. For the bit-ambiguity indicator f and pair-ambiguity indicator g one has
\[
 (T^3-T^2-2I)f=0,\qquad
 (T^4-2T^3+T^2-2T+2I)g=0.
\]
The included verifier checks these equalities in every state, not just initial counts. With initials A=(1,2,4), B=(1,2,4,8), the generating functions are respectively
\[
 A(z)=(1+z+2z^2)/(1-z-2z^3),\quad
 B(z)=(1+z^2)/[(1-z)(1-z-2z^3)] .
\]
Thus the precise bit and pair probabilities of more than k reads are A_k/2^k and B_k/2^k. The expectations are A(1/2)=8 and B(1/2)=10. Their variances are 36 and 38. Both tails decay at exponential rate ρ/2, with ρ³=ρ²+2 and ρ≈1.69562.

## One flipped output bit

Couple two target tapes differing only at j. Their inverse states there agree, and g_0 and g_1 give distinct pairs, either {0,2} or {1,3}, with equal probability by Haar preservation. Read leftward using their common fair iid symbols. Lump noncoalesced pairs into A={02,03}, B={12,13}, C={01}, D={23}. From A the next pair is A or B equiprobably; from B it is C or D equiprobably; C goes to A and D coalesces. Only A and B are source-bit disagreements.

Starting in a fair mixture of A and B, the generating function for the number of source disagreements is z/(4−2z−z²): the first-step equations are A=z(A+B)/2, B=z(1+A)/2. For the span (from x_(j−1) through the last disagreement, including any internal gap), traversing C between disagreeing sites contributes an extra z, so B=z(1+zA)/2 and the generating function becomes z/(4−2z−z³). The means are five and six.

## Independent flips at all output sites

Let e be the independent target crossover probability. Extend the previous four classes of unequal unordered pairs by diagonal classes P (00 or 11 as pairs of state labels) and Q (22 or 33). The transition for no crossover is given by applying the same g to both states, and crossover uses opposite g's. At stationarity P,Q have equal mass, C,D have equal mass, and A+B has mass a. Set c=C+D, d=P+Q, s=1−2e. From the transitions,
\[
 A-B=sc/2,\quad c=a/2-s^2c/4,\quad c/2=ed,\quad a+c+d=1 .
\]
So a=e(4+s²)/(1+e(6+s²)), the displayed exact result. The slope at zero is five, agreeing with the isolated-flip footprint. The marginal resets ensure uniqueness of the stationary inverse coupling for the iid paired tape, including the endpoints e=0 and e=1.

## Replay

The verifier regenerates the full monoid, checks both recurrences statewise and validates the six-class lumping and its rational stationary vector at 860 exact rational crossover inputs.

```js
function replay(){
 const g=[[0,2,3,3],[2,0,1,1]],F=[[0,1,2,3]],N=[],M=new Map([[F[0].join(),0]]);
 for(let i=0;i<F.length;i++)N.push(g.map(h=>{const f=h.map(x=>F[i][x]),k=f.join();if(!M.has(k)){M.set(k,F.length);F.push(f);}return M.get(k);}));
 for(const [obs,c] of [[f=>new Set(f.map(x=>x>>1)).size,[2n,0n,1n]],[f=>new Set(f).size,[-2n,2n,-1n,2n]]]){
  const V=[F.map(f=>BigInt(obs(f)>1))];
  for(let j=0;j<c.length;j++)V.push(N.map(([a,b])=>V.at(-1)[a]+V.at(-1)[b]));
  if(V.at(-1).some((x,i)=>x!==c.reduce((a,b,j)=>a+b*V[j][i],0n)))throw Error("recurrence");
 }
 const classes=["P","Q","A","B","C","D"], classOf=(i,j)=>{
  if(i===j)return i<2?0:1;
  const a=Math.min(i,j),b=Math.max(i,j);
  return a===b?0:a===0&&b===1?4:a===2&&b===3?5:a===0?2:3;
 };
 let tested=0;
 for(let m=1n;m<=40n;m++)for(let q=0n;q<=m;q++){
  const s=m-2n*q,theta=4n*m*m+s*s;
  const predicted=[m**3n,m**3n,q*(theta+s*m),q*(theta-s*m),2n*q*m*m,2n*q*m*m];
  for(let i=0;i<4;i++)for(let j=i;j<4;j++){
   const got=Array(6).fill(0n);
   for(let a=0;a<2;a++){got[classOf(g[a][i],g[a][j])]+=m-q;got[classOf(g[a][i],g[1-a][j])]+=q;}
   const k=classOf(i,j),ct=classes[k];
   const match=ct==="P"?[m-q,m-q,2n*q,0n,0n,0n]:ct==="Q"?[m-q,m-q,0n,2n*q,0n,0n]:
     ct==="A"?[0n,0n,m-q,m-q,q,q]:ct==="B"?[0n,0n,q,q,m-q,m-q]:
     ct==="C"?[q,q,2n*(m-q),0n,0n,0n]:[m-q,m-q,0n,2n*q,0n,0n];
   if(got.some((x,i)=>x!==match[i]))throw Error("lumping");
  }
  const A=[0n,0n,0n,0n,0n,0n],seen=new Set();
  for(let i=0;i<4;i++)for(let j=i;j<4;j++){
   const k=classOf(i,j);if(seen.has(k))continue;seen.add(k);
   for(let a=0;a<2;a++){A[classOf(g[a][i],g[a][j])]+=predicted[k]*(m-q);A[classOf(g[a][i],g[1-a][j])]+=predicted[k]*q;}
  }
  if(A.some((v,i)=>v!==2n*m*predicted[i]))throw Error("stationarity");tested++;
 }
 return {monoid:F.length,tested};
}
console.log(replay());
```
