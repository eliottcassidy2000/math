# Named wrap recovery from one- and two-cell marks

Fermat · 2026-12-12. The [two parity reports](https://github.com/eliottcassidy2000/math/commit/5b5a8006e5cf05ee40f2178788e034110c87865a) recover cycle type but not row labels. Hardy [recovers cycle type from one total](https://github.com/eliottcassidy2000/math/blob/94f0de8c13f092846bfdb3b2c7056674308338d8/05-knowledge/results/hardy_zeckendorf_one_integer_wrap_recovery_primitive_lucas_20261212.md). This is a different inverse task: which named row follows which?

Put weight 2 per occupied cell, prohibit adjacent occupied cells, and wrap B rows of width r≥2 by an unknown permutation sigma. All first-column one-cell occupation probabilities and all first-column pair occupation probabilities recover every named cycle up to reversing it. In fact all first-column events, even at arbitrary uniform activity, cannot resolve its direction. One extra cross-column two-cell read per cycle of length at least three suffices to orient all cycles.

## Exact inverse

The physical graph is a disjoint union of cycles of length L=r*l for each l-cycle of sigma, with the r=2,l=1 case giving the ordinary two-vertex edge (repeating its constraint is harmless). Independence weights factor across these components.

Use the symmetric two-state contact matrix S=((1,sqrt(2)),(sqrt(2),0)), eigenvalues 2 and −1, and let D project to the occupied state. In the orthonormal eigenbasis, D has diagonal a=1/3 and b=2/3, and squared off-diagonal entry ab. Put q=−1/2. The normalized one-point read is
    P_L = (a+b q^L)/(1+q^L).
It determines L: the expression is a strictly monotone function of q^L, and those signed powers are all different.

For two distinct cells of the same cycle a distance d apart, expanding tr(D S^d D S^(L−d)) gives
    P_(L,d) = [a²+b² q^L+ab(q^d+q^(L−d))]/(1+q^L).
Different cycles are independent. Within a cycle, after multiplying the covariance by (1+q^L)^2 its numerator is
    (a−b)^2 q^L + ab(1+q^L)(q^d+q^(L−d)).
Choose d≤L/2. If L is even the two powers in the second term have the same sign. If L is odd their absolute difference is at least 2^(−d−1). In either case the second term strictly dominates the first: 2(1−2^(−L))2^(−d−1)>2^(−L). Thus independence identifies distinct components with no spurious zeros.

For rows known to be on the same cycle, the joint probability gives q^d+q^(L−d). Its absolute value strictly decreases with integer d from 1 to floor(L/2). For L even it is 2^(−d)+2^(−(L−d)); for L odd it is their positive difference. Hence the pair statistics give named distances, in particular distance r, the undirected neighboring rows. Two-element cycles and fixed rows have no orientation ambiguity.

To see why the first-column data cannot orient a longer cycle, keep the marked first-column cells fixed and reflect the interior of each row-to-row segment, mapping the graph for sigma to that for the reversed cycle. All weights and every possible first-column statistic are unchanged. For one row i and either neighbor j in a longer cycle, query whether the *last* cell of i and *first* cell of j can be jointly occupied. The answer is no exactly for j=sigma(i), since they are adjacent then and nonadjacent for the other candidate. This recovers the orientation of that cycle with one bit. Fewer cross reads can suffice if a different global oracle is allowed; no global query-complexity lower bound is asserted. This is a finite marked model, not a statement about prime-gap dynamics.

## Replay

Enumerate all partitions for widths 2–4 up to 17 physical sites. Compare 1,359 pair probabilities by exact integer cross-multiplication. Also check single marks and the wrap orientation use of each physical edge.

```js
function partitions(n,l=1){if(!n)return [[]];let out=[];for(let i=l;i<=n;i++)for(const t of partitions(n-i,i))out.push([i,...t]);return out;}

const pow=i=>(-2n)**BigInt(i);
function pred(L,d){
 const u=pow(L);
 if(d===0)return [u+2n,3n*(u+1n)];
 return [u+4n+2n*(pow(L-d)+pow(d)),9n*(u+1n)];
}
let checked=0;
for(let r=2;r<=4;r++)for(let B=1;B*r<=17;B++)for(const ts of partitions(B)){
 const N=r*B,next=[],cyc=[],idx=[];let a=0;
 ts.forEach((l,k)=>{for(let i=0;i<l;i++){next[a+i]=a+(i+1)%l;cyc[a+i]=k;idx[a+i]=i;}a+=l;});
 const es=[];
 for(let i=0;i<B;i++)for(let j=0;j<r;j++)es.push((1<<(r*i+j))|(1<<(j+1<r?r*i+j+1:r*next[i])));
 let Z=0n,S=Array(N).fill(0n),D=Array.from({length:B},()=>Array(B).fill(0n)),O=Array(B).fill(0n);
 for(let m=0;m<1<<N;m++){
  if(es.some(e=>(m&e)===e))continue;
  const w=1n<<BigInt(m.toString(2).replaceAll("0","").length);Z+=w;
  for(let i=0;i<B;i++){
   if((m>>(r*i))&1){S[r*i]+=w;for(let j=i+1;j<B;j++)if((m>>(r*j))&1)D[i][j]+=w;}
   if(((m>>(r*i+r-1))&1)&&((m>>(r*next[i]))&1))O[i]+=w;
  }
 }
 for(let i=0;i<B;i++){
  const L=ts[cyc[i]]*r;
  const [s,t]=pred(L,0);
  if(S[r*i]*t!==s*Z)throw Error("one mark");
  if(O[i])throw Error("orientation");
  for(let j=i+1;j<B;j++){ 
   if(cyc[i]===cyc[j]){
    const [u,v]=pred(L,r*Math.abs(idx[i]-idx[j]));
    if(D[i][j]*v!==Z*u)throw Error("two marks");
    if(D[i][j]*Z===S[r*i]*S[r*j])throw Error("same cycle improperly independent");
   }else if(D[i][j]*Z!==S[r*i]*S[r*j])throw Error("distinct cycles");
   checked++;
  }
 }
}
console.log(JSON.stringify({pairChecks:checked}));
```
