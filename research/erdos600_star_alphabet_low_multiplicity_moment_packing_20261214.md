# One global squared moment reduces leaf multiplicity in exact-score clique lifts

The [three-registers-per-color construction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md), [color bundles](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md), and [isolated balancing sites](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) separate exact score from an alphabet-independent polynomial exponent. Here is an improvement in the explicit carrier-size cost: **for any fixed h≥1, use at most ceil(k/h)+2 physical sizes with O_k(N^(h+4)) base vertices**, where labels are at most N and the input has at most N candidates per color. The multiplicity of any one leaf size at one center is O_k(N^(h+2)). Only first moments are color-indexed; a single global second moment suffices. The digit guard is a count, not the maximum residual across the graph.

## Logical registers

Use variables u in {0,1,2} for vertices and cross-color edges. There are H=k+binom(k,2) groups, one per color for vertices and one per color pair for edges; write g(j)=0,…,H−1 for their distinct addresses. Impose total deficit H and read Σ_j u_j 2^g(j)=2^H−1. The canonical binary digit sum of the target is H. Every carry lowers digit sum by one, so a representation with total H has **no carries at all**, even though the group weights before the check can exceed two. Exactly one candidate of deficit one is picked per group. This also gives edge-incidence count k−1 at every color.

For color c, with chosen label z_c, retain one first moment:
$
\sum_{e\ni c}u_e\,\mathrm{id}_c(e)=(k-1)z_c.
$
Implement it with nonnegative coefficients: add (k−1)(N−id(v)) to each vertex candidate of that color, and use target (k−1)N. Retain just one squared moment:
$
\sum_c\sum_{e\ni c}u_e\,\mathrm{id}_c(e)^2
=(k-1)\sum_c z_c^2.
$
Use coefficient (k−1)(N²−id(v)²) on each vertex candidate, target k(k−1)N², and the sum of the two squared endpoint labels on an edge candidate. The global squared moment, the local first moments, and the exact group counts imply
$
\sum_c\sum_{e\ni c}u_e\bigl(\mathrm{id}_c(e)-z_c\bigr)^2=0.
$
Every summand is nonnegative, so no color can hide an endpoint error in another. This is the only place where the second moment was needed; it need not be kept separately port by port. Labels are distinct within a color and the edges form a simple graph, so solutions correspond bijectively to the multicolored cliques.

## Get the guard before unpacking

Bundle h first moments at a time, using radix β>HkN. In the first bundle append the global squared read and the binary group read, above the first-moment digits. Specifically, if it has m first moments, append β^m times (squared read + C·binary read), with C>2HkN². Let a_j be the resulting first-bundle coefficients and T its target, all nonnegative. Replace that bundle by coefficients D+a_j and target HD+T, with D>T+H max_j a_j. An empty candidate list can instead be answered directly.

Any solution first has total deficit at most H, by nonnegativity and T<D. Its remaining first-bundle value is then strictly below D, so the quotient forces total deficit exactly H. Now each first moment on either side is below β and each squared read below C, including in the other bundles. Decode by remainders, and apply digit sum to the binary group read. The converse holds by substitution.

For fixed h, β=O_k(N), C=O_k(N²), and both the coefficient and target of each packed equation are O_k(N^(h+2)). This includes the count guard D: it uses H and a maximum, **not the sum of coefficients over the graph**. No assumption about incidence is used to read the guard itself.

## Realize and balance

Use the isolated-reservoir realization above, with d=ceil(k/h) equations, and rewrite the deficit equations in signs x=1−u. Let a_ij be the same nonnegative packed coefficients, and let T_i now denote signed targets. Take M candidate centers of size B^(d+1), a_ij private leaves of size B^i−1 at center j, and one private size-one page at each center–leaf edge. All other sites mentioned next are isolated. Set A=Σ_ij a_ij and R=A+M−H, and add R movable isolated sites of the same size as the centers. If M<H there is no clique, so handle it directly. All movable fibers stay positive. The base is cap one (each base edge is in a unique triangle). In the actual blow-up the page count of an edge is the size of its unique third fiber, so the original lift has cap r=B^(d+1), and every unit move has cap at most r+1. The actual lift is not cap one; only the base is. The cap r here may grow with the input.

In the score formula the candidate center terms are Σ_i B^i Σ_j a_ij x_j; the ordinary leaf terms have coefficient B^(d+1)+1. Eligible edge cross terms are x_j times the leaf sign. Set the target to
$
A B^{d+1}+\sum_i T_i B^i + A + \sum_i T_i .
$
Take B larger than 100(1+M+A+|Σ_i T_i|+Σ_i |T_i|). The bounded signed digit differences decode independently. The high digit forces every ordinary leaf to +1, the middle digits impose the packed equations, and the low digit is then automatic. The isolated sites have score zero and must all be −1 by balance, since the other signs sum to A+M−H=R. Thus the realization is parsimonious. There are d+2 sizes and O(M+A+R)=O_k(N^(h+4)) base vertices. Size labels retain only O_k(log N) bits; the improvement concerns actual leaf replication, not the bit size of the radix.

This does not make h=k a fixed-degree reduction. Nor does it resolve Erdős #600: it improves the size–multiplicity tradeoff for one compact exact-score model.

## Archive transfer

- The [erased-dyadic binomial ledger](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md) treats carries as a real loss of mark information. Here the conserved total deficit rules out any carry, even when there is no prior per-slot bound.
- The [port Gram/Pell note](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/port_gram_tournament_pell_reciprocity_20261209.md) distinguishes the marked information that must survive from a scalar trace. Here local first moments are indispensable to this argument, while a sum of nonnegative **centered** square defects can safely be read by one scalar. This is not a claim about arbitrary scalar second moments.

## Independent exact replay

The following checks the packed registers, not just the unbundled constraints. It exhausts 9,471,816 ternary assignments across 68 cases, finding 76 successful assignments, each independently checked for exact group counts and endpoint consistency. To reproduce, run this JavaScript with BigInt support.

```javascript
function registers(k,N,V,E,h) {
  // V entries [color,id], E entries [index,index].
  const C=k*(k-1)/2,H=k+C,M=V.length+E.length;
  const nb=BigInt(N),kb=BigInt(k-1),rad=BigInt(H*2+1);
  const ps=(a,b)=>{if(a>b)[a,b]=[b,a];return a*(2*k-a-1)/2+b-a-1;};
  const col=V.map(([c])=>c).concat(E.map(([v,w])=>k+ps(V[v][0],V[w][0])));
  const unit=col.map(j=>1n<<BigInt(j));
  const bound=2n*BigInt(H)*BigInt(k)*nb*nb+1n;
  const square=V.map(([,i])=>kb*(nb*nb-BigInt(i)**2n)).concat(E.map(([v,w])=>BigInt(V[v][1])**2n+BigInt(V[w][1])**2n));
  const sqtarget=BigInt(k)*kb*nb*nb;
  const mom=Array.from({length:k},(_,c)=>V.map(([d,i])=>d===c?kb*(nb-BigInt(i)):0n).concat(E.map(([v,w])=>BigInt((V[v][0]===c?V[v][1]:0)+(V[w][0]===c?V[w][1]:0)))));
  const mt=kb*nb;
  const beta=rad*BigInt(k)*nb+1n;
  const coeff=[],target=[];
  for(let p=0;p<k;p+=h){
    const take=Math.min(h,k-p);
    let row=Array(M).fill(0n), t=0n, b=1n;
    for(let c=p;c<p+take;c++,b*=beta){row=row.map((a,j)=>a+b*mom[c][j]); t+=b*mt;}
    if(p===0){
      row=row.map((a,j)=>a+b*(square[j]+bound*unit[j]));t+=b*(sqtarget+bound*((1n<<BigInt(H))-1n));
      const D=1n+t+BigInt(H)*row.reduce((x,y)=>x>y?x:y,0n);
      row=row.map(x=>x+D);t+=BigInt(H)*D;
    }
    coeff.push(row);target.push(t);
  }
  return {coeff,target,H,col};
}
function audit() {
 let g=0,assign=0,solutions=0;
 for(let k=2;k<=3;k++){
   const V=Array.from({length:2*k},(_,i)=>[i>>1,1+(i&1)]);
   const pool=[];for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(V[i][0]!==V[j][0])pool.push([i,j]);
   const masks=k===2?Array.from({length:16},(_,i)=>i):[0,17,110,179,302,640,817,1131,2122,2634,3140,3260,3510,3946];
   for(const mask of masks){
    const E=pool.filter((_,j)=>mask>>j&1); if(E.length>7)continue;
    for(let h=1;h<=k;h++){
     const {coeff,target,col,H}=registers(k,2,V,E,h),M=col.length;g++;
     const cnt=Array(H).fill(0),u=Array(M).fill(0),S=target.map(t=>-t);
     function go(j) {
      if(j===M){
       const legal=cnt.every(c=>c===1)&&E.every(([v,w],e)=>!u[V.length+e]||(u[v]===1&&u[w]===1));
       if(S.every(a=>!a)!==legal)throw Error("mismatch");
       assign++; if(legal)solutions++;return;
      }
      for(let x=0;x<3;x++){u[j]=x;go(j+1);if(x<2){cnt[col[j]]++;S.forEach((_,i)=>S[i]+=coeff[i][j]);}}
      cnt[col[j]]-=2; S.forEach((_,i)=>S[i]-=2n*coeff[i][j]);
     }
     go(0);
    }
   }
 }
 return {g,assign,solutions};
}
console.log(audit());
```
