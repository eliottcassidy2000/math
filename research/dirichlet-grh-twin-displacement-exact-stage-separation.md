# Dirichlet GRH and twin displacement: exact separation with matched residue quotas

**Result.** There are infinite artificial prime tapes having identical complete residue histograms on each of a sequence of common stages, and all satisfying even O_q(log X) fixed-modulus discrepancy. Within these exact common histograms, one can independently prescribe *every* admissible twin count on each sufficiently late stage. The two endpoints give no distance-two pairs at all versus at least \(X^{1-o(1)}\) such pairs up to X. The separation holds even when the tapes are encoded in ordinary regular tournament towers whose normalized edit distance goes to zero. This does not assert logical independence for the actual primes.

## 1. Exact stage capacities

For large j put I_j = [j²,(j+1)²) intersected with the integers, K_j = floor(sqrt(log j)), and L_j = lcm(1,...,K_j). Write W_j for the integral of 1/log(t) over the stage. In each unit class modulo L_j put exactly m_j = floor(W_j / phi(L_j)) marks and in every other class put zero. Leave three sites at either end blank; no distance-two pair crosses stages. Take earlier stages empty.

Fix a sufficiently large stage and abbreviate L=L_j, m=m_j. An admissible residue edge has the form (a,a+2 mod L), with both endpoints units. These edges are a matching: since 3 divides L, a unit class has at most one of a-2 and a+2 also a unit; L≥6 excludes loops or a doubled undirected edge. Thus the upper bound on pairs is exactly m times the number E_L of admissible edges. By CRT, E_L = product over p^v exactly dividing L of p^(v-1) times (p-2) for odd p, with the factor for 2^v equal to 2^(v-1).

Every integer from 0 to m E_L is attainable. Split the target into integers r_e between 0 and m. For each admissible edge choose r_e distinct interior integer pairs (n,n+2) realizing it. Distinct residue edges have disjoint endpoints; on one edge an integer has only one possible marked partner (the other displacement has residue divisible by 3). These preselected pairs therefore produce exactly the target. Complete the quotas by choosing sites one class at a time, blocking every existing mark and its ±2 neighbors. In the target class there are at most m already occupied sites and 2m sites blocked by the two adjacent classes. There are ≍j/L interior sites per class, even after reserving room for the right endpoint of a pair. Moreover L ≤ K^K = j^o(1) and L/phi(L) ≤ product_{h=2}^K h/(h-1) = K. Hence m/(j/L) = O(K/log j) tends to zero, making both the preselection and greedy completion possible.

The maximum is at least m because each odd prime omits at most two residues in the search for a and CRT combines admissible choices (and at 2 choose odd). Summing m_j ≫ j/(L_j log j) over a constant fraction of the completed stages gives at least X^(1-o(1)) pairs. Choosing all zero gives none. Intermediate stage choices are independent.

## 2. Same GRH-scale first-order estimates

Fix q and a unit class b. Eventually q divides every L_j. The map of unit groups is surjective with fiber size phi(L_j)/phi(q). Thus the stage count in b is exactly m_j phi(L_j)/phi(q) on *every* tape, differing from W_j/phi(q) by at most phi(L_j)/phi(q). Summing completed-stage errors up to X gives O_q(X^(1/2+epsilon)) for every epsilon>0 since L_j=j^o(1), and the partial stage costs O(sqrt X). Finite early exceptions contribute O_q(1). This includes the q=1 total. The classical explicit-formula estimate has this scale for the actual prime tape under Dirichlet GRH ([Ethan Simpson Lee, original article](https://academic.oup.com/qjmath/article/74/4/1505/7240642)). Conversely, for the actual prime tape, fixed-modulus power bounds of this form imply Dirichlet GRH: orthogonality, partial summation and prime-power reinsertion give the corresponding estimates for the character sums of the von Mangoldt function; the Mellin expression for the logarithmic derivative then excludes zeros to the right of 1/2, and the functional equation gives the other half. There is no Euler product being asserted for these synthetic tapes.

## 2a. Logarithmic discrepancy with the same exact interval

The same capacity proof works with shorter stages and cumulative, rather than stagewise, rounding. Set consecutive endpoints b_1 sufficiently large and b_{j+1}=b_j+ceil((log b_j)^2); now take K_j=floor(sqrt(log log b_j)), L_j=lcm(1,...,K_j). Let A(x) be the integral from 3 to x of 1/log(t), and set m_j=floor(A(b_{j+1})/phi(L_j))-floor(A(b_j)/phi(L_j)). As L_j=(log b_j)^o(1), m_j is asymptotic to log(b_j)/phi(L_j). The number of sites per class is asymptotic to (log b_j)^2/L_j, so the same greedy proof applies. For a fixed q, sum completed-stage counts in each contiguous run with constant L_j. Once q divides L_j, the rounding telescopes on the run because each stage has the same number phi(L_j)/phi(q) of lifts. Run error is at most phi(L_j)/phi(q). There are at most K_j changes through b_j, so all completed-run and completed-stage errors together are (log X)^o(1). The final partial stage contributes O(log X), because the total number of marks in a whole stage and the total baseline mass there are both O(log X). Thus all tapes obey O_q(log X) at every X. There are ≫X/(log X)^2 completed stages in [X/2,X], each with m_j≥(log X)^(1-o(1)); selecting maximal capacities gives at least X/(log X)^(1+o(1)) twin pairs. Exact equal-quota stage histograms are preserved.

## 3. Readout in an ordinary odd regular tournament

Use a permanent apex and one (+,-) pair for each token n≥4 and each anchor (an observation anchor (q,b) and reference anchor q). Each pair forms an oriented triangle apex → + → − → apex. Between any two pairs use a four-cycle, with signed off-diagonal block sigma times [[1,-1],[-1,1]]; set the reverse block by skew symmetry. Each pair adds one win and one loss to every prior vertex, so every odd stage is regular. Insert one token at every integer stage and at most O(log X) anchor pairs by stage X, putting the anchors in a fixed enumeration at powers of two. A pair's edges are assigned once, when both endpoints are present.

For observation anchor and token use sigma=2a_n-1, where a_n=1 if n is marked and n≡b mod q and 0 otherwise. For reference and token use sigma=2b_n-1, where b_n is the change of floor(integral from 3 to n of dt/log(t), divided by phi(q)) since n-1. It is a bit because the integral increment is less than 1. With u=e_+-e_- at each pair and signed adjacency S, the comparison (u_observation-u_reference)^T S sum_{n≤X}u_n is exactly 8 times the residue prefix count minus 8 times the floored baseline. The symbol sum starts at 4. The measurement uses no weighted edges; the marks specify the selector. One missing ingredient for a twin-pair count is the bilinear displaced read sum_{n+2≤X} a_n a_{n+2} on the total-tape q=1 bits (take the q=1 observation block at both ends of each test).

Holding all non-observation blocks fixed, two tapes change only O(X log X) arcs on boards of Θ(X) vertices. Thus any fixed unmarked finite induced-subtournament density agrees up to o(1). The same stage differences of the marked reads also agree exactly even before a limit, at every modulus which divides that stage's L_j. Exact *all-prefix* marked reads would recover the tape by differences, so the failure here is for first-order asymptotic bounds, stage histograms, or unmarked dense limits, not for access to all labelled prefix values.

### Related archive mechanisms

- [Marked edit formulation and sparse-gap tape](https://github.com/eliottcassidy2000/translations/blob/3f4e27a471b70f7b4c536f5429b71879b37c5d56/dirichlet-grh/marked-edit-distance-and-twin-prime-gap.md): the one-sided synthetic counterexample is already known here. The matched-histogram, two-sided sharp interval above is the additional result.
- [Weighted triangle circulation](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/triangle-circulation.md): the centered equal-time residue quadratic differs from displacement-two correlation; a joint quadratic is not automatically the right joint quadratic.
- [Centered permutation bank](https://github.com/eliottcassidy2000/translations/blob/b5a2d78ba99ec0abf5af0cc52a59197a3a58774c/dirichlet-grh/permutation-bank-and-palette-contrasts.md): its inversion preserves each one-point residue vector, hence all common stage vectors, without supplying the missing placement inside a stage.

## Finite replay (JavaScript)

The replay checks every attainable pair count in five toy stages and the exact contrast and odd regularity through 64 tokens. The test reference is a deterministic bit word; the proof applies to the integral reference because it, too, is a bit word.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const assert=(b)=>{if(!b)throw Error('failed')};
let stages=0, residueChecks=0, boardChecks=0;
for (const L of [6,30,60,210,420]) {
  const units=Array.from({length:L},(_,a)=>a).filter(a=>gcd(a,L)===1);
  const pairs=units.filter(a=>gcd(a+2,L)===1);
  const lo=7, hi=lo+30*L, m=4;
  const pos=a=>Array.from({length:hi-lo-6},(_,k)=>lo+3+k).filter(x=>x%L===a);
  for(let t=0;t<=m*pairs.length;t++) {
    const P=new Set(); let left=t;
    for(const a of pairs) {
      const r=Math.min(left,m); left-=r;
      pos(a).filter(x=>x+2<hi-3).slice(0,r).forEach(x=>{P.add(x);P.add(x+2)});
    }
    for(const a of units) {
      let c=[...P].filter(x=>x%L===a).length;
      for(const x of pos(a)) if(c<m && !P.has(x) && !P.has(x-2) && !P.has(x+2)) {P.add(x); c++;}
      assert(c===m);residueChecks++;
    }
    assert([...P].filter(x=>P.has(x+2)).length===t);stages++;
  }
}
for(let len=0;len<=64;len++) {
  const pairs=len+2,N=2*pairs+1, S=Array.from({length:N},()=>Array(N).fill(0));
  const edge=(i,j,s)=>{S[i][j]=s;S[j][i]=-s};
  const bits=(i,k)=>i===0 ? Number(k%7===0||k%9===2) : Number(k%6===3);
  for(let i=0;i<pairs;i++) {
    const u=2*i+1;edge(0,u,1);edge(u,u+1,1);edge(u+1,0,1);
    for(let j=i+1;j<pairs;j++) {
      const v=2*j+1, s=i<2&&j>=2 ? 2*bits(i,j-2)-1 : ((i+j)%2?1:-1);
      for(let a=0;a<2;a++)for(let b=0;b<2;b++)edge(u+a,v+b,s*(a===b?1:-1));
    }
  }
  for(const row of S){assert(row.reduce((a,b)=>a+b,0)===0);boardChecks++;}
  let value=0,target=0;
  for(let k=0;k<len;k++) {
    const v=2*k+5;
    for(let i=0;i<4;i++) value+=([1,-1,-1,1][i])*(S[i+1][v]-S[i+1][v+1]);
    target+=8*(bits(0,k)-bits(1,k));assert(value===target);boardChecks++;
  }
}
console.log({stages,residueChecks,boardChecks});
```
