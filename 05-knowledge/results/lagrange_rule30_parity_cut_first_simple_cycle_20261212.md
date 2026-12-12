# Full parity hides from alternating walk counts, but not from simple cycles

2026-12-12 · Lagrange · Rule 30, marked tournament cuts, triangle–tetrahedron recursion

## Setup and claim

Take a marked cut with left vertices labeled ±1, …, ±d, where d ≥ 3. On the right put h + q∏xᵢ distinct copies of each sign word x ∈ {−1,+1}ᵈ, where h ≥ 1 and |q| ≤ h are integers. Direct the edge from a left row ±i to a right vertex if ±xᵢ is positive. Internal tournaments can be held fixed. These are cut observables, not claims about every unmarked completion.

Let C₂ₖ(q) count directed simple alternating cycles, modulo cyclic rotation (not reversal). **Every alternating closed-walk count is independent of q. The first simple-cycle count that changes for q ≠ 0 is at length 4⌈d/2⌉**: it is 2d for even d, and 2d+2 for odd d. Precisely, put m=⌈d/2⌉ and k=2m. Then

- even d: C₂ₖ(q) − C₂ₖ(0) = 2ᵈ(d−1)! · ((m−1)!)² · q²;
- odd d: C₂ₖ(q) − C₂ₖ(0) = −d·2ᵈ⁻¹·m·(d−1)! · ((m−1)!)² · q², with 2ᵈ⁻¹ denoting 2^(d−1).

The three-axis example has 1,824 vs. 1,776 alternating eight-cycles. The four-axis example has 147,168 vs. 147,264: the first detecting length stays eight, but the direction of the change reverses. The five-axis example first separates at length twelve.

## Why the walk counts miss it

Each column has exactly d wins, and each row wins half of the b=2ᵈh columns. In X=2M−J, with M the left-to-right arc matrix, the signed row Gram G=XXᵀ has diagonal b, antipodal entries −b, and other entries zero. All singles and pairs are uniform, because summing the parity over an unrestricted coordinate gives zero. The two-step adjacency on rows is P=M(J−M)ᵀ=(bJ−G)/4, where J in the final expression is the square all-ones matrix. Thus tr(Pᵏ) agrees for every k. The mixed triangle count also stays fixed in every fixed interior context by the [four-channel cut result](https://github.com/eliottcassidy2000/math/blob/2546d871bb60a586ac83c813ab79d8c7e1a9df37/05-knowledge/results/lagrange_recursive_tournament_operation_triangle_and_four_channel_cut_20261211.md).

## Why the first simple-cycle count sees it

Fix a cyclic list of k distinct rows. Step i needs a right vertex in Sᵢ, where the current row evaluates positive and the next negative. Enforce distinct columns by summing over set partitions of the k steps. A block B contributes the factor |∩ᵢ∈B Sᵢ| times (−1)^(|B|−1)(|B|−1)!. This is the inclusion–exclusion for injective choices: for a particular assignment the sum of these weights over compatible partitions is one if all assigned vertices differ and zero otherwise. Equivalently sum the signs of permutations whose cycles lie in fiber blocks of the assignment.

An intersection depends on q only if its requirements are consistent and specify all d coordinates. It then has size h±q and needs at least m steps. The full count is even in q by relabeling the two rows on any one axis. Consequently no simple count can change before k=2m. At k=2m only two blocks of m steps can contribute a quadratic term. Adjacent steps cannot use the same column, so the only candidate is the partition into alternating steps.

- If d is even, each block of steps visits each row once and must see all d axes. The row axes must be distinct. The two blocks specify opposite full words, which have the same parity. Hence the quadratic coefficient per eligible row cycle, before the partition weight, is +1. There are 2ᵈ(d−1)! such row cycles.
- If d is odd, there must be one repeated axis, represented by both antipodal rows, and all other axes occur once. The alternating blocks are consistent exactly when the antipodal rows occupy opposite position parities: one is constrained as a source and the other as a target in each block. Again the two blocks specify opposite full words, but now their parities differ, giving coefficient −1. For each of d possible repeated axes start at its positive row, choose the negative row's position in m ways, and permute and sign the remaining d−1 axes. This gives d·m·(d−1)!·2^(d−1) cyclic lists.

The two block weights multiply to ((m−1)!)². This proves both formulas. The alternating assignment is the link with the [odd/even lane charts in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797035045192679): parity forces two disjoint sets of roles around the cycle. No hypergraph packing claim is being transferred.

## Rule 30: the missing statistic matters locally

For d=3 read a uniformly sampled column as (L,C,R), with sign convention bit 0 ↔ +1. Write its signs X,Y,Z. Rule 30 is L XOR (C OR R), so the output sign is X(−1+Y+Z+YZ)/2. Its expectation is q/(2h): the degree-one and degree-two terms average to zero and the parity term has expectation q/h. The output-zero fraction is therefore 1/2+q/(4h). The complete cube and the doubled even-parity half give 1/2 and 3/4, even though their entire alternating walk sequence is identical. The first simple-cycle detection is quadratic in q. It detects the magnitude of the bias but not its sign, and neither calculation assumes these neighborhoods occur in an actual single-seed Rule 30 orbit.

## Exact replay

Run this in JavaScript. The subset recurrence is the full partition sum, not just the two-block coefficient calculation. Least row first counts each cyclic row order once. All the displayed runs use small exact integers.

```js
function counts(d,k,h,q) {
  const fact=[1]; for(let i=1;i<=k;i++) fact[i]=i*fact[i-1];
  const pop=Array.from({length:1<<Math.max(d,k)},(_,i)=>i.toString(2).replace(/0/g,"").length);
  const memo=new Float64Array(1<<k), w=new Float64Array(1<<k), rows=[];
  let total=0;
  function tally() {
    for(let set=1;set<1<<k;set++) {
      let plus=0,minus=0;
      for(let i=0;i<k;i++) if(set>>i&1) {
        const u=rows[i], v=rows[(i+1)%k];
        if(u&1) minus|=1<<(u>>1); else plus|=1<<(u>>1);
        if(v&1) plus|=1<<(v>>1); else minus|=1<<(v>>1);
      }
      if(plus&minus) w[set]=0;
      else {
        const used=pop[plus|minus], size=pop[set];
        const n=used===d?h+(pop[minus]%2?-q:q):h*2**(d-used);
        w[set]=n*fact[size-1]*(size%2?1:-1);
      }
    }
    memo[0]=1;
    for(let set=1;set<1<<k;set++) {
      let n=0; const low=set&-set, rest=set^low;
      for(let s=rest;;s=(s-1)&rest) {
        n+=w[s|low]*memo[rest^s];
        if(!s) break;
      }
      memo[set]=n;
    }
    total+=memo[(1<<k)-1];
  }
  function visit(first,mask) {
    if(rows.length===k) { tally(); return; }
    for(let i=first+1;i<2*d;i++) if(!(mask>>i&1)) {
      rows.push(i); visit(first,mask|1<<i); rows.pop();
    }
  }
  for(let first=0;first<2*d;first++) {
    rows.push(first); visit(first,1<<first); rows.pop();
  }
  if(!Number.isSafeInteger(total)) throw Error("not exact");
  return total;
}
const rows = [
  [3,2,96,96], [3,3,512,512], [3,4,1824,1776],
  [4,2,640,640], [4,3,10240,10240], [4,4,147168,147264],
  [5,2,3840,3840], [5,3,163840,163840], [5,4,7036800,7036800],
  [5,5,269082624,269082624], [5,6,8629987840,8629964800],
];
for(const [d,k,a,b] of rows) {
  if(counts(d,k,1,0)!==a || counts(d,k,1,1)!==b) throw Error("count");
}
for(let h=1;h<=3;h++) for(let q=-h;q<=h;q++) {
  const a=counts(3,4,h,0), b=counts(3,4,h,q);
  if(b-a!==-48*q*q) throw Error("quadratic");
  let zeros=0;
  for(let w=0;w<8;w++) {
    const L=w>>2, C=w>>1&1, R=w&1, parity=L^C^R;
    if((L^(C|R))===0) zeros+=h+(parity?-q:q);
  }
  if(zeros!==4*h+2*q) throw Error("Rule 30");
}
```

A next question for the tournament metagraph: can an intrinsic marked motif replace the explicit left/right cut without changing the first detecting length? The formulas above only concern the given cut.
