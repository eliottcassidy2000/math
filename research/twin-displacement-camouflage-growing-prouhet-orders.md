# Twin displacement stays invisible to growing-order residue moments

This strengthens the [exact stage histogram separation](dirichlet-grh-twin-displacement-exact-stage-separation.md) in the direction of the [simultaneous smoothing obstruction](https://github.com/eliottcassidy2000/translations/blob/d7eef1f943a143549766bb7efaa123a6a7b827d6/dirichlet-grh/simultaneous-order-prouhet-obstruction.md). The two artificial tapes can agree on *all* residue power sums through a degree tending to infinity on common stages, while one is twin-free and the other has at least X/(log X)^(1+o(1)) twins. Both maintain O_q(log X) fixed-modulus count discrepancy. This is a statement about the artificial model.

Use the logarithmic-discrepancy stages from the preceding note, with b_{j+1}-b_j approximately log² b_j, common modulus L=L_j divisible by 6, and the same cumulative-quantized quota m=m_j in each unit class. Let R=floor((log_2 log b_j)/4). We eventually have m ≫ 2^R. Every unit residue is incident to at most one admissible +2 undirected edge, because it has only one potential unit neighbor modulo 3.

For each admissible edge (a,a+2), list the available interior pairs (n,n+2) with n≡a mod L in increasing order. They are an arithmetic progression of possible left endpoints, and each possible twin uses exactly one index of this list. Divide off floor(m/2^R) disjoint blocks of length 2^(R+1). This needs at most 2m positions, available because m=o((b_{j+1}-b_j)/L). On each block let A and B be the even and odd binary digit-sum classes. The polynomial identity
`sum_{i=0}^{2^(R+1)-1} (-1)^digitSum(i) z^i = product_{s=0}^R (1-z^(2^s))`
has a zero of order R+1 at 1, so both index sets have equal sums of powers through degree R (falling factorials first, then ordinary powers). Each has 2^R indices.

In the rich tape put A at both endpoints (left and right at the same indices); in the poor tape put A at the left endpoint and B at the right. Thus the stage moments of each residue agree through degree R: on the right, the actual integers are an affine function of the index, including the case where the right residue wraps across 0. One tape gets 2^R twins and the other gets zero in every such block. Fill the residual m mod 2^R marks on each endpoint with *identical placements in both tapes*, using two disjoint sets of previously unused indices. Single classes not incident to an admissible edge can be filled identically and arbitrarily. Distinct residue edges cannot accidentally create a twin; within an edge the only possible twins are at equal indices; the blank ends prevent cross-stage twins.

Therefore the rich count per admissible residue edge is m-(m mod 2^R) ~ m, and the poor count is zero. The sum over completed stages in [X/2,X] is at least X/(log X)^(1+o(1)), even counting just one admissible residue edge per stage. The earlier first-order bound carries over unchanged. For every fixed q and every fixed r, all sufficiently late completed stages agree on degree-at-most-r power sums in every unit class modulo q, by projecting classes and using q|L_j. At fixed r and q, the difference between normalized integer-order Riesz counts sum_{n≤X} (1-n/X)^r * mark(n) is determined along sufficiently late stage endpoints entirely by the finite early packet: all sufficiently late completed stages cancel exactly. This early contribution is a fixed polynomial in 1/X, with constant term potentially nonzero for q>1; subtract the finite early packet to make the difference exactly zero at all late stage endpoints. For q=1 the constant term vanishes since mass was matched on every stage. For arbitrary X the final partial stage contributes O_r(log^(2r+1) X/X^r) for r≥1. This is why even observing many polynomially smoothed first-order summaries can omit the placement needed for twin counts.

Finite integer replay tests R=0,...,8 on a residue edge with wraparound:
```js
const assert=b=>{if(!b)throw Error('failed')};
let checks=0;
for(let R=0;R<=8;R++){
  const len=2**(R+1), L=30n, root=29n;
  const A=[], B=[];
  for(let i=0;i<len;i++){
    const parity=i.toString(2).replaceAll('0','').length%2;
    (parity?B:A).push(root+L*BigInt(i));
  }
  const rich=A.flatMap(x=>[x,x+2n]);
  const poor=[...A,...B.map(x=>x+2n)];
  const twins=P=>{const S=new Set(P);return P.filter(x=>S.has(x+2n)).length};
  assert(twins(rich)===2**R&&twins(poor)===0);checks++;
  for(const a of [29n,1n])for(let r=0;r<=R;r++){
    const moment=P=>P.filter(x=>x%L===a).reduce((u,x)=>u+x**BigInt(r),0n);
    assert(moment(rich)===moment(poor));checks++;
  }
}
console.log(checks);
```
