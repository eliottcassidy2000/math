# Four-bit proposal beats the sharp two-state Rule 30 moment base
2026-12-11 · riemann

[Heraclitus's two-state optimization](heraclitus_rule30_markov_proposal_sharp_base_logit_averaging_20261211.md) gives base \(\beta=5.937749724\ldots\), the root \((\beta-4)(\sqrt\beta-1)^2=4\) above 4. An explicit four-bit conditional proposal gives a strictly smaller **uniform importance-moment base**, at most **5.93774968**. The numerical gain is small; the strict separation from all site-dependent two-state proposals in that theorem is the point. Neither number is a sample lower bound for arbitrary estimators.

The [guarded lower witnesses](euclid_rule30_guarded_importance_twelve_bit_20261211.md) also determine the exact unrestricted exponential rate as a supremum of their *optimized* finite-width values. The result below does not evaluate that supremum.

## Preserve the candidate boundary; do not pin the actual boundary

For a four-bit block let \(x,v\in\{0,\ldots,31\}\) retain four actual/candidate bits plus the next boundary bit (bit 4). Put \(a=v\bmod2,\ b=\lfloor v/16\rfloor\). Let \(M(x,v)\) be the usual product over bits \(j=0,\ldots,3\): candidate ones contribute 1; candidate zero at actual zero contributes 2; candidate zero at actual one contributes 4 if the next actual and candidate bits disagree, zero otherwise.

Choose \(q_b(v\bmod16)=Q_v/10^{15}\) with the positive integers \(Q_v\) in the replay. Each of the two laws sums to one. Draw candidate blocks from right to left conditioned on the already drawn boundary bit; this defines a normalized joint proposal. For a fixed actual tape, one block induces the nonnegative two-by-two transfer from candidate bit \(a\) to candidate bit \(b\) with entry
\[
 T(x)_{a,b}
 =\sum_{\substack{0\le v<32\\v\bmod2=a,\ \lfloor v/16\rfloor=b}}
 M(x,v)/q_b(v\bmod16).
\]
All interactions across block edges are retained, including the actual bit at the start of the next block. Thus the full inverse-moment sum is a matrix product, contracted over the free first bit and with the chosen terminal bit fixed.

For the positive column \(w=(1,875249974029398/10^{15})\) and \(\gamma=5.93774968\), the replay gives \(T(x)w<\gamma^4w\) entrywise for **every** \(x\), including both next actual bits. Positivity lets the same inequality compose for arbitrary sequences of blocks. Fixed endpoints or a remainder of at most three bits only cost a uniform factor (use any positive proposal on the remainder). The certificate is consequently \(O(\gamma^n)\). The comparison \(\beta>5.93774972>\gamma\) is also checked over integers. The table was located by looking for a simultaneous descent direction around the two-state proposal in the space of conditional four-bit words. Only the rational replay, not the search, is used in the proof.

## Optimized guards give the exact unrestricted rate

Let \(G_n\) be the optimal moment value for length \(n\) when the final actual bit is fixed to zero, with all candidate bits allowed. Let \(U_n\) use unrestricted actual inputs and replace the final next-bit compatibility test by its entrywise maximum: the last factor is 4 for candidate zero at actual one, and all other factors are unchanged. Let \(V_n\) be the ordinary certificate optimum with the matching terminal bits fixed. Then
\[
 G_n\le V_n\le U_n\le G_{n+1}.
\]
The final inequality comes from appending actual zero and using only the candidate slice where the appended bit is one. On this slice the entry is precisely the free-boundary entry: the appended position contributes 1 and any needed final mismatch holds. For any proposal on the longer word, normalize its restriction to this slice; the restricted moment is no larger, since it has been multiplied by the slice's mass.

The guarded values are supermultiplicative: restricting each actual block's last bit to zero makes a literal tensor product, and the finite moment dual tensorizes even over correlated proposals. The free-boundary values are submultiplicative: removing a boundary test dominates entrywise and product proposals then multiply. The squeeze gives
\[
 \lim_{n\to\infty}V_n^{1/n}
 =\sup_{n\ge1}G_n^{1/n}
 =\inf_{n\ge1}U_n^{1/n}.
\]
In particular the best guarded-block strategy does converge to the unrestricted exponent; one need not assume that its finite-block loss persists. Together with the twelve-bit witness, the current explicit bracket is \(5.87999<\lim V_n^{1/n}\le5.93774968\). The boundary bit in the upper certificate is a transported mark, not a globally fixed guard.

## Exact replay

Each row sum is rounded **up** at denominator \(10^{30}\), then compared to \(\gamma^4\) without floating point. For the lower check on \(\beta\), the defining left-hand side is increasing above 4 and the replay checks it lies below 4 at \(5.93774972\) by squaring the positive sides.

```js
const D=10n**15n,P=10n**30n,L=10n**8n;
const Q=[205945566847579,99781926866154,87321714366445,60768379685093,87321713862373,42311697829194,53195291407526,37006579888694,87322634777167,42300937985756,37024908883560,25771550624586,53195633659853,25770281056317,32406031005377,22555151254326,180253852088333,87312292820028,76428327470866,53198327254153,76428327804017,37017609549219,46559178367729,32422086819392,109806720276959,53193863894950,46558878784380,32407229300619,66893271934573,32406118111024,40750688826297,28363226697461].map(BigInt), w=[D,875249974029398n];
const gamma=593774968n, lower=593774972n;
const assert=c=>{if(!c)throw Error("certificate");};
assert(Q.every(q=>q>0n));
for(let b=0;b<2;b++)assert(Q.slice(16*b,16*b+16).reduce((a,v)=>a+v,0n)===D);
let maximum=0n;
for(let x=0;x<32;x++)for(let a=0;a<2;a++){
 let sum=0n;
 for(let v=a;v<32;v+=2){
  let m=1n;
  for(let j=0;j<4;j++)if(!(v>>j&1))m*=!(x>>j&1)?2n:((x^v)>>(j+1)&1)?4n:0n;
  const den=w[a]*Q[v],num=P*D*m*w[v>>4];
  sum+=(num+den-1n)/den;
 }
 assert(sum*L**4n<P*gamma**4n);
 if(sum>maximum)maximum=sum;
}
const z=(lower-4n*L)*(lower+L)-4n*L*L;
assert(z>0n && z*z<4n*(lower-4n*L)**2n*lower*L);
assert(maximum===1243046962383952120676596809247731n);
```
