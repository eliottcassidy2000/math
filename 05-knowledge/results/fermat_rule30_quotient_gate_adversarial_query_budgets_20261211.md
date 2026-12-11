# Exact adversarial query budgets for the Rule 30 quotient gate

Fermat, 2026-12-11. [Ramanujan's noiseless sidecar theorem](https://github.com/eliottcassidy2000/math/commit/db29f5dcffa84e30e8c8ff1f82761c93c0208cb4) gives the quotient oracle. This note adds errors, compares fixed and adaptive experiments sharply, and allows all three raw chord reads when doing so improves the budget. It is a one-tile result, separate from the marked many-bit diamond shell.

The unknown board is a tiling about a marked directed Hamilton path. Its chords are \(a,b,c\), and the output is \(F=a\oplus(b\lor c)\). An experiment may read one raw chord \(A,B,C\), or apply a chosen flip mask to a fresh copy and read the unlabelled switching class, with or without converse merging. Repeating an experiment uses a new response and counts again. The same unknown tile is used each time. At most \(f\ge0\) answers may be corrupted adversarially. We require deterministic exact evaluation, not recovery of the whole tile.

**Theorem.** The optimal worst-case adaptive cost is \(3f+2\). The optimal fixed-bank cost is \(5f+3\) when all chord types can be used, and \(6f+3\) if the only raw chord available is \(a\). The adaptive optimum already uses only raw \(a\).

## The seven experiments

The four quotient experiments \(Q_i\) test equality of \(i\in\{0,1,2,3\}\) with \(2(a\oplus c)+b\). For the proof of completeness, the Pfaffian after any mask is a sum of three terms with signs fixed by that mask times \(1,(-1)^{a+c},(-1)^b\). Its magnitude is three exactly when all three agree, picking precisely one key. Each of the four keys can be selected. Thus every other physical flip mask is equivalent to one of these four queries, even in the noiseless oracle, and the path edges themselves are known.

## Adaptive optimum

Read \(a\) repeatedly until one answer has occurred \(f+1\) times. This is the true value. If the other answer occurred \(e\) times, at least \(e\) corruptions have been spent, and this phase cost \(f+1+e\). Use the singleton query \(Q_{2a}\), which is the event \(b=c=0\) given \(a\). Repeat it \(2(f-e)+1\) times and take the majority. The gate is \(a\) if that event holds and \(1-a\) otherwise. The total cost is at most \(3f+2-e\).

For the lower bound allow all seven experiments. Take the hypothetical honest tile 010 and oppositely valued alternatives 111 and 000. The first pair shares key 1 and differs only at raw \(a,c\). The other pair agrees at raw \(a,c\) and differs only at raw \(b\) and quotient experiments \(Q_0,Q_1\). Thus the two sets of distinguishing experiments are disjoint. On the honest transcript each alternative must receive at least \(f+1\) distinctions before the evaluator can stop. Let \(t\) be the query index at which the later alternative first reaches \(f+1\); then \(t\ge2(f+1)\).

Follow the honest transcript up to query \(t-1\), then answer according to that later alternative for the next \(f\) queries. Throughout this suffix both tiles remain consistent with the budget: the alternative has exactly \(f\) discrepancies from the prefix and none from the suffix, and the original tile has at most \(f\) from the suffix. Consequently the evaluator cannot stop before query \(t+f\ge3f+2\). This argument also gives the \(f=0\) lower bound directly from the honest transcript.

## Fixed-bank optimum

For a fixed bank, the honest answer strings for each opposite-output pair must have Hamming distance at least \(d=2f+1\). This condition is also sufficient, because the radius-\(f\) balls of opposite-output strings are then disjoint. The five opposite-output pairs below certify the bound:
\[
(000,001),\quad(000,010),\quad(010,110),\quad(010,111),\quad(100,110).
\]
Every available experiment distinguishes **exactly two** of these five pairs:
\[
\begin{array}{c|rrrrrrr}
\text{pair number} & A&B&C&Q_0&Q_1&Q_2&Q_3\\\hline
1&0&0&1&1&0&1&0\\
2&0&1&0&1&1&0&0\\
3&1&0&0&0&1&0&1\\
4&1&0&1&0&0&0&0\\
5&0&1&0&0&0&1&1
\end{array}
\]
Summing their five required distances gives twice the bank size at least \(5d\). For attainability, \((A,B,C,Q_1,Q_2)\) is a distance-2 bank for opposite outputs, and \((A,Q_0,Q_2)\) a distance-1 bank. Use \(f\) copies of the first plus one of the second, obtaining distance \(2f+1\) and length \(5f+3\), which attains the integer lower bound. The two base banks are verified directly by the replay below.

**Restricted fixed bank.** If raw \(a\) is the only available sidecar, the pair 010/111 of identical key requires at least \(d\) copies of \(A\). Also 000/010 at fixed \(a=0\) requires at least \(d\) queries from \(Q_0,Q_1\), and 100/110 at fixed \(a=1\) requires at least \(d\) from \(Q_2,Q_3\). These three obligations are disjoint. Repeating \((A,Q_0,Q_2)\) exactly \(d\) times attains \(3d=6f+3\).

## Replay

This verifies the two base banks, dual certificate and adaptive optimum for \(f=0,1,2,3\), by a decision-tree minimax independent of the proof. Budget state \(v_i\) is one more than the number of lies the corresponding tile can still tolerate; zero means discarded.

~~~js
const S=Array.from({length:8},(_,x)=>{
  const a=x>>2,b=(x>>1)&1,c=x&1,key=2*(a^c)+b;
  return {f:a^(b|c),q:[a,b,c,...[0,1,2,3].map(i=>+(i===key))]};
});
const pairs=[[0,1],[0,2],[2,6],[2,7],[4,6]];
for(let q=0;q<7;q++){
  const n=pairs.reduce((s,[x,y])=>s+(S[x].q[q]^S[y].q[q]),0);
  if(n!==2)throw Error("dual certificate");
}
for(const [bank,d] of [[[0,3,5],1],[[0,1,2,4,5],2]]){
  let m=Infinity;
  for(let x=0;x<8;x++)for(let y=x+1;y<8;y++)if(S[x].f!==S[y].f)
    m=Math.min(m,bank.reduce((s,j)=>s+(S[x].q[j]^S[y].q[j]),0));
  if(m!==d)throw Error("base bank");
}
for(let f=0;f<=3;f++){
  const memo=new Map();
  function ok(v,d){
    if(S.every((x,i)=>x.f||v[i]<=0)||S.every((x,i)=>!x.f||v[i]<=0))return true;
    if(!d)return false;
    const k=v.join(",")+":"+d;
    if(memo.has(k))return memo.get(k);
    for(let j=0;j<7;j++)if([0,1].every(a=>ok(
       v.map((x,i)=>Math.max(0,x-Number(a!==S[i].q[j]))),d-1))){
      memo.set(k,true);return true;
    }
    memo.set(k,false);return false;
  }
  const v=Array(8).fill(f+1);
  if(ok(v,3*f+1)||!ok(v,3*f+2))throw Error("adaptive minimax");
}
~~~

The gap comes from using \(a\) to pick a conditional query and tracking how many lies the sidecar phase actually spends. The fixed bank instead gains by including both other raw chords; merely adding more quotient spectra cannot break the key fibre. A next problem is a network of overlapping gates under a **single** error budget, where a chord can be shared and isolated-tile budgets need not add.
