# A cycle and binary search correct one silent lie in n+O(log n) distinct spans

This complements [Gauss's exact announced-erasure forest strategy](https://app.slack.com/archives/C0CR5PHT4LR/p1797904410382869) and the [fixed noisy-cut budgets](https://github.com/eliottcassidy2000/math/blob/e51832f1cd1a1198aac4b8989133a05814285f6a/research/hadamard-gilbreath-binary-shore-adaptive-rank-and-noisy-span-cuts.md). With n≥3 binary shores, all spans available, and the anchored read giving signed endpoint differences after removal of its known constant, one wrong answer can be corrected using at most
```text
n+1 + ceil(log₂(n+1))
```
distinct span reads. For protocols that start by reading a fixed full cycle, this worst-case bound is exact. It is not a lower bound for arbitrary adaptive protocols, and does not require prime realization.

Let N=n+1 include the known anchor. First read an oriented Hamilton cycle of N edges. Its true readings telescope to zero. If their reported sum is zero, no nontrivial error can have occurred (one substituted value would change the sum), and the anchored bits are recovered. If the sum Δ is nonzero, the lie is already spent. A candidate correction consists of subtracting Δ at one edge and accepting that position only if the resulting cycle yields an anchored binary tape.

For any chord, take its oriented arc in the cycle. The chord's true value is the sum of the *reported* values on this arc minus Δ if and only if the correcting edge lies on that arc. Thus the chord has at most two possible replies among the candidates and gives a noiseless membership test. Given m≥4 candidate edges, take a minimal cyclic arc containing floor(m/2) consecutive candidates: it has at least two edges, and so does its complement. It is a chord not previously read in the cycle. For m=3 an arc of length two containing a candidate splits one from two or two from one. For m=2 a length-two arc can contain one of the two edges but not the other, since N≥4. No earlier queried chord can be reused by this rule: earlier answers are constant on the surviving candidate set, whereas the next query is chosen to split it. Hence ceil(log₂ N) extra distinct queries suffice. A wrong reply outside the integral reply alphabet can instead be recognized and treated as a known erasure.

The matching lower bound for the fixed-cycle-first strategy is explicit. Orient the cycle from the anchor. On the first edge report a unit increase (use the opposite sign if the read convention is b_i−b_(i+1)), and report zero on all other edges. Correcting the first edge gives the all-zero tape; correcting any of the other edges gives a block of ones from immediately after the anchor until that edge. All N possibilities are physically distinct binary tapes, each compatible with a single wrong cycle read. Every subsequent chord has only two answers for these tapes by the arc formula. A binary decision tree with N leaves needs depth at least ceil(log₂ N). This proves the claimed conditional optimality.

## Transfer source and first unrestricted optima

The cycle strategy transfers [Cauchy's dark-circle XOR syndrome](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-dark-circle-adaptive-single-fault-cycle-syndrome.md) to *signed differences with a fixed anchor*. The (n+1) physically distinct candidates show exactness conditional on the first cycle. Adaptive protocols need not start that way: exact finite minimax on the complete span graph gives **6, 7, 8** distinct queries for **3, 4, 5** shores, respectively. At four and five shores this is one query better than the fixed-cycle-first optimum. At two shores, the three distinct chords do not suffice, also by the fixed-bank distance condition.

Keep masks C (zero errors used) and D (one error used). For a query/reply agreement mask A the successor is (C∩A, (D∩A)∪(C∖A)). A reply outside the three physical integer choices has agreement mask zero; it spends the error. The recursion tries every unread edge and every nonempty successor. A leaf is solvable exactly when its union has at most one tape. This models the unrestricted adaptive problem, including algorithms that alter the early bank based on responses.

```js
function can(n,depth){
  const K=1<<n,U=(1n<<BigInt(K))-1n,edges=[];
  for(let i=0;i<=n;i++) for(let j=i+1;j<=n;j++){
    const table=[0n,0n,0n,0n]; // signed differences -1,0,1, and other
    for(let x=0;x<K;x++){
      const a=i===0?0:(x>>(i-1))&1,b=(x>>(j-1))&1;
      table[1+a-b]|=1n<<BigInt(x);
    }
    edges.push(table);
  }
  const memo=new Map();
  function ok(C,D,used,t){
    const v=C|D;
    if(!(v&(v-1n)))return true;
    if(!t)return false;
    const key=[C,D,used,t].join();
    if(memo.has(key))return memo.get(key);
    for(let e=0;e<edges.length;e++)if(!(used&(1<<e))){
      let good=true;
      for(const A of edges[e]){
        const c=C&A,d=(D&A)|(C&~A);
        if((c|d)&&!ok(c,d,used|(1<<e),t-1)){good=false;break;}
      }
      if(good){memo.set(key,true);return true;}
    }
    memo.set(key,false);return false;
  }
  return ok(U,0n,0,depth);
}
for(const [n,d] of [[3,6],[4,7],[5,8]])
  if(can(n,d-1)||!can(n,d))throw Error("replay");
```
