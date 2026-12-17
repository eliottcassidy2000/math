# The full 24-flag classifier needs no rereads at its optimal depth

The [total-checksum star](https://github.com/eliottcassidy2000/abstract-structures/blob/78b5ac677e23baec6c59ebc565ddab07fc205b7e/research/gilbreath-full-classification-one-lie-adaptive-star.md) gives n+2 adaptive XORs against one wrong report for any Boolean test, and n+2 is necessary if the passing set has odd size. The apparent extra read when rereads are forbidden can sometimes be removed: wait to choose the checksum until the observed star is known.

For n≥3 read the n coordinate bits, obtaining y, and let J be the set of indices i such that f(y+e_i)≠f(y). If J is empty, return f(y). Assume J is a proper subset. Choose two different non-singleton query supports Q,R with

    J ⊆ Q,   Q∩R=J.

If |J|≥2 take Q=J and R=J∪{i} for i outside J. If J is a singleton choose distinct i,k outside J and take Q=J∪{i}, R=J∪{k}. Query Q. When its answer agrees with y, any possible one-bit error in y is outside Q and hence cannot affect the decision. Otherwise the lie is spent, and x−y is either zero (the checksum lied) or a unit direction inside Q (one coordinate lied). Query R honestly. Its difference from R(y) is precisely the needed decision flip. Neither read repeats a coordinate or the other read.

The proper-star condition is **also necessary in the coordinate-first architecture** for a no-reread n+2 bound. If some y has J=[n], a checksum omitting i lets both the truthful y (lie unused) and y+e_i (lie spent) survive the agreeing branch with opposite outputs. One more query cannot separate them because y can imitate the other answer. So Q must be [n]. On the disagreeing branch all n+1 star possibilities remain, and only the very same support [n] distinguishes its center from every neighbor. This rules out n+2 in that architecture, not every possible adaptive change of basis.

For a conjunction of disjoint OR clauses with at least one clause of size ≥2 and at least one other clause, no star is full. At a passing word, flipping one of two chosen bits of the nonsingleton clause must leave it passing. At a failing word, flipping a bit outside any already failed clause leaves it failing. The number of passing assignments is odd: each clause of size b contributes 2^b−1 patterns. Thus the general mixed-pair lower bound applies **without** any restriction on query architecture, and the no-reread upper bound matches it.

The 24-flag menu [through 6,553,903](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) has 14 compulsory flags and disjoint OR groups of sizes 2,3,2,3. Therefore the optimal adaptive depth for classifying every repair, with one wrong reply and **no repeated mask**, is **26**, versus 29 fixed. The largest sensitivity is 18, attained at a passing record with exactly one 1 in each nontrivial clause. The construction needs fan-in at most 19; that fan-in is optimal within the coordinate-first, depth-26 architecture, since the first extra query must contain all 18 sensitive positions and at least one of the two extra queries must differ outside them. This is a readout theorem and does not change the prime endpoint.

```js
const parity=x=>{let p=0;while(x){x&=x-1;p^=1;}return p;};
let N=0;
for(const parts of [[1,2],[2,2],[1,1,3],[1,2,3],[1,1,2,3],[2,3,2,3]]){
 let n=0;const blocks=parts.map(b=>{const mask=((1<<b)-1)<<n;n+=b;return mask;});
 const all=(1<<n)-1,f=x=>+blocks.every(b=>x&b);
 for(let x=0;x<=all;x++)for(let lie=-1;lie<=n+1;lie++){
  const y=x^(lie>=0&&lie<n?(1<<lie):0);let J=0;
  for(let i=0;i<n;i++)if(f(y)!==f(y^(1<<i)))J|=1<<i;
  if(J===all)throw Error('full star');let ans=f(y);
  if(J){const O=all^J,i=O&-O,j=(O^i)&-(O^i),single=(J&(J-1))===0;
   const q=single?J|i:J,r=single?J|j:J|i;
   if(q===r||!(q&(q-1))||!(r&(r-1)))throw Error('repeat');
   const a=parity(x&q)^+(lie===n), b=parity(x&r)^+(lie===n+1);
   if(a!==parity(y&q))ans^=b^parity(y&r);
  }if(ans!==f(x))throw Error('wrong answer');N++;
 }
}console.log(N);
```

The replay checks 15,584 observed-word and fault cases on six representative clause structures.
