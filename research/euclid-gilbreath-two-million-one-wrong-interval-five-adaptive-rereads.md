# One wrong interval reply: five adaptive attempts with rereads

At the same [two-million-gap row-161 fixture](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md), with the ten inherited tests fixed, one arbitrary wrong interval answer costs **five adaptive attempts when rereads are allowed**, versus [six fixed](https://github.com/eliottcassidy2000/math/blob/3d3ae243134ea8393620c3abc6f77a0d650d1eab/research/shannon-gilbreath-two-million-tetrahedral-one-wrong-interval-bank.md). No new divisibility tests, terminal location or exact gap reads. The test is whether row 161 is the actual binary row, not identification of an arbitrary wrong row.

## Lower bound, even allowing other intervals and exact sum replies

The four pure bad-pair witnesses from the two-interval theorem have disjoint cut ranges. An interval detects such a witness iff exactly one endpoint belongs to that witness's cut range, so its exact sum can distinguish at most two of the four. Along the honest actual transcript every bad witness must have at least two distinguishing queries; otherwise it can impersonate that transcript with one lie. With at most four queries, all four witnesses must have exactly two incidences and every query must distinguish exactly two of them.

Keep the first three replies on that path honest. At the last query choose one of its two incident witnesses and change the fourth reply to the truthful reply for that witness. This transcript is consistent both with the actual tape lying on the fourth query and with the alternative tape lying on its other distinguishing query. No algorithm can decide after four. The argument works with interval sums or yes/no functions of their values.

## Upper bound: a small exact decision tree

Use cuts indexed A,B,C,D = (1094424,1319933,1319943,1319945). Ask whether the sum over the half-open interval between the named cuts matches its actual residue mod 3. Normalize their half-gap-sum displacements by 2: A and B have values 0 or −1, C and D have values 0 or +1. An interval's correct response is “match” precisely when the two displacements are equal. Whenever all four are zero the two-interval certificate forces the row. We strengthen what the tree certifies: all four displacements are zero, ignoring any extra nonzero assignments that might happen to yield the right row.

Each node below is [[left,right], match-branch, mismatch-branch]. Labels 0,1,2,3 stand for A,B,C,D respectively. “different” means the four cuts are not all exact, so this certificate does not assert the actual row on that branch; “same” certifies the actual row. For the intended promise problem (certifying the actual row despite one lie on its reports), false acceptance is impossible. If deciding exactly whether the row is binary also on good-but-shifted tapes, further tests may be needed on the “different” branch.

```js
const T=[[0,1],[[0,2],[[1,3],[[2,3],"same",[[2,3],"same","different"]],[[0,3],[[1,3],"same","different"],"different"]],[[0,2],[[0,3],[[1,2],"same","different"],"different"],"different"]],[[0,1],[[0,2],[[0,3],[[1,2],"same","different"],"different"],"different"],"different"]];
const S=Array.from({length:16},(_,s)=>[0,1,2,3].map(i=>((s>>i)&1)*(i<2?-1:1)));
function check(t,s,lies,d=0){
 if(d>5)throw Error("depth");
 if(typeof t==="string"){
  if((t==="same")!==(s===0))throw Error("incorrect decision");
  return;
 }
 const [[a,b],yes,no]=t,match=S[s][a]===S[s][b];
 check(match?yes:no,s,lies,d+1);
 if(lies)check(match?no:yes,s,lies-1,d+1);
}
for(let s=0;s<16;s++)check(T,s,1);
```

Some branches reuse an interval. This proves five with physical rereads; it does not claim five when a repeated interval is forbidden. The larger six-cut automaton including all three alternatives for B has 32 reachable marked displacement patterns: B's three bits can step from −1 to 0 but not back. Treating those three cuts as identical would silently turn an invalid no-reread substitution into a repetition.

## Exact tradeoff if no extra cut may be named

The displayed tree uses **at most one repeat per branch**. One repeat really is necessary for a five-attempt tree restricted to the six intervals on A,B,C,D, even if we require only rejection of the four pure witnesses. The latter make exactly one of the four cut displacements nonzero. Thus their five-state transcript game already proves the restricted lower bound. Erdős separately [uses five distinct intervals by allowing a fifth cut](https://github.com/eliottcassidy2000/math/blob/896215629426a8245faacbcda856f52a9290a76f/research/erdos-gilbreath-row161-five-adaptive-noisy-intervals.md). These are different resources: one extra cut versus one repeated interval.
```js
const Q=[];
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)Q.push((1<<(a+1))|(1<<(b+1)));
const memo=new Map();
function possible(A,B,M,d){
 if(!((A|B)&1)||(A|B)===1)return true;
 if(!d)return false;
 const key=[A,B,M,d].join();if(memo.has(key))return memo.get(key);
 for(let i=0;i<Q.length;i++)if(!(M>>i&1)){
  const q=Q[i],n=M|(1<<i);
  if(possible(A&~q,(B&~q)|(A&q),n,d-1)&&possible(A&q,(B&q)|(A&~q),n,d-1)){
   memo.set(key,true);return true;
  }
 }
 memo.set(key,false);return false;
}
if(possible(31,0,0,5))throw Error("unexpected no-repeat tree");
```
Here A holds hypotheses that have used no lie, B those that have spent it. The disjoint masks update directly by comparing the query to the reported reply. The upper tree works against the full displacement cube, not just these five states.
