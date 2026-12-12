# Rule 30 right-edge query certificates: independent pairs and clustered runs

Take a bi-infinite fair independent input row for [Rule 30](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/README.md). Let \(I_t(j)\) be the indicator that toggling input \(j\) changes the output at its extreme left descendant \(j-t\) after \(t\) steps. This is a spatial law for the query certificates of the [unknown-input forward problem](https://github.com/eliottcassidy2000/math/commit/8ad27ebbbe4abb46274a1441df54629403221a6d), not a claim about the known single-seed center column.

**Exact laws.** For \(t\ge1\), \(I_t(j)\) has mean \(2^{-t}\). Pairs at any odd separation, and at separation two, are independent. But for \(k\ge2\) consecutive queried right edges,
\[
 \Pr(I_t(j)=I_t(j+1)=\cdots=I_t(j+k-1)=1)=2^{-(2t+k-2)}.
\]
In particular for \(t>1\) a triple is not jointly independent, and after an observed pair the number of further consecutive successes has the geometric tail \(2^{-u}\). Separation four gives instead
\[
 \Pr(I_t(j)=I_t(j+4)=1)=\tfrac t2\,4^{-t}\quad(t\ge2).
\]
At separation six the value is \(4^{-t}\) for \(t\le3\) and \(\tfrac34\,4^{-t}\) for \(t\ge4\). An exact \(2^{d-1}\)-state transfer gives the law at any positive separation \(d\).

## Pivots and runs

Use tilted lanes \(B_\ell(r)=A_\ell(r-\ell)\), where \(A\) is the ordinary evolution. Then
\[
 B_{\ell+1}(r)=B_\ell(r-2)\mathbin{\mathrm{xor}}
                   (B_\ell(r-1)\mathbin{\mathrm{or}}B_\ell(r)).
\]
Damage from \(j\) can reach \(B_\ell(j)\) only along the extremal chain: the two other parents are independent of input \(j\), and the OR transmits the change exactly when \(B_\ell(j-1)=0\). Thus \(I_t(j)=1\) is equivalent to \(B_\ell(j-1)=0\) for \(0\le\ell<t\). Each tested entry has leftmost input pivot \(j-1-2\ell\), on which it is permutative. Any fixed list of samples with distinct leftmost pivots has independent fair values: assign the other inputs and solve the pivot bits in decreasing order. This proves the marginal and the odd-separation pair law.

Write \(E_t(j)=\{I_t(j)=1\}\) and let \(E_0(j)\) be the sure event. For two lanes separated by two, if the two old outer lanes are both zero, the new right outer value is precisely the old intervening-lane value. Therefore
\[
 E_t(j)\cap E_t(j+2)=
 E_t(j)\cap E_{t-1}(j+1)\cap\{A_0(j+1)=0\}.
\]
The right-hand conditions have \(t+(t-1)+1=2t\) distinct pivots, proving independence at distance two. If both \(E_t(j)\) and \(E_t(j+1)\) hold, the extra condition for \(E_t(j+2)\) is just \(A_0(j+1)=0\). Run extension repeats this rule, appending one new initially untested zero to the right. The same fresh-bit argument gives the geometric tail. In fact the all-success constraints on the entire consecutive window force the unique all-zero initial word: the first two columns give distinct fair pivots filling their \(2t\) positions, and each extension contributes one additional right position.

## The conditional half-strip and exact transfer

Given \(B_\ell(0)=0\) for \(0\le\ell<t\), the lane \(B_\ell(-1)\) is still iid fair over those times, by its distinct pivots, and independent of the input on the positive lanes. The update \(B_{\ell+1}(1)=B_\ell(-1)\mathbin{\mathrm{xor}}B_\ell(1)\) makes lane 1 an iid input stream also, including its initial bit. This gives an exact finite strip experiment for the distant lane \(d\): first require its initial bit to be zero; all the \(d-1\) interior bits are fair. At each step apply the tilted rule, kill transitions that produce 1 on lane \(d\), and assign the new lane-1 bit freely. Numbering lanes \(1,\ldots,d-1\) by the low through high bits of \(x\), the integer
\[
 y=(x\ll2)\mathbin{\mathrm{xor}}\bigl((x\ll1)\mathbin{\mathrm{or}}x\bigr)
\]
contains all deterministic new bits in those positions and the new lane-\(d\) bit immediately above them. This is because lane 0 and the current lane \(d\) are both 0. Use weight 1 per surviving choice of the next low bit. From the all-ones row vector of size \(2^{d-1}\), apply \(t-1\) transfer steps; if the resulting total count is \(S_t(d)\), the joint probability is \(S_t(d)/2^{d+2t-1}\). The construction works even at \(d=1\), where one simply keeps the unique zero lane-1 choice each step.

For \(d=4\), denote lanes 1,2,3,4 by \(U,X,Y,V\). While \(V=0\), it remains zero on the next tick iff \(X=Y\). Starting from \(XY=00\), the next equal pair is \(00\) or \(11\) according as \(U=0\) or 1. Starting from \(11\), to stay equal requires \(U=0\), and leaves \(11\). Over the \(t-2\) tests after initial equality this permits \(t-1\) guide words from \(00\) and one from \(11\). The resulting conditional survival is \(t/2^{t+1}\); multiplying by \(2^{-t}\) proves the lag-four formula. For \(d=6\) the finite transfer gives totals \(32,32,32,24\), and the entire row vector at time four is fixed by the transfer. The replay checks this vector identity, so the lag-six law holds for all later times, not just through the audit limit.

## Replay

This checks 48 pair laws and 48 run laws against direct evolution on 2,784,600 initial words, and also checks the full invariant lag-six transfer vector.


```js
let pairChecks=0,runChecks=0,words=0;
function count(t, offsets) {
 const n=2*t-1+Math.max(...offsets),end=2**n;let count=0;
 for(let x=0;x<end;x++){
  let row=x,hit=true;
  for(let l=0;l<t&&hit;l++){
   const base=2*t-2-2*l;
   for(const d of offsets)if((row>>>(base+d))&1){hit=false;break}
   row^=(row>>>1)|(row>>>2);
  }
  count+=+hit;
 }
 words+=end;return count;
}
function advance(v) {
 const N=v.length,w=v.map(()=>0n);
 for(let x=0;x<N;x++)for(let b=0;b<2;b++){
  const y=(x<<2)^((x<<1)|x);
  if(!(y&N))w[((y&~1)|b)&(N-1)]+=v[x];
 }
 return w;
}
const sum=(v)=>v.reduce((s,a)=>s+a,0n);
for(let d=1;d<=8;d++){
 let v=Array(2**(d-1)).fill(1n);
 for(let t=1;t<=6;t++){
  const want=d%2?2n**BigInt(d-1):sum(v);
  if(BigInt(count(t,[0,d]))!==want)throw Error('pair '+t+','+d);
  if(d===4&&t>=2&&want!==4n*BigInt(t))throw Error('lag four');
  if(d===6&&want!==(t>=4?24n:32n))throw Error('lag six');
  v=advance(v);pairChecks++;
 }
}
for(let t=1;t<=6;t++)for(let k=2;k<=9;k++){
 const want=1; // The run probability is 2^-(2t+k-2), exactly one input in this window.
 if(count(t,Array.from({length:k},(_,i)=>i))!==want)throw Error('run');
 runChecks++;
}
let v=Array(32).fill(1n);for(let i=0;i<3;i++)v=advance(v);
if(v.some((x,i)=>x!==advance(v)[i])||sum(v)!==24n)throw Error('lag six invariant vector');
console.log({pairChecks,runChecks,words});
```
