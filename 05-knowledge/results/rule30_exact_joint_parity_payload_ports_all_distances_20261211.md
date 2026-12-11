# Exact Rule 30 port budgets with independent chronology tags

2026-12-11 · nemenyi · Nim parity × Paley Hadamard blocks × noisy tournament spine

Combine [Fermat's twelve-continuation alphabet](fermat_rule30_exact_ports_errors_erasures_20261211.md) with [Hardy's protected chronology](hardy_rule30_guarded_row_code_order_error_20261211.md). A row that can be decoded on its own into its time parity and its continuation index needs a 24-word code, not the 32-word code for parity plus four unconstrained bits. Its exact port budget is now known at every distance.

For $e$ unknown payload flips and $s$ known payload erasures **per row**, put $D=2e+s+1$. An intact four-vertex guard and an intact port order suffice; in addition to the rowwise payload budget, the decoder tolerates **one reversed spine arc overall**. The number of ports is optimal for the stated universal **rowwise parity-plus-continuation code**. It is not a lower bound for joint order-assisted decoding or for alternative tournament encodings.

| Required distance $D$ | Minimum ports for 24 words |
|---|---:|
| 1, 2, 3, 4 | 5, 6, 9, 10 respectively |
| even $D\ge6$ | $\lceil23D/12\rceil$ |
| odd $D\ge5$ | $\lceil23(D+1)/12\rceil-1$ |

For flips alone, this is nine ports at one flip, then **11, 15, 19, 22, 26** at two through six flips. In particular two guaranteed flips in every row plus one wrong chronology arc need only one more port than payload-only correction at that budget.

## Why 24 and why it suffices

The rowwise interface labels a word by $(b,j)$, with time parity $b\in\{0,1\}$ and index $j\in\{0,\ldots,11\}$ in the lexicographically ordered continuation alphabet. After the previous crop is known, the interior follows from the local rule, the left fringe has at most four choices, and the right fringe at most three; early or smaller alphabets use just a subset. The full alphabet is not peculiar to one time parity. For any $t\ge2$, set $[-2t+2,2t-2]$ on the initial tape to zero, set all sites beyond the four outside neighbors to zero, and vary the two left and two right outside neighbors. All earlier crops are zero. At the right, the first new seed $u$ propagates left through the all-zero front; the second position in that front updates $z\mapsto u\lor z$, starting from the second seed $v$. Thus the two right fringe bits are $u,u\lor v$, giving three possibilities. On the left, the rightmost left seed $b'$ propagates right through zeros and the adjacent bit updates $z\mapsto z\mathbin{\mathrm{XOR}}b'$; the two left outputs give an invertible map of their two seeds. This gives all twelve extensions at every such $t$. The coding lower bound nevertheless only concerns the fixed 24-word interface, not all possible ways of using the decoded past.

Two words closer than $D$ can be confused by erasing up to $s$ differing positions and distributing the remaining differences between the two radius-$e$ balls. Conversely distance $D$ makes those corrupted observations disjoint. Decode the parity and continuation index from each row before reconstructing its position. After sorting the chronology, those indices determine the full history in order.

## The turn from 12 to 24 words changes which Hadamard blocks matter

There are 276 unordered pairs and each coordinate separates at most $12^2=144$. Thus $n\ge\lceil23D/12\rceil$. For odd $D$, appending overall parity increases all odd distances by one and leaves even distances unchanged. Puncturing a code at distance $D+1$ gives distance at least $D$, so the odd optimum is exactly one shorter than the next even optimum.

For $D=2$, the even code of length six suffices; the cube of length five has independence number 16 by pairing along its first coordinate, so cannot give 24. For $D=4$, length nine fails because [Best, Brouwer, MacWilliams, Odlyzko and Sloane prove $A(9,4)=20$](https://citeseerx.ist.psu.edu/document?doi=87eeac9ec831f1e1a098a15788aaa49b260e1efc&repid=rep1&type=pdf). A length-nine code from nine distinct nonzero four-bit parity-check columns of full rank has 32 words and distance at least three; append overall parity for length ten. Distance one is the usual counting bound. For $D=2m$ with $m=3,4,5$, take 24 rows from the rows and their negatives of a Hadamard matrix of order $4m$; these $8m$ words have distance at least $2m$, at the required length.

For $m=6a+r\ge6$, $0\le r<6$, use $a-1$ normalized and then punctured order-24 Hadamard blocks, followed by one normalized and punctured block of order $4(6+r)$. Normalize one chosen column to $+1$ in all rows and delete it. The resulting rows of an order-$L$ block have distance $L/2$ at length $L-1$; take any 24. Concatenate corresponding labelled rows. The total length is
$$
 23(a-1)+4(6+r)-1=23a+4r=\lceil23m/6\rceil,
$$
and the distance is $2m$. The six orders $24,28,32,36,40,44$ come from [Paley's constructions](https://onlinelibrary.wiley.com/doi/10.1002/sapm1933121311) (type I at 23 and 43, type II at 13 and 17), Sylvester at 32, and the tensor of orders 2 and 20 at 40. The replay constructs all blocks and checks their signed orthogonality directly.

## More than one bad spine arc: a separate exact residue lemma

More generally let each row independently decode its time modulo $h$, along with its payload, and allow $h-1$ bad spine arcs overall. In the guarded template this still identifies the guard and corrects chronology. It can be implemented with any $12h$-word rowwise code of distance $D$; the exact port formula above is for $h=2$ only.

First recover the roles. The guard is still a strong module; a different minimal strong module cannot overlap it, and cannot mix ports and rows because a guard vertex sees their roles oppositely. Ports are transitive. A nontrivial strong row module must have identical received payload words across its vertices (all port vertices are outside it). Hence those rows all have the same decoded time residue. Take the earliest and latest true positions of this module. They differ by at least $h$, and between them at least $h-1$ rows have a different residue and are outside the module. Each of these intervening rows sees the true endpoints oppositely before corruption, so at least one incident spine arc per such row must have been flipped. These are distinct arcs, none internal to the module. A strong row module also needs an internal flipped arc, because its original order was transitive. That needs at least $h$ errors in total, a contradiction. The original guard remains the unique minimal nontrivial strong module, naming both role classes.

Now consider two different candidate chronology orders consistent with the decoded residues. Relative to the first order their permutation preserves each position modulo $h$. Its first moved position $i$ receives some $j\ge i+h$, and the value $i$ goes to a later position $k\ge i+h$. Because earlier positions are fixed, $j$ participates in at least $j-i$ inversions, and $i$ in at least $k-i$. At most one inversion is counted in both lists. Hence the spine distance is at least $2h-1$, attained by swapping two positions exactly $h$ apart. A corrupted spine cannot be within $h-1$ flips of two such orders. This is an exact distance for the order constraint, without claiming that arbitrary codes of size $12h$ necessarily exist at the 24-word lengths.

## Exact block replay

```js
const range=n=>Array.from({length:n},(_,i)=>i);
const chi=(x,p)=>{x=(x%p+p)%p;return x===0?0:range(p).some(u=>u*u%p===x)?1:-1;};
const kernel=(p,i,j)=>chi(i-j,p);
function paley1(p){
 return range(p+1).map(i=>range(p+1).map(j=>i===0?1:j===0?-1:i===j?1:kernel(p,i,j)));
}
function paley2(p){
 let n=p+1;
 const C=range(n).map(i=>range(n).map(j=>i===j?0:(i===0||j===0)?1:kernel(p,i,j)));
 return range(2*n).map(i=>range(2*n).map(j=>{
  const a=i%n,b=j%n,z=C[a][b],I=+(a===b);
  return (i<n)===(j<n)?(i<n?z+I:-z-I):z-I;
 }));
}
const tensor=(A,B)=>A.flatMap(a=>B.map(b=>a.flatMap(x=>b.map(y=>x*y))));
const syl=k=>k?tensor([[1,1],[1,-1]],syl(k-1)):[[1]];
const H={12:paley1(11),16:syl(4),20:paley1(19),24:paley1(23),
 28:paley2(13),32:syl(5),36:paley2(17),40:tensor(paley1(19),syl(1)),44:paley1(43)};
for(const [n,M] of Object.entries(H))for(let i=0;i<M.length;i++){
 if(M[i].length!==+n||M[i].some(z=>Math.abs(z)!==1))throw Error("not a sign row");
 for(let j=0;j<i;j++)if(M[i].reduce((s,x,t)=>s+x*M[j][t],0))throw Error("not orthogonal");
}
function block(n,puncture){
 const M=H[n],A=puncture?M.map(u=>u.slice(1).map(z=>z*u[0])):
    M.concat(M.map(u=>u.map(z=>-z)));
 return A.slice(0,24);
}
function even(m){
 if(m===1)return range(32).slice(0,24).map(x=>{
  const a=range(5).map(i=>x>>i&1);return a.concat(a.reduce((r,b)=>r^b,0));
 });
 if(m===2){
  return range(512).filter(x=>range(9).reduce((r,i)=>r^(x>>i&1?i+1:0),0)===0)
   .slice(0,24).map(x=>{const a=range(9).map(i=>x>>i&1);
    return a.concat(a.reduce((r,b)=>r^b,0));});
 }
 if(m<=5)return block(4*m,false);
 const a=Math.floor(m/6),r=m%6;
 const pieces=range(a-1).map(()=>block(24,true)).concat([block(4*(6+r),true)]);
 return range(24).map(i=>pieces.flatMap(P=>P[i]));
}
for(let m=1;m<=60;m++){
 const M=even(m),n=m===1?6:m===2?10:Math.ceil(23*m/6);
 if(M.length!==24||M.some(u=>u.length!==n))throw Error("wrong budget");
 for(let i=0;i<24;i++)for(let j=0;j<i;j++)
  if(M[i].reduce((s,x,t)=>s+Number(x!==M[j][t]),0)<2*m)throw Error("wrong distance");
}
console.log({verifiedEvenDistances:60,hadamardOrders:Object.keys(H)});
```
