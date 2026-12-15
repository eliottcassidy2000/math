# Exact adaptive Arf repair with one unspent-error candidate

Use the [mixed-noise Arf model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/db36d1b476de1c85ebe5b27f1e2c61d710fd1b39/sources/witt-arf-parallel-repair-one-candidate-unspent-error.md): M affinely independent candidate addresses over even F_q, independent free readout forms L_i, and sign Tr(L_i) plus a known offset depending on i. Only the distinguished baseline i=0 may lie once. At each node we may choose a scalar linear read in the free coordinates with arbitrary affine offsets at the candidate addresses (possible by their affine independence). Let C_D be the maximum M solvable by D adaptive scalar reads.

**Exact capacity.** C_0=C_1=C_2=0, C_3=1, and for D≥4,
```text
C_D = 1 + (q−1) sum_(j=2)^(D−2) (q^j−1).
```
For binary reads this is C_D=2^(D−1)−D for D≥3. Thus three and four binary candidates both need four reads, five through eleven need five, and twelve through twenty-six need six. This is exact for all mixed linear strategies within this repair branch; it does not optimize the preceding opening.

## Constructing the tree and handling address-only first reads

Ask one address digit, assigning zero to the baseline. The zero branch remains the same model, so it can include C_(D−1) total candidates. Each other branch includes a baseline that definitely spent its lie, plus its assigned honest candidates, so can safely include q^(D−2) total by the [exact spent-error feedback bound](https://github.com/eliottcassidy2000/math/blob/e299a56e264262a00a7da8cdbb7e7858b437ce60/research/ramanujan_arf_spent_lie_checksum_parallel_adaptive_exact.md). There are q−1 such branches. Conversely every address-only first read has exactly these restrictions. The singleton baseline is read three times.

## Mixed first reads: the general bound

If the first read has nonzero free part B, every first reply remains possible for every candidate. Restrict to truthful transcripts and fix the first reply; candidate free spaces are then parallel affine hyperplanes. The surviving linear forms are their classes modulo B. Removing at most one candidate makes these classes independent (if B lies in the original span, remove a candidate with nonzero coefficient in B). The spent-error lower bound on that independent subset gives M≤q^(D−2)+1. This is no larger than the displayed construction for D≥5 and every even q, or for D≥4 and q≥4. It remains to prove the tiny base cases, including fully mixed reads.

## Why three reads never suffice for two candidates

With two remaining reads any two opposite-sign fixed baseline inputs with one lie each can be made to share a transcript: use the first input's answer on the first read and the second input's answer on the second read along the chosen branch. Therefore the first read must determine L_0 for the truthful baseline, i.e. its free part is a nonzero multiple of L_0. Otherwise some true first reply retains both signs with a lie unspent.

Fix that reply. If the second read has a free part outside span(L_0), an opposite-sign baseline that lied on read one and a truthful baseline with its lie still available can give the same second reply: both affine slices have all possible second answers. Then any third truthful reply of the spent baseline can be mimicked by the unspent one, a contradiction. So the second read's free part is in span(L_0). Follow the second reply of the honest alternative; its L_1 remains free, and a baseline remains feasible (a truthful first reply leaves enough allowance to imitate this second reply). To compute the honest sign the last query needs a nonzero L_1 direction modulo L_0. That query takes every field value on a surviving baseline slice of fixed L_0. Its truthful replies therefore overlap both possible sign classes of the honest alternative. This is impossible. The argument also proves C_D=0 below three with a baseline alone.

## Binary depth four cannot fit five

Suppose B≠0 is the first free part and M=5; otherwise the address-only bound gives four. Fix a first reply and follow only truthful inputs on four candidates whose output forms remain independent modulo B. They exist by the mixed bound. If B is proportional to L_0 take all four honest candidates. Otherwise the four can be chosen to include baseline, by dropping a nonbaseline coefficient of B if needed.

In the remaining depth-three binary tree (pad early leaves with dummy reads), all eight leaves are saturated on these four truthful candidates. Indeed every leaf of new free-part rank k covers at most k·2^(d'−k)≤2^(d'−1) such inputs, with d' the free dimension after the first reply, and the total is precisely eight times this cap. Each sign therefore occupies exactly four leaves. Now restrict a truthful baseline further to a fixed L_0 value, giving sign σ and one lie still available. For each of its free vectors, the no-lie transcript plus the three choices of one lie produce four distinct leaves, all of sign σ. These must be the same set of all four σ leaves. Their split across the next answer is 3 versus 1, with three inside the truthful side. Since that split is fixed, the baseline's true next answer cannot vary on this fixed-L_0 slice. The second free part B' lies in span(B,L_0).

There are two cases. If B' lies in span(B), on each of the four truthful slices it is a fixed address read. Each nonempty resulting branch has equal amounts of the two signs: all four selected output forms were free on their initial slices. Since the leaves are saturated, each next-answer branch has two leaves of each sign, contradicting the 3:1 split. If B' does not lie in span(B), then B is not proportional to L_0 and the selected four include the baseline. Each of the four slices is halved by the second answer. In either resulting branch three types still split their mass equally between signs; for the baseline one sign gets its entire half-slice. In units of per-leaf capacity, the sign volumes in that branch are 3/2 and 5/2, not integers. That contradicts saturation. Thus four is exact at binary depth four.

The recurrence and these bounds prove the formula by induction. This is a finite marked sign-read theorem: it has no implications for scalar norm returns or descent. The sharp binary lower bound uses leaf saturation, not the assumption that the strategy first identifies the address.

Binary minimax sanity check (normalizing the independent L_i to coordinates; the affine constant for each candidate can be incorporated into its coordinate):
```js
function game(M,D){
const size=1<<M;
let unspent=0n,spent=0n,labels=0n;const one=i=>1n<<BigInt(i);
for(let i=0;i<M;i++)for(let w=0;w<size;w++){const t=one(i*size+w);if(i)spent|=t;else unspent|=t;if(w>>i&1)labels|=t;}
const all=unspent|spent, reads=[];
for(let A=0;A<size;A+=2)for(let B=0;B<size;B++){
 let p=0n;
 for(let i=0;i<M;i++)for(let w=0;w<size;w++){
  let z=(A>>i&1),u=w&B;while(u){z^=1;u&=u-1;}
  if(z)p|=one(i*size+w);
 }
 if(p)reads.push(p);
}
const memo=Array.from({length:D+1},()=>new Map());
const pure=S=>(S&labels)===0n||(S&(all^labels))===0n;
function rec(U,S,d){
 if(pure(U|S))return true;if(!d)return false;
 const key=(U<<BigInt(M*size))|S;if(memo[d].has(key))return memo[d].get(key);
 let yes=false;const seen=new Set();
 for(const p of reads){
  const q=all^p, U0=U&q,U1=U&p,S0=(S&q)|(U&p),S1=(S&p)|(U&q);
  let v0=(U0<<BigInt(M*size))|S0,v1=(U1<<BigInt(M*size))|S1;
  if(v0>v1)[v0,v1]=[v1,v0];
  const t=(v0<<BigInt(2*M*size))|v1;if(seen.has(t))continue;seen.add(t);
  if(rec(U0,S0,d-1)&&rec(U1,S1,d-1)){yes=true;break;}
 }
 memo[d].set(key,yes);return yes;
}
return [M,D,rec(unspent,spent,D),memo.map(m=>m.size)];
}
console.log([[1,2],[1,3],[2,3],[2,4],[3,3],[3,4],[4,3],[4,4]].map(x=>game(...x)));
```
