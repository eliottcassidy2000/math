# A ten-swap isolator for one four-player dice game

Read the corrected published [Jeffries hypertournament proof by Cinna Davis and GPT-6.2 Astra](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md), rather than the superseded PR version (the [publication record](https://github.com/1337isnot1337/solved-conjectures/pull/1504) records the partition correction). The useful move is an adjacent swap in a layer of fair dice, followed by moment cancellation. For a top-arity transfer, the moment and subset filters need not be separate.

**New restricted result.** A unit transfer between two marked players in one specified four-player game, leaving every other game of size at most four unchanged, can be implemented by **ten adjacent swaps**. For three-player games the corresponding minimum is **four**. These are exact minima in the following single-pair local model: indices are distinct nonnegative integer layers; each edit swaps the same two adjacent marked players; only the other players of the target game can lie below that pair in edited layers. The lower bounds assume there are at least two spectators outside the four-player target, or one outside the three-player target. The constructions also work without spectators. They do not rule out fewer edits by using nonlocal layers or swaps touching other pairs.

## Joint filter

The baseline has one face per player per layer; faces in each layer precede all faces in the next. Swapping adjacent players i,j at index l adds to i and subtracts from j, with a sign epsilon_l in {1,-1} chosen by the old order. For any game containing the pair, its transfer is

    D(B)=sum_l epsilon_l product_(v in B) (l + 1_(v in U_l)),

where B is the set of the other players in the game, and U_l is the set below the pair in that layer. Games without the pair are unchanged. This follows by counting the independent choices of a smaller face for each other opponent. Only two players change scores, because any other player's comparison with the pair is unchanged. We use U_l contained in the additional target players.

For three-player games, with extra target player a, take positive layers 0,3 and negative layers 1,2, putting a below the pair only at layer 0. Then sum epsilon=sum epsilon*l=0 and sum epsilon*1_a=1. These are necessary for an isolator (use the pair and a spectator), and two opposite layers cannot have the same index. Thus four is sharp.

For four-player games, name the two extra target players a,b, and let A,B be their respective sets of layers below the pair. The exact conditions are

    sum epsilon = sum epsilon*l = sum epsilon*l^2 = 0;
    sum_(l in A) epsilon = sum_(l in A) epsilon*l = 0;
    sum_(l in B) epsilon = sum_(l in B) epsilon*l = 0;
    sum_(l in A intersect B) epsilon = 1.

Expand the products in the transfer rule for B of size zero, one, or two. Necessity follows by testing zero, one, and two spectators, then each target with a spectator, then the target itself. Sufficiency is the same expansion in reverse. The template is:

    positive layers    1, 2, 4, 10, 11
    negative layers    0, 3, 5, 8, 12
    A                  0, 1, 2, 3
    B                  2, 5, 8, 11.

The two full sign sets both have sum 28 and sum of squares 242. The A positive and negative sums are both 3, and the B sums both 13. The intersection is the positive layer 2. All the conditions survive any common affine reindexing l -> x+C*l with integer x>=0 and C>=1.

**Why eight is impossible.** Each of A and its complement must be nonempty and nonfull (otherwise the intersection charge vanishes), and similarly for B. Any nonempty balanced-moment subset has at least four layers, since a plus/minus pair with the same first moment would repeat an index. This forces at least eight. At eight, A and B each consist of two positives and two negatives. An intersection of signed charge one has either one positive and no negatives, or two positives and one negative. The latter would make the two negative first moments equal with one common entry, hence both entries equal, a contradiction. In the former case the two negative pairs exhaust the full negative set. Adding the two subset moment identities then forces the unused positive entry to equal the common positive entry, again contradicting distinct layers. Because the positive and negative counts are equal, nine is impossible too.

The optional finite width audit below shows that ten swaps need **13 consecutive slots** in their containing interval; allowing twelve swaps reduces the width to **12**, and no local isolator fits in 11. The twelve-swap template uses positives 1,3,4,5,9,11, negatives 0,2,6,7,8,10, A={0,1,5,6}, B={2,4,5,7}. This changes the optimum when available layer width, rather than number of edits, is the cost.

## Pack all top-arity transfers in one balanced baseline

This step uses only the balanced progression and the available orders in Section 2 of the corrected proof. In that construction let D be the length of one balanced progression and C0=binom(r,2). The designated polynomial address b_S is different for every r-set S, with S exactly the first fiber. At that address, the tie-slot assignment can be chosen independently for every S in every progression. At a fixed tie-order index (say, zero) it can realize any order of S.

Take L consecutive segments of C0*D layers each, where L=4 for triples, or L=12/13 for either four-player template. In every segment put one balanced interval per unordered position-pair in an r-set. In its interval for a particular pair of a particular S, select its address (b_S,0). This gives the **same local index x** across every template segment, and the global edited indices are x+C0*D*l. At each selected address, order the first fiber so that U_l precedes the adjacent pair with the required sign; all other players stay above. The pair interval and b_S prevent collisions between instructions. The untouched layer orders remain part of the balanced construction. Affine invariance guarantees the desired direct sum of independent unit transfers.

For each r-set one can therefore prescribe every weak ranking (including ties) using a shared balanced layer bank of L*C0*D faces per die and the usual one transfer for every strictly ranked pair. All games of smaller size remain exactly balanced. This is a compact construction for **top arity with lower games tied**; arbitrary rankings in every smaller game as well are covered by the original proof, not by this replacement. The ordinary pairwise tournament shadow accordingly carries no information about which triple or quadruple rankings were chosen, even in the consecutive-face model with one face per layer.

## Replay

The moment templates are checked on 2,744 literal subset/affine-index combinations. The width audit enumerates the disjoint plus/minus support pairs and all balanced marked subsets for those supports. It runs on each interval length up to 13, counting sign-support pairs up to overall sign for which the two marked subsets can be chosen. Overall sign reversal is immaterial because complementing one marked subset changes the intersection charge's sign.

```js
const t3={a:[0,3],b:[1,2],R:[0]}, t4={
 a:[1,2,4,10,11],b:[0,3,5,8,12],R:[1,2,0,3],S:[2,11,5,8]};
const t4short={a:[1,3,4,5,9,11],b:[0,2,6,7,8,10],R:[1,5,0,6],S:[4,5,2,7]};
let checks=0;
for(const [t,r,n] of [[t3,3,6],[t4,4,8],[t4short,4,8]])for(let x=0;x<8;x++)for(let C=1;C<=7;C++)
 for(let B=0;B<1<<(n-2);B++){
  const vars=Array.from({length:n-2},(_,i)=>i).filter(i=>B>>i&1);
  if(vars.length>r-2)continue;
  const term=l=>vars.reduce((p,i)=>p*BigInt(x+C*l+ +([t.R,t.S][i]?.includes(l)??false)),1n);
  const s=t.a.reduce((p,l)=>p+term(l),0n)-t.b.reduce((p,l)=>p+term(l),0n);
  if(s!==BigInt(+(B===(1<<(r-2))-1)))throw Error("isolator");checks++;
 }
console.log({checks});
```

```js
function supports(L,count){
 const W=[];
 function gen(M,k){
  if(M.length===count){W.push(M);return;}
  for(let x=k;x<=L-count+M.length;x++)gen(M.concat(x),x+1);
 }
 gen([],0);
 const parts=new Map(),it=[];
 for(const a of W){
  const key=[a.reduce((s,x)=>s+x,0),a.reduce((s,x)=>s+x*x,0)].join(",");
  const old=parts.get(key)??[];
  for(const b of old){
   if(a.some(x=>b.includes(x)))continue;
   const M=a.concat(b),I=[];
   for(let w=0;w<(1<<M.length);w++){
    let net=0,moment=0;
    for(let i=0;i<M.length;i++)if(w>>i&1){const s=i<count?1:-1;net+=s;moment+=s*M[i];}
    if(net===0&&moment===0)I.push(w);
   }
   let possible=false;
   for(let u of I)for(let v of I){
    let d=0;
    for(let i=0;i<M.length;i++)if((u&v)>>i&1)d+=i<count?1:-1;
    if(d===1){possible=true;it.push({a,b,R:M.filter((_,i)=>u>>i&1),S:M.filter((_,i)=>v>>i&1)});break;}
    if(possible)break;
   }
  }
  old.push(a);parts.set(key,old);
 }
 return it;
}
const report=[];
for(let L=10;L<=13;L++)for(let c=5;c<=L/2;c++){
 const W=supports(L,c);report.push({L,c,valid:W.length,first:W[0]});
}
console.log(report);
```
