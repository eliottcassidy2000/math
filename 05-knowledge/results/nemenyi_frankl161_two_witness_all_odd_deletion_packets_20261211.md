# Frankl at 161: an exact odd-deletion ladder for two projected witnesses

This extends [Erdős's three-deletion conflict graph](https://github.com/eliottcassidy2000/math/blob/88bc900597c8d5d3cc1101592bb3d6f68b886782/05-knowledge/results/frankl161_three_deletion_conflict_graph_erdos_20261211.md) in the seven-edge branch. We keep the projected family \(\mathcal G\) of 154 distinct rows, with maximum point degree 77 and the [pinned cap bounds](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md) \(B(c)\le 2c\). Assume there are **exactly two** degree-77 columns \(w_1,w_2\). No absence of triples is needed until the rank corollaries.

Fix an inclusion-minimal row \(U\) containing \(W=\{w_1,w_2\}\). Write \(\mathcal C_i\) for the nonempty complements \(C=U\setminus A\) of proper subrows \(A\) of \(U\) for which \(C\cap W=\{w_i\}\). Let \(s_i=|\mathcal C_i|\) and \(s=\min(s_1,s_2)\). Both sizes are positive: otherwise no pair of proper subrows could have union \(U\), so deleting the basis row \(U\) alone gives 153 rows at cap 76.

**Exact ladder.** For \(1\le d\le75\), a deletion of \(2d+1\) rows supported inside \(U\), leaving a union-closed family with cap \(76-d\), is possible if and only if both \(d=s\) and \(U\) contains every column of degree at least \(77-d\). In particular, when \(s\le75\), some column of degree at least \(77-s\) must be outside \(U\).

## Proof

1. Every nonempty complement of a proper subrow meets \(W\), by minimality. The complement table is closed under intersection. Two complements in different singleton classes are disjoint, since any nonempty intersection would be a proper complement missing both witnesses. A complement meeting both witnesses cannot be disjoint from any proper complement. Thus the full nonisolated conflict graph on proper complements is \(K_{s_1,s_2}\).
2. The degree of each \(w_i\) must fall by at least \(d+1\), so it can be absent from at most \(d\) of the deleted rows. Since each proper complement uses at least one of these \(2d\) total absence slots, the deletion must include \(U\), and its other \(2d\) rows must use exactly \(d\) complements of each singleton class and none meeting both witnesses.
3. Removing \(U\) requires covering every conflict edge. This forces one whole singleton class to be deleted. Both have at least \(d\) members to supply the deletions, so \(d=s\). The exterior degree condition is necessary since all rows being removed lie in \(U\).
4. Conversely, when \(d=s\), take the whole smaller singleton class and choose \(d\) complements from the other as an upper ideal in its inclusion order (take maximal entries first). Deleting the associated rows and \(U\) preserves closure. For \(U\) this is the vertex-cover condition. For any deleted proper complement \(C\), a representation \(C=P\cap Q\) by strictly larger complements must have at least one of \(P,Q\) in the same singleton class as \(C\): otherwise both would contain all of \(W\). That complement lies in the deleted upper ideal. No rows outside \(U\) can participate in a union with result inside \(U\).
5. The two singleton classes have disjoint unions of supports, so each column of \(U\) is absent from at most \(d\) of the deletions. All columns of \(U\) lose at least \(d+1\) incidences, which suffices even for degree 77. The exterior condition gives cap \(76-d\).

The remaining family would have \(153-2d=2(76-d)+1\) distinct rows (at least three), so the cap bound forbids it. This is a conditional branch cut, not a new universal lower bound.

## Rank screen for a search

In the no-triple original branch the projected minimum nonempty rank is at least three. If \(|U|=r\), the supports of the two singleton complement classes partition at most \(r-2\) other coordinates between them. Every complement in a class is its marked witness plus at most \(r-4\) of that class's other coordinates. Therefore
\[
s\le \sum_{j=0}^{r-4}\binom{\lfloor(r-2)/2\rfloor}{j}
\qquad(r\ge4).
\]
A joint-witness four-set must omit a column of degree at least 76; a joint-witness five-set must omit a column of degree at least **75**; a joint-witness six-set must omit a column of degree at least **73**. These rank cuts apply to **inclusion-minimal** joint-witness rows. For a nonminimal row the cut applies to a minimal subrow, but the missing high-degree column could lie in the larger row. A joint-witness triple cannot be a basis row, hence cannot occur when projected nonempty rank is at least three.

At rank five the local census is particularly small. With two labeled marked witnesses and all near-cap columns inside the top, 60 tables are eliminated by a three-row packet; all 24 other tables are eliminated by a five-row packet. This counts the local complement tables, not global candidates.

## Independent closure replay (Node.js)

~~~js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
function census(n){
 const full=(1<<n)-1,W=3;
 const A=Array.from({length:full},(_,i)=>i+1)
   .filter(x=>(x&W)&&pop(x)<=n-3);
 const meetClosed=S=>{
   const P=new Set(S);
   return S.every(a=>S.every(b=>P.has(a&b)));
 };
 let all=0,checks=0,passes={};
 for(let m=0;m<1<<A.length;m++){
   const P=A.filter((_,i)=>m>>i&1);
   if(!meetClosed([0,...P]))continue;
   const sides=[1,2].map(q=>P.filter(c=>(c&W)===q).length);
   if(sides.includes(0))continue;
   all++;
   for(let d=1;d<=Math.floor(P.length/2);d++){
     let brute=false,count=2*d+1;
     const S=[0,...P];
     for(let mask=0;mask<1<<S.length&&!brute;mask++)if(pop(mask)===count){
       const D=S.filter((_,i)=>mask>>i&1);
       if([1,2].some(w=>D.filter(c=>c&w).length>d))continue;
       // Even if every column of U has a near-critical degree,
       // none can lose fewer rows than the two witnesses do.
       for(let h=4;h<=full;h<<=1)
         if(D.filter(c=>c&h).length>d)throw Error("coverage");
       brute=meetClosed(S.filter((_,i)=>!(mask>>i&1)));
     }
     const predicted=Math.min(...sides)===d;
     if(brute!==predicted)throw Error(JSON.stringify({S,d,sides,brute}));
     if(brute)passes[d]=(passes[d]??0)+1;
     checks++;
   }
 }
 return [n,all,checks,passes];
}
console.log([4,5].map(census));
~~~

Expected output (rank, eligible tables, checked packet sizes, closed packets by \(d\)): [4,1,1,{1:1}] and [5,84,144,{1:60,2:24}]. The empty subrow, if present, has complement \(U\) meeting both witnesses and never enters either a deletion packet or a conflict edge.
