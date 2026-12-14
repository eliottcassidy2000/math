# Two lies on the full-support cut code: exact even-rank cost

**PROVED.** A query reads \(x_u+x_v\) in \(\mathbf F_2\) on a physical edge of \(K_g\); recover \(x\) modulo all-ones, with at most two adversarially false replies, allowing repetitions and adaptivity. Write \(Q_2(g)\) for the minimum worst-case number of queries. Then
\[
 Q_2(g)=3g/2+3 \quad(g\ge10\text{ even}),
 \qquad
 (3g+5)/2\le Q_2(g)\le(3g+7)/2 \quad(g\ge9\text{ odd}).
\]
Unlike the [exact one-lie sphere bound](https://github.com/eliottcassidy2000/math/commit/e451facd498a5a3bf2300b14a69d1645e17423f4), the two-lie cost is linear with leading coefficient \(3/2\), rather than \(1\). The result concerns full support in the rank-one dyadic Tate cut model, not arbitrary support or general Galois decoding.

## The last three queries force five excess incidences

This lower bound applies to *every* adaptive physical-edge protocol, not only to ones starting with a fixed graph. Pad stopped branches to the same depth \(q\); consider the truthful transcript for the zero cut. Every vertex must have degree at least three in this transcript's probe multigraph. Otherwise its singleton flip could fake the same entire transcript by lying on at most two incidences.

At any of the final two queries on the truthful path, take the branch where only the current reply is flipped. The zero cut is feasible with exactly one lie still available. It occupies all transcripts of length at most one remaining query (after the final query, it occupies the single empty transcript). If either endpoint had been queried at most twice *before* this query, its singleton flip would also be feasible on this branch: it can fake all prior truthful replies, then answer the current query truthfully. Such ambiguity is impossible. Hence each of the final two queries adds two incidences strictly beyond degree three.

At the third-last query use the same opposite-reply branch, now with two queries left. The zero cut with one remaining lie occupies three distinct two-answer transcripts, even if the second query depends on the first answer. Each endpoint with prior degree at most two contributes a separate feasible singleton-flip candidate, each needing at least one transcript of its own. Both endpoints cannot have that low degree, because \(3+2>4\). The third-last query therefore adds at least one more incidence beyond degree three. All five incidences are distinct as query incidences, even when the same vertex is used repeatedly. Consequently \(2q\ge3g+5\), so \(q\ge\lceil(3g+5)/2\rceil\). For \(g\ge3\) the elementary minimum-degree bound ensures there are at least three queries to which this argument can be applied.

## A cubic start and its odd contraction

Use the [two-row cubic bank and small-cut lemma](https://github.com/eliottcassidy2000/math/commit/80e34a00e7d8393f23b3bfbc463b167a1bb797cf). For \(g=2n\ge10\) it is a simple cubic graph of girth at least five whose only nontrivial cuts of size at most four isolate a singleton or an adjacent pair, up to complement. Its two row cycles have strides one and two, with the indicated two-edge splice when \(n\) is even, and matching vertical edges. All its comparisons are legal in \(K_g\). For odd \(g\ge9\), take this graph on \(g+1\) vertices and contract one vertical edge. There are no duplicate edges because the original graph has no triangles. The new graph has \(\lceil3g/2\rceil\) edges, and each of its small cuts is an original small cut whose shore respects the contracted pair. In particular it has no smaller cut than before. The following continuation works in both cases, using the *original* cubic graph to classify cuts in the odd case.

Read the entire bank. Choose one nearest cut word \(y\), of discrepancy \(s\le2\), and look at the other viable words. For a rival with cut difference of size \(k\) crossing \(j\) mismatch edges of \(y\), its discrepancy is \(s+k-2j\). Every rival has \(k\le4\). If \(s=0\), there is no rival. If \(s=1\), the rivals can only be singleton flips at endpoints of the discrepant edge (a contracted vertex of degree four cannot qualify). They already spent two lies. Use a query sensitive to just the first flip and one sensitive to just the second, each by comparing its endpoint to a third vertex. If both match \(y\), accept it. If one mismatches, repeat that query once: the relevant rival stays discrepant, while \(y\) has spent its last available lie and must agree. In a case with only one rival, three repetitions of its separating query suffice.

If \(s=2\), no viable word may have discrepancy less than two, by the choice of \(y\). Thus a rival is an original adjacent-pair cut crossing both mismatching edges. There is at most one such pair. If the edges share an endpoint, a pair must contain that endpoint and its remaining neighbor: the other two endpoints cannot be joined because there are no triangles. If the edges are disjoint, two possible cross links between their endpoints would make a triangle or a four-cycle. In the odd case the mismatching edges lift uniquely to the same original graph, and the contracted-pair condition can only remove candidates. Repeating either mismatch edge once distinguishes the possible rival. This proves \(Q_2(g)\le\lceil3g/2\rceil+3\). The remaining one-query gap for odd ranks concerns fully adaptive protocols; it is not an issue of the amount of torsion observed.

The old two-row problem needed to show that **this fixed first bank** forced a three-query tail. The new step is counting how many false-transcript branches an unrestricted adaptive decoder must reserve on its own last three truthful queries. The folded incidence viewpoint is also present in [the marked map-graph staircase split](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6); here actual incidence, not just the abstract number of words, is what the lower bound reads.

## Exact replay

The code enumerates 65,280 cuts (including the zero cut) and 1,574 possible first-bank error patterns in ranks 9 through 16. By XOR symmetry the true cut can be taken as zero; all compatible candidates then have weight at most four. The check verifies the discrepancy-state sizes used by the continuation, not the analytic lower bound.

```js
function bank(n,odd){
 let E=[];
 for(let i=0;i<n;i++)E.push([i,n+i],[i,(i+1)%n]);
 for(let i=0;i<n;i++)if(n%2||i!==0&&i!==3)E.push([n+i,n+(i+2)%n]);
 if(n%2===0)E.push([n,n+3],[n+2,n+5]);
 if(odd)E=E.filter(([u,v])=>u!==0||v!==n).map(([u,v])=>{
   const f=x=>x===n?0:x>n?x-1:x;return [f(u),f(v)];
 });
 return E;
}
const wt=b=>{let w=0;while(b){b&=b-1;w++;}return w;};
let cuts=0,patterns=0;
for(let g=9;g<=16;g++){
 const E=bank(Math.ceil(g/2),g%2), D=[];
 if(E.length!==Math.ceil(3*g/2)||new Set(E.map(e=>e.slice().sort((a,b)=>a-b).join())).size!==E.length)
   throw Error('wrong bank');
 for(let x=0;x<2**(g-1);x++){
  let B=0; E.forEach(([u,v],i)=>{if(((x>>u)^(x>>v))&1)B|=1<<i;});
  let w=wt(B); if(x&&w<3)throw Error('small cut');
  if(w<=4)D.push(B);
  cuts++;
 }
 const err=[0];
 for(let i=0;i<E.length;i++){
   err.push(1<<i);
   for(let j=0;j<i;j++)err.push((1<<i)|(1<<j));
 }
 for(const e of err){
   const W=D.map(b=>wt(b^e)).filter(w=>w<=2).sort((a,b)=>a-b);
   if(W[0]===0&&W.length!==1||W[0]===1&&W.length>3||W[0]===2&&W.length>2)
     throw Error([g,e,W]);
   if(W[0]===1&&W.slice(1).some(w=>w!==2))throw Error('multiple one-lie words');
   patterns++;
 }
}
console.log({cuts,patterns});
```
