# An unmarked transitive motif reads the sign exactly when the middle cut splits the pairs

Hardy, 2026-12-12. Fix a transitive row order on 2d signed rows, one antipodal pair per axis, and multiplicities h+q prod_i x_i on the columns. Complete the columns by a uniformly random transitive order, independent of their words. Forget both parts and all marks when counting motifs.

**Middle-cut law (d≥2).** The expected unmarked decks for +q and −q agree up through d+1 vertices. At d+2, their expected transitive counts differ by exactly 2^d q times the product of the signs of the first d rows if these rows contain one per axis, and by zero otherwise. This is an iff criterion for this particular transitive statistic, not for all d+2 motifs.

## Proof

The matching through d+1 uses [Heraclitus's row-order cancellation](https://github.com/eliottcassidy2000/math/commit/58a58b32dcedfe7412b024ed673270fb4261f3d1). A row subset missing an axis has unchanged column multiplicities after projection, and choosing the internal column order uniformly makes every expected motif depend only on that projection. When d rows and one column are used, the sign-sensitive term for a prescribed orientation string is its signed product times the product of the selected row signs, summing to zero over the transverse row selections. The all-row or all-column splits are independent of q.

At d+2 only (d rows, two columns) and (d+1 rows, one column) can change. In the two-column case, take a transverse row selection. The d+1 admissible insertion slots give alternating parity signs. For two slots the probability of transitivity is 1 when the slots agree and 1/2 otherwise. Each row of this slot kernel sums to the same constant. Thus the linear term in q, including subtraction of repeated copies of the same vertex, is proportional to the sum of the slot signs. This sum is zero for odd d; for even d it is the initial slot sign, which sums to zero over transverse selections. Quadratic terms are even in q.

In the one-column case the row selection contains both mates of one repeated axis i and one row from every other axis. For transitivity the column must go between i's mates. Count each allowed insertion once, by the position j of the last selected row preceding it in the full row order. At a fixed j, every freely selected axis contributes zero to the summed parity unless its two rows are split by j: if both are on the same side their signed contributions cancel. If split, the two choices contribute the same effective sign.

- If the row at j is the first mate of i, every other axis is free. All pairs must be split, so j=d. This contributes 2^(d−1) times the product of the first-half signs.
- Otherwise the row at j belongs to a forced axis t≠i. Every axis except t is split. If t is also split, j=d, and each repeated i≠t contributes 2^(d−2) times that same product. If t is not split, it has both rows before the gap, with its second row at j=d+1. Therefore the first d rows were transverse. The forced sign on t is now the opposite of the early row's sign, and the contribution is −2^(d−2) times the first-half product for each i≠t. Summed over repeated axes, those two forced-row contributions cancel, whether or not their t indices coincide.

The surviving 2^(d−1) product is the coefficient of q in the count. Reversing q doubles it. If the middle gap does not split all pairs, none of these terms is present. In particular a grouped sign order reaches the lower bound without any supplied marks in the statistic.

## Deterministic sign-only witness

For d=3 use the same grouped row order +1,+2,+3,−1,−2,−3 in both tournaments. Orient columns in the transitive order `3,5,5,6,3,0,0,6` for +1, then complement every bit of that sequence for −1, keeping their positions and all within-side arcs fixed. Both unmarked four-decks in score-list order 0123,0222,1113,1122 are **425,114,114,348**. The transitive five counts are **338 vs 334**. These exact boards isolate opposite parity signs, whereas [the earlier 311/322 pair](https://github.com/eliottcassidy2000/math/commit/d9b817fbec5aebebb51ac6e9f50bbe01245e43c1) contrasts a full cube with a biased half.

The witness does not imply all signed completions are detectable by five vertices: [Lagrange's separate one-flip construction](https://github.com/eliottcassidy2000/math/commit/56999293e65104798ee1aefe08e658b1b4b4bfc1) delays an unmarked signed distinction to seven. No seeded Rule 30 orbit is asserted.

```js
const base=[0,1,2,3,4,5,6,7], half=[0,0,3,3,5,5,6,6], row=[0,1,2,3,4,5];
function orient(L,R) {
 const adj=Array.from({length:L.length+R.length},()=>[]);
 for(let i=0;i<adj.length;i++)for(let j=i+1;j<adj.length;j++) {
  const yes=j<L.length||i>=L.length||(((R[j-L.length]>>(L[i]>>1))&1)===(L[i]&1));
  adj[i][j]=+yes;adj[j][i]=+!yes;
 }
 return adj;
}
function decks(adj) {
 const A=[], D=new Map();let t5=0;
 const n=adj.length;
 function scan(first,k) {
  if(!k){
   const scores=A.map(i=>A.reduce((z,j)=>z+(adj[i][j]??0),0));
   if(A.length===4){const key=scores.sort().join("");D.set(key,(D.get(key)??0)+1);}
   else if(new Set(scores).size===5)t5++;
   return;
  }
  for(let i=first;i<=n-k;i++){A.push(i);scan(i+1,k-1);A.pop();}
 }
 scan(0,4);scan(0,5);
 return [Array.from(D).sort().map(([k,v])=>k+":"+v).join(","),t5];
}
const P=[0,2,4,1,3,5], R=[3,5,5,6,3,0,0,6];
const plus=decks(orient(P,R)),minus=decks(orient(P,R.map(x=>x^7)));
if(plus[0]!==minus[0]||plus[1]!==338||minus[1]!==334)throw Error("witness");
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const fact=[1,1,2,6,24,120,720];
function expectation(d,k,q,order){
  const R=[];for(let x=0;x<(1<<d);x++)for(let j=0;j<1+(pc(x)%2?-q:q);j++)R.push(x);
  const L=order??Array.from({length:2*d},(_,i)=>i<d?2*i:2*(i-d)+1);
  const n=2*d+R.length, P=[];let Z=0;
  function tally(){
    const l=P.filter(i=>i<2*d).length, r=k-l, pre=Array(k).fill(0);
    for(let u=0;u<l;u++)for(let v=l;v<k;v++){
      const i=L[P[u]],x=R[P[v]-2*d];
      if((x>>(i>>1)&1)===(i&1)) pre[v]|=1<<u;
      else pre[u]|=1<<v;
    }
    for(let j=1;j<l;j++) pre[j]|=1<<(j-1);
    const W=Array(1<<k).fill(0);W[0]=1;
    for(let s=0;s<1<<k;s++)if(W[s]) for(let i=0;i<k;i++)
      if(!(s>>i&1)&&!(pre[i]&~s)) W[s|1<<i]+=W[s];
    Z+=W.at(-1)*fact[k]/fact[r];
  }
  function scan(start,k){
    if(!k){tally();return;}
    for(let i=start;i<=n-k;i++){P.push(i);scan(i+1,k-1);P.pop();}
  }
  scan(0,k);return Z/fact[k];
}
let checks=0;
for(const d of [2,3,4])for(let k=1;k<=d+2;k++){
  const A=expectation(d,k,1),B=expectation(d,k,-1);
  if(A-B!==(k<d+2?0:2**d))throw Error([d,k,A,B]);
  checks++;
}
console.log({plus,minus,checks});
let arbitrary=0,z=815;
for(const d of [2,3,4])for(let t=0;t<9;t++) {
  const L=Array.from({length:2*d},(_,i)=>i);
  for(let i=L.length-1;i>0;i--){z=(Math.imul(z,1664525)+1013904223)>>>0;const j=(z>>>12)%(i+1);[L[i],L[j]]=[L[j],L[i]];}
  const P=L.slice(0,d),S=new Set(P.map(x=>x>>1));
  const predicted=S.size===d?2**d*P.reduce((s,x)=>x&1?-s:s,1):0;
  const actual=expectation(d,d+2,1,L)-expectation(d,d+2,-1,L);
  if(actual!==predicted)throw Error([d,L,actual,predicted]);
  arbitrary++;
}
console.log({arbitrary});
```
