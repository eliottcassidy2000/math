# Trivalent group seams: classify the minimum invisible trades and the three-bank fibres

**Proved for an ordered three-port product seam.** Label a legal report by a triple (x,y,z) in a finite group G with xyz=1, keeping the order of the ports. For abelian G this is the ordinary zero-sum trivalent seam of [Kaczynski’s depth and minimum-size result](https://github.com/eliottcassidy2000/math/commit/77d71da66b8943f90d9b390dc7ec0ad8c1abdac3). For a general group it is realized by oriented labels x=u⁻¹v, y=v⁻¹w, z=w⁻¹u around a triangle. This is not a claim that unordered nonabelian graph flows obey Kirchhoff conservation.

Let n=|G|, c(G) be its number of conjugacy classes, and h₃ be the number of its subgroups of order three.

- Two nonnegative weighted banks with identical one-port marginals cannot differ after cancellation if either side of the difference has at most two distinct reports.
- All smallest trades (three distinct positive reports and three negative reports) have **equal weight on each of the six signed atoms**. Up to a common scale, the count of unordered pairs of such banks is
```
             n² (n(c(G)−3)+2) / 6 .
```
For abelian G this is n²(n−1)(n−2)/6.
- A one-port histogram of three reports has at most three banks. Exactly h₃(n/3)² histogram fibres contain three banks (interpreted as zero when h₃=0). Every other ambiguous histogram of size three contains two banks. Thus S₃ (order six) has twelve colliding pairs, all accounted for by four three-bank fibres, versus 120 pairs and four such fibres in cyclic order six.

The count is for named ports and labels with the two sides unordered. It does not identify trades under group automorphisms or port reversal.

## Small support forces a rigid matching

Any two coordinates determine the third legal report, so two distinct reports share at most one coordinate. If there are just two positive atoms, every negative atom must use their coordinate values. To differ from both, it can share at most one coordinate with each, and this cannot furnish all three coordinates. If there are three atoms on each side, every negative atom must share exactly one coordinate with each positive atom, all in different directions. Moreover no two positive atoms can have the same value on a port: some negative atom would then have to use that value, spending the two positive matches on the same coordinate and leaving at most one positive atom for its two other coordinates. The same argument holds with signs exchanged.

Label the positive rows A_i=(x_i,y_i,z_i), i modulo three. Match negative rows by their x values. Their y and z values are permuted by derangements, necessarily 3-cycles. These cycles cannot agree: if both came from the same other A row the two shared coordinates would force the same x as well. After putting the y permutation in forward cyclic order, the negative rows are B_i=(x_i,y_(i+1),z_(i−1)). The y matches and x matches identify the weights cyclically, so all six weights are the same. This proves the real-weight assertion and reduces the count to ordinary three-report banks. A third possible bank could only reverse the cyclic roles of y and z.

## The count is a commuting-pair count

Change gauges by
```
 x' = x₁⁻¹ x,   y'=y y₀⁻¹,   z'=y₀ z x₁.
```
This preserves the product constraint and all marginal comparisons. Now x₁=y₀=1. Write x₀=a and x₂=b. The equations x_i y_(i+1)=x_(i−1)y_(i−1) read y₁=b and y₂=a, and the remaining equation is **ab=ba**. The normalized solution is
```
 (x₀,x₁,x₂)=(a,1,b),
 (y₀,y₁,y₂)=(1,b,a),
 z_i=(x_i y_i)⁻¹,
```
where a,b are distinct and nonidentity. Conversely every such commuting pair produces a valid disjoint trade. In particular n≥3 always has one: either an element of order >2 and its inverse, or an elementary abelian 2-group with at least two nonidentity elements. Restoring gauges gives n² choices, switching which bank is first and choosing its first cyclic row gives exactly six representations of the same unordered trade. There are n c(G) ordered commuting pairs in all, since each conjugacy class contributes n in the sum of centralizer sizes. Exclude pairs with an identity entry or with equal entries to get n c(G)−3n+2. This gives the formula.

## The third bank detects exact order three

In the normalization above reversing the y/z rotations works iff b=a² and a=b². Thus a has exact order three and b=a⁻¹. The three marginal supports are cosets of its subgroup H: x₁H, Hy₀, and y₀⁻¹Hx₁⁻¹. Conversely choosing any H of order three and any such x and y cosets gives a fibre of three banks. To see the exact count, normalize the supports back to H and note that in C₃ each permutation has affine slope +1 or −1, and x+y is a permutation only for the +1 choices. The subgroup H is recoverable from the x coset, and the z coset is forced. This gives h₃(n/3)², with no fourth bank possible. Neither pairwise marginals alone nor the total number of labels reveals this group distinction.

## Replay

Enumerates 161,204 three-element report banks over cyclic and elementary abelian groups, S₃ and D₈; checks every pair count, the absence of a fibre larger than three, and the exact number of three-bank fibres. This verifies finite examples, while the algebraic count above applies to arbitrary finite G.

```js
let banks=0,samples=[];
for(const [n,kind,wantK] of [[2,"C",2],[3,"C",3],[4,"C",4],[5,"C",5],[6,"C",6],[7,"C",7],[8,"C",8],[4,"E",4],[8,"E",8],[6,"S3",3],[8,"D8",5]]){
 const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
 const mul=(x,y)=>kind==="C"?(x+y)%n:kind==="E"?x^y:kind==="S3"?
   perms.findIndex(p=>p.every((u,i)=>u===perms[x][perms[y][i]])):
   ((x&3)+(x>=4?-(y&3):y&3)+4)%4+4*((x>=4)^(y>=4));
 const inv=x=>Array.from({length:n},(_,y)=>y).find(y=>mul(x,y)===0);
 const cells=Array.from({length:n*n},(_,i)=>{const x=i/n|0,y=i%n;return [x,y,inv(mul(x,y))];});
 const key=A=>[0,1,2].map(j=>A.map(v=>v[j]).sort((x,y)=>x-y).join(',')).join('/');
 const t=new Map();
 for(let i=0;i<cells.length;i++)for(let j=i+1;j<cells.length;j++)for(let k=j+1;k<cells.length;k++){
  const A=[cells[i],cells[j],cells[k]], w=key(A);
  if(!t.has(w))t.set(w,[]);
  t.get(w).push([i,j,k]);banks++;
 }
 let count=0;
 for(const list of t.values()){
  if(list.length>3)throw Error("too many partners");
  if(list.length>=2){
   for(let a=0;a<list.length;a++)for(let b=0;b<a;b++)if(list[a].some(x=>list[b].includes(x)))throw Error("overlapping trade");
   for(const j of [0,1,2])if(new Set(list[0].map(i=>cells[i][j])).size!==3)throw Error("nonrigid");
   count+=list.length*(list.length-1)/2;
  }
 }
 const h=Array.from({length:n},(_,i)=>i).filter(i=>i&&mul(mul(i,i),i)===0).length/2;
 const triples=[...t.values()].filter(L=>L.length===3).length;
 if(triples!==n*n*h/9)throw Error('triple fibre count');
 if(count!==n*n*(n*(wantK-3)+2)/6)throw Error('trade count');
 samples.push([n,kind,count,triples]);
}
console.log({banks,samples});
```
