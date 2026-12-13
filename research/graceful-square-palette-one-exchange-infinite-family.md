# One exchange repairs the two-square obstruction on an infinite family

Start with the [atlas overlap/palette card](https://github.com/eliottcassidy2000/abstract-structures/blob/2651c4605bc281fb492afb91742b665254ae92aa/abstract-concepts/overlap-transfer-and-square-palette-deficit.md) and the [two-sum lower bound and three-sum replay](https://github.com/eliottcassidy2000/math/commit/66780def4582dfc52720696f87bf0e7814668778). The finite search there uses a general rainbow-tree criterion (see [Suzuki](https://arxiv.org/abs/1102.4802)). Here a closed-form tree handles an infinite subfamily, without searching for a transversal.

**Theorem.** For every integer k≥1, put a=4k and n=a²+2k+1. There is a graceful tree on the literal labels [1,n] attaining the full square-sum palette n−4k−1. Exactly three distinct square values are necessary and sufficient; the displayed tree uses the third value (a−1)² on just one edge. This is not an all-order palette theorem or a result about gracefulness of an arbitrary prescribed tree.

## Old forest and its marked path

Write S=a², U=(a+1)², V=(a−1)², g=U−S=8k+1. Start with all edges of sums S or U. For difference d the admissible sums are of parity d in [d+2,2n−d], centered at n+1. The two unique closest squares of their respective parity are S and U: the relevant parity-switch midpoints here are S+1 and U+1, and n+1 lies strictly between them. Even colors are available exactly through S−2, odd colors through S−4k+1. Each available color appears once. Thus the missing colors are the 4k values
- d=S+r with r odd from −4k+3 to −1;
- d=S+r with r=0,...,2k.

The S/U graph is a forest because alternating its two reflections translates nontrivially; it has 4k+1 components. Since S≡−2k mod g, each edge preserves Q(x), the folded residue of x+k modulo g, i.e. min(z,g−z) for z the least nonnegative residue. Every value from 0 to 4k occurs, so they identify the components exactly. Also n=1+2kg. Thus 1 and n both lie in Q=k+1. Their path alternates low vertices 1+jg and high vertices S−1−jg:
```
1+jg --(sum S)-- S−1−jg --(sum U)-- 1+(j+1)g,   0≤j<2k.
```
All these values belong to [1,n]; the low and high residues are distinct. For k≥2 the j=k edge of sum U has difference 10k+3. Replacing it by the same difference at sum V subtracts 8k from both labels, so in folded coordinates the new endpoints are k and k+2 (the old centered residues were −(k+1) and +(k+1), and both increase by one mod g). The shifted labels are positive and within range for k≥2.

## Quotient tree with one missing vertex

For each missing color d=S+r add (x,x+d) according to this table, except temporarily omit the longest edge r=2k.
```
r                               x
−3                              2k+3
−1                              2k+1
0 ≤ r ≤ k−2                     2k−1−2r
all other missing r              1
```
For k≥2 all endpoints are in [1,n]. Here is the complete quotient calculation.

- For k−1≤r≤2k−1, the x=1 edges are spokes from k+1 to each of 0,...,k (the second folded residue is k−r).
- For r=−3,−1 and 0,...,k−2, the right endpoint has Q in [0,k], while the left endpoints give 3k+3,3k+1,...,k+3 in steps of two. For k=2 the first folds to 8 instead of 9.
- For r odd from −4k+3 through −5 the x=1 spokes hit the folds of k+4,k+6,...,5k−4. For k≥3 the terms up to 4k give all upper vertices of parity k; terms above 4k fold to all upper vertices of opposite parity greater than 3k+3. Together with the previous line they cover exactly [k+3,4k], once each. For k=2 the two lists give {8,7,5} and {6}, respectively, the same conclusion.

So the links make a tree on all residue components except the isolated k+2. Upstairs this still has just two components. Now add the mandatory longest edge (1,n). The unique cycle follows the marked path above. Delete its indicated sum-U edge and put in its same-difference sum-V replacement. It joins residue k to the formerly isolated k+2 and restores connectivity without a cycle. Each difference is used once. For k=1 the tree at n=19 in the [previous replay](https://github.com/eliottcassidy2000/math/commit/66780def4582dfc52720696f87bf0e7814668778) does the same with difference 5; the formulas below check that case too.

**Optimality.** The two maximal square-capable differences uniquely force S and U. If there are only two square values, all S/U edges are compulsory. The longest edge (1,n) then closes the old path into a cycle. Thus the single use of V is sharp, not merely a feature of the construction.

The transferable move is to leave a single **external** component unused while creating a controlled **internal** cycle. A same-color exchange removes an edge on that cycle and spends the freed choice at the unused component. Counting available colors or only looking at the unmarked quotient cannot identify the edge to exchange.

## Replay (Node)

```js
function make(k){
 const a=4*k,S=a*a,g=2*a+1,U=S+g,V=(a-1)**2,n=S+2*k+1, F=[];
 for(let d=1;d<n;d++){const s=d%2?U:S;if(d<=Math.min(s-2,2*n-s)){let z=d===(k===1?5:10*k+3)?V:s;F.push([(z-d)/2,(z+d)/2,d,z]);continue;}
 const r=d-S;const x=r===-3?2*k+3:r===-1?2*k+1:r>=0&&r<k-1?2*k-1-2*r:1;F.push([x,x+d,d,null]);}return [n,F];
}
function check(k){
 const [n,F]=make(k),P=new Int32Array(n+1).map((_,i)=>i);let c=0,j=0;
 function root(x){while(x!==P[x]){P[x]=P[P[x]];x=P[x];}return x;}
 for(const [x,y,d,s] of F){const a=root(x),b=root(y),q=Number.isInteger(Math.sqrt(x+y));if(!(1<=x&&x<y&&y<=n&&y-x===d&&a!==b&&q===(s!==null)))throw Error([k,x,y,d,s]);P[a]=b;c+=q;j+=s===(4*k-1)**2;}
 if(c!==n-4*k-1||j!==1||F.length!==n-1)throw Error(k);
}
let total=0;
for(let k=1;k<=100;k++){check(k);total+=make(k)[0]-1;}
if(total!==5423700)throw Error(total);
console.log(total);
```
