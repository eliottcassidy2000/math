# Thirteen-wheel two-witness crown capacity is at most 202

The [extended Witt result](https://github.com/eliottcassidy2000/math/blob/a609b3d2983d67b08b96f39506122af0776a0f11/research/gilbreath-crown-eleven-wheel-exact-witt-rigidity.md#twelve-wheels-the-large-witt-design-is-forced-too) settles twelve wheels at 132 pairs. For thirteen wheels, the disjoint-tile compiler capacity is **between 166 and 202**. The lower bound is the [explicit constant-weight 166-word bank](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H); a direct pairwise read verifies weight six and distance at least four. If 202 is attained, after complementing all rows, exactly 30 rows have weight six, and the other 172 have weight seven except for at most one weight-eight row. The bound does not assume constant weight and does not rule out all 202-row banks.

## Global shadows leave very few splits

Write x for rows of weight ≤6 and y for weight ≥7; let A be the sum of the deficits 6−w on the low rows and B the sum of the excesses w−7 on the high rows. Lower shadows of all rows are an antichain, by the directed difference condition. Lift the low shadows to all enclosing 5-sets, and project the high shadows down to all contained 6-sets. A maximal-chain count gives sizes at least 6x+3A and 7y+B. For example, a weight-5 row costs nine on rank 5, versus six for a weight-6 row. In general the costs are w·binom(13,5)/binom(13,w−1) and w·binom(13,6)/binom(13,w−1), and each dominates the indicated affine bound. One family has no member contained in any member of the other. With K_(n,k)(m) the lower-shadow size of the colex segment of m k-sets, complementing the lifted rank gives the necessary inequalities
```
K_(13,8)(6x+3A) + 7y+B ≤ 1716;
K_(13,8)(6y+3B) + 7x+A ≤ 1716.
```
The second is the same argument after global complementation. Also A≥max(0,x−173) and B≥max(0,y−173): a weight-six family on 13 points has at most floor(13·80/6)=173 members, by shortening on each of its six points and using [Östergård's exact bound A(12,4,5)=80](https://doi.org/10.1109/TIT.2010.2050922). Weight seven follows by complement. The [Kruskal–Katona theorem](https://www.renyi.hu/~ohkatona/paper_81.pdf) makes the remaining arithmetic exact. At 204 only the split (102,102) survives these global bounds. The next step excludes it as well as all splits of 203.

## Commit to the same counts on all thirteen named coordinates

At coordinate i let a_i and b_i be the counts of low and high rows containing it. Drop that coordinate in the containing slice, giving weights ≤5 and ≥6. For the non-containing slice first complement and then drop it, giving low/high counts y−b_i and x−a_i. The same antichain argument on ranks 4 and 5 in 12 points gives, separately at every i,
```
K_(12,8)(5a_i) + 6b_i ≤ 792;
K_(12,8)(5(y−b_i)) + 6(x−a_i) ≤ 792.
```
The same lists of pairs must also meet the two global incidence sums Σ a_i=6x−A and Σ (b_i−a_i)=7y−6x+A+B. For (102,102) each coordinate would require b_i−a_i≥22, versus total 102. At 203, the final nontrivial split is (66,137) up to complement, and A=0, B=0 or 1. Each coordinate has b_i−a_i≥43; the total slack above 13·43 is only four or five. Every coordinate at minimal difference has a_i=33, and each unit of slack can reduce that count by **at most one**. Thus Σa_i≥429−5=424>396. The replay tests the exact joint sums for all candidate splits; at 202 only (30,172), with (A,B)=(0,0) or (0,1), survives these necessary conditions.

This is analogous to a named-rectangle overlap check: separately feasible global shadow counts and shortening counts need not be realizable by the same set of coordinate incidences. It is only a bound on the two-directed-witness crown compiler, not a statement about arbitrary wheel layouts.

## Replay

```js
function C(n,k){if(n<k||k<0)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;}
function K(m,n,k){let z=0,max=n;for(;m&&k;k--){let a=max;while(C(a,k)>m)a--;m-=C(a,k);z+=C(a,k-1);max=a-1;}return z;}
function joint(N,x,bound){
 const y=N-x;let ans=[];
 for(let A=Math.max(0,x-bound);6*x+3*A<=1287;A++)for(let B=Math.max(0,y-bound);6*y+3*B<=1287;B++){
 if(K(6*x+3*A,13,8)+7*y+B>1716||K(6*y+3*B,13,8)+7*x+A>1716)continue;
 const W=[];
 for(let a=0;a<=x&&5*a<=495;a++)for(let b=0;b<=y;b++){
  if(5*(y-b)>495||K(5*a,12,8)+6*b>792||K(5*(y-b),12,8)+6*(x-a)>792)continue;W.push([a,b-a]);
 }
 let d=Math.min(...W.map(v=>v[1])),L=7*y-6*x+A+B-13*d,H=6*x-A;
 if(L<0)continue;
 const F=W.filter(([,e])=>e-d<=L);let T=new Set([0]);
 for(let j=0;j<13;j++){let U=new Set;for(const t of T){let v=t%(H+1),l=Math.floor(t/(H+1));for(const [a,e] of F)if(a+v<=H&&l+e-d<=L)U.add((l+e-d)*(H+1)+v+a);}T=U;}
 ans.push([A,B,d,L,F,T.has(L*(H+1)+H)]);
 }
 return ans;
}
const W={};
for(const N of [202,203,204]) {
 W[N]=[];
 for(let x=0;2*x<=N;x++){
 const a=joint(N,x,173).filter(t=>t.at(-1));
 if(a.length)W[N].push([x,a.map(v=>v.slice(0,2))]);
 }
}
if(JSON.stringify(W)!=='{"202":[[30,[[0,0],[0,1]]]],"203":[],"204":[]}')throw Error(JSON.stringify(W));
```
