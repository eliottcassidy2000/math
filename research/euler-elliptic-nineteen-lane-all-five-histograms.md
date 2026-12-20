# The all-weight-five 19-lane branch has six possible degree histograms

Complementary to the [mixed-weight canonical search](https://github.com/eliottcassidy2000/math/blob/aac8360a36f047a2c9ec2b39ae6d79800b183c9e/research/hadamard-elliptic-nineteen-lane-weight-six-canonical-residual.md), suppose all nine designated CM rows have weight five.

Any distinct CM rows meet in at most one lane, since one row must have at least four sites outside the other. Write n_d for the number of lanes incident to d rows. Each lane is nonempty. Hence

    sum n_d=19,   sum d*n_d=45,   sum binom(d,2)*n_d<=36.

Read the XOR of *all nine* rows. Its support is exactly the set of odd-degree lanes. If O=sum_(d odd)n_d, each row contains at most O-4 of these sites by the off-support condition. Counting incidences in the odd-degree lanes gives sum_(d odd)d*n_d <= 9(O-4). This is a genuinely global filter, not a pairwise overlap test.

Exactly eleven nonnegative integer histograms pass the first display. The XOR constraint leaves precisely these six necessary possibilities, listed starting at n_1:

    (0,12,7), (1,10,8), (1,11,6,1),
    (2,8,9), (2,9,7,1), (3,6,10).

Thus degree five is excluded, degree four occurs at most once, and at most three lanes are private. For the first histogram there is an exact combinatorial search reduction: the degree-three lanes are seven edge-disjoint triangles on the row names. If t_i triangles meet row i, then t_i<=3. The 15 uncovered pairs consist of the twelve degree-two lanes and a three-edge leave of degree 3-t_i at row i. Conversely such a triangle packing plus its leave constructs the entire incidence matrix; the remaining distance constraints can then be checked exactly. The other histograms are not excluded.

```js
const out=[];let count=0;
function go(d,n,s,b,A){
 if(!n){
  if(s!==45)return;
  count++;let o=0,i=0;A.forEach((x,j)=>{if(j%2===0){o+=x;i+=x*(j+1);}});
  if(i<=9*(o-4))out.push(A);return;
 }
 if(d>9||s+n*d>45)return;
 for(let x=0;x<=n;x++){let t=b+x*d*(d-1)/2;if(t<=36)go(d+1,n-x,s+x*d,t,[...A,x]);}
}
go(1,19,0,0,[]);
const expected=[[0,12,7],[1,10,8],[1,11,6,1],[2,8,9],[2,9,7,1],[3,6,10]];
if(count!==11||JSON.stringify(out)!==JSON.stringify(expected))throw Error("histograms");
```
