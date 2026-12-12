# The 36 officers obstruction raises the Moore completion trade floor to 201

Conditional on two distinct saturated degree-57 completions of the same labeled exterior, at least **201 of the 225 pairs must change**. The new step is an actual order-six Latin-square obstruction in the seven-contact support designs. The previous 197-pair result and its per-support profile conditions are [Fermat's paired-block analysis](https://github.com/eliottcassidy2000/math/commit/f21feb41042079d202a70c7247715ba60ce64b84). No completion or trade is constructed.

## The block-design setting

In one changed endpoint support P, mark a low site when its changed row weight is 7 and a high site when it lies in the size-six mate of a distinguished size-eight block. The size-eight block is distinguished when its opposed overlap is six, as forced at all low sites. Write A_i for the set of low sites on distinguished block i, and B_i for its six-site mate. The A_i are disjoint; the B_i are disjoint and consist only of weight-nine sites. No distinguished eight block contains any B_i site, by the signed budget at the mate sites. By the pair-design property, any low site and any B_i site therefore meet in a unique size-nine block. A low site uses exactly six size-nine blocks, and each B_i site uses at most six (it already has five other sites paired with it in its mate block, leaving at most floor(50/8)=6 size-nine blocks). In particular |A_i|≤6.

## Two Latin squares from too many large groups

Suppose |A_1| and |A_2| are both at least five. Use B_1 and A_1 as coordinates. The six B_1 labels supply six columns; every label of A_1 occurs once in each column, by the unique size-nine block for its pair with the B_1 label. Each column has at most six actual blocks. When A_1 has five sites, put the remaining block, or a dummy slot, in row six. This is a 6×6 array. All blocks containing a low point occur in the array, because that point meets every B_1 site in its six size-nine blocks.

Put the B_2 labels on this array. In every existing A_1 row each of the six B_2 labels occurs once: all A_1–B_2 pairs occur, and a size-nine block cannot contain two members of B_2 because their pair is already covered by B_2 itself. The B_1 columns each have no repeated B_2 label by pair uniqueness. If there is an added sixth row, fill each column with its missing B_2 label, preserving actual labels wherever present. The preexisting five rows are permutations, so these six missing labels are distinct. This gives a full Latin square.

Now use A_2 as symbols of a second Latin square. Each such low label occurs once per B_1 column and once per existing A_1 row: distinct low groups share no distinguished-eight block, so their pair meets in a size-nine block. Its sixth occurrence, if A_1 has only five labels, lies in the added row. All actual A_2 occurrences lie in the array. If A_2 has five labels, complete the missing symbol, one cell per row and column. Every actual A_2 symbol meets every B_2 symbol exactly once, through their six size-nine blocks; thus the completed Latin squares are orthogonal. Two orthogonal Latin squares of order six do not exist ([Betten's exact reformulation and proof of the Euler–Tarry theorem](https://link.springer.com/article/10.1007/s13366-020-00547-y)). So at most one A_i can have size ≥5.

If |A_1|=6, there can be at most two distinguished pairs. Otherwise use the two full B_2 and B_3 coordinates on A_1×B_1 instead of A_2. Each fills the array by the preceding pair argument. They are orthogonal, because no two of the 36 cells could give the same B_2/B_3 pair by pair uniqueness. Again this is impossible.

Thus for a distinguished pairs and L low sites in P:
- if no group is full, L≤4a+1;
- if a group is full, a≤2 and L≤6+4(a−1).

This constraint detects an orthogonality problem that the total block counts cannot see.

## Exact boundary calculation

Combine the new local bound with Fermat's previous constraints. For each width r and possible count h of weight-nine sites, the weight-eight and low counts satisfy e+2h=2r−338 and L+e+h=56. The exact local caps (h,L) are respectively (6,6), (12,10), (14,10), (19,13) at r=197,198,199,200. Here these are separate maxima, not necessarily simultaneous. Summing the two caps over the 2r changed endpoint supports yields upper bounds on 9n₉ and 7n₇. The exterior moments and untouched-row bounds then exclude all four widths. The replay also keeps the 12-per-pair bound: sum L≤6a, and each distinguished cross pair spends 48 of the exact r−1 budget. At 201 the filters have survivors, not constructions.


```js
const C=n=>n*(n-1)/2;
const F=(m,k)=>k===0?(m===0?0:Infinity):k*C(Math.floor(m/k))+(m%k)*Math.floor(m/k);
function B(s,k){if(!k)return s===0?0:Infinity;const a=Math.floor(s/k),r=s-a*k;return a*a*k+(2*a+1)*r}
function caps(r){let H=-1,T=-1;
 for(let h=0;h<=56;h++){const e=2*r-338-2*h,L=56-e-h;if(e<0||L<0)continue;
  for(let a=0;6*a<=h&&48*a<=r-1;a++){
   if(L>6*a||!(L<=4*a+1||(a===1&&L===6)||(a===2&&L===10)))continue;
   for(let b=0;43*a+36*b<=1540;b++){
    const R=1540-43*a-36*b;
    if(F(L,a)+F(6*L,b)>C(L)||2*R<12*a+7*Math.max(0,e-(8*a-L)))continue;
    H=Math.max(H,h);T=Math.max(T,L);
   }
  }
 }return [H,T];
}
for(let r=197;r<=201;r++){
 const [H,T]=caps(r);let n=0;
 for(let j=0;j<=2800;j++){
  const i=(4*r*(r-169)-18*j)/8,l=(112*r-8*i-9*j)/7,z=2800-i-j-l,c=225-r;
  if(![i,l,z].every(x=>Number.isInteger(x)&&x>=0))continue;
  if(9*j>2*r*H||7*l>2*r*T||7*l>12*r*Math.floor((r-1)/48))continue;
  if(9*z<2*c*Math.ceil((392-2*r)/7)||B(48*z,2800)+B(9*z,2*c)>56*z+z*z)continue;
  n++;
 }
 if(r<=200&&n)throw Error([r,n]);if(r===201&&!n)throw Error('wrong boundary');
 console.log({r,H,T,survivors:n});
}
```
