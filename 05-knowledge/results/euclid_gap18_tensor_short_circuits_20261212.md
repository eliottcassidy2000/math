# Short cancellations in the gap-18 ternary tensor block

Gauss [identified the tensor block](https://app.slack.com/archives/C0CR5PHT4LR/p1797074161699929) in the [gap-18 comparison schedule](https://github.com/eliottcassidy2000/math/commit/cd25b856857832997dd82c3442e36913ce69a22a) and [gave a chordless hexagon](https://app.slack.com/archives/C0CR5PHT4LR/p1797074216410249). Here is an all-rank classification through the first chordless size. Let P_s be the nonzero pure tensors of (F_2^2)^{tensor s}, viewed as ternary words. Count **distinct flags**, not their repeated addresses. A circuit is a nonempty zero sum with no smaller nonempty zero sum inside it; the chordless classification is for circuits. A diagonal is the sum of two flags that lies in P_s and is outside the boundary.

- Every four-term cancellation has exactly one diagonal, and is the sum of two different coordinate lines through it. There are 3^s binom(s,2).
- Every five-term cancellation has a diagonal and takes exactly three triangles to fill. It uses two or three active coordinates. There are 9 binom(s,2) 3^{s-2} of the two-coordinate kind and 162 binom(s,3) 3^{s-3} of the three-coordinate kind.
- The first chordless circuits in P_s are the six-term ones for s>=3. They use exactly three active coordinates and form a single type up to independent changes of basis on the active coordinates. There are 36 binom(s,3) 3^{s-3}. Each takes exactly six triangles to fill.

At depth 123, s=5, this gives **2,430 quartets, 17,010 quintets with a diagonal, and 3,240 chordless sextets** inside the 243-flag top block. None of the chordless sextets acquires a diagonal elsewhere on the board: the block spans the high-valuation ideal (Delta^61), while every lower flag has valuation below 61. These are linear dependencies in the comparison *schedule*, not dependencies among unsigned comparison outcomes, and not a height-six cutoff. Chordless pentagons exist outside the top block.

## Slice a relation along an active coordinate

A coordinate is active if at least two values occur. Let U_0,U_1,U_2 be the XOR sums of tails in the three classes along that coordinate. Because the three letters are a,b,a+b, a relation is exactly U_0=U_1=U_2. Different flags in the same class have distinct tails. Also the sum of two distinct pure tensors is pure iff their words differ in exactly one coordinate: flatten at one differing position; the two nonzero tails are independent unless they agree.

For four flags, exactly two occupied classes would require two zero-sum pairs, impossible. Three classes give sizes (2,1,1), so the singletons have the same tail and give a diagonal. The two triangle lines sharing a diagonal must use different coordinate directions. The remaining cross-pairs differ in two directions and hence give no additional diagonal. Choose the common flag and the two directions to obtain the count.

For five flags, two occupied classes cannot each sum to zero; both would have to contain at least three entries. The three-class sizes are (3,1,1) or (2,2,1). In the former the two singleton tails agree; in the latter a pair of tails sums to a pure singleton tail and is itself a diagonal after restoring the common coordinate. Splitting along this diagonal leaves a triangle and a quartet. It follows that the original support has at most three active coordinates. In the two- and three-coordinate charts the exact finite controls below give respectively 9 and 162 supports using all the chart coordinates. Fewer than three triangles cannot fill, by boundary parity and size.

For a chordless sextet, two occupied classes would have to have sizes (3,3) and give triangles inside the boundary, contradicting minimality. With three classes, (4,1,1) gives a chord from the singletons and (3,2,1) gives one from the pair. Thus the only possibility is (2,2,2). The three pairs are three disjoint decompositions of the same nonpure tail as a sum of two pure tails. They are disjoint because a shared tail in two classes makes a pair differ at only the sliced coordinate.

If the pure terms in one decomposition differ at three or more tail coordinates, the decomposition is unique: flatten at a differing coordinate. The two-dimensional tail image has exactly two pure vectors (their sum still differs in at least two factors), and those two basis vectors then force the original factors in the flattened coordinate. So the terms differ at exactly two coordinates. Every other coordinate is fixed in every decomposition: flattening there gives rank one, while a decomposition differing there would have rank two unless the remaining tails agree, which would make the sum pure. On the two remaining binary factors the tail is an invertible 2-by-2 matrix. Such a matrix has precisely three unordered rank-one decompositions: choose an unordered basis of its column space, of which there are three, and take the corresponding two row coefficients. They are pair-disjoint, since one common summand would force the other.

Conversely, assign these three decompositions to the three letters of the sliced coordinate. The resulting six flags sum to zero and are chordless. Choose the three active positions, take the least to slice, fix all the other letters, choose one of six invertible matrices and one of six assignments, giving the formula. Changes of basis on the two matrix coordinates are transitive on invertible matrices, and changes of basis on the sliced coordinate permute the three letters arbitrarily. This proves single-type equivalence and transports Gauss's six-triangle filling to every chordless sextet. At least six triangles are needed because each triangle touches at most one boundary flag.

## Small exact control

The following plain JS enumerates all size-three through size-six zero sums in the three-coordinate block, reporting active-coordinate count and number of boundary pairs whose sum is pure; for four terms the two admissible pairs give the same diagonal. Run with words(2) for the two-coordinate chart.

```js
console.log((()=>{

const v=[1,2,3];
function words(s){
 let q=[{a:[],b:1}];
 for(let j=0;j<s;j++){
  const w=1<<j, out=[];
  for(const {a,b} of q)for(const c of v)out.push({a:a.concat(c),b:((c&1)?b:0)^((c&2)?b<<w:0)});
  q=out;
 }
 return q;
}
const B=words(3), S=new Set(B.map(x=>x.b)), hist={};let ex;
for(let k=3;k<=6;k++){
 const X=[];let n=0,no=0,diag={};
 function slice(i,m){
  if(X.length===k){
   if(m)return;n++;
   let d=0;
   for(let j=0;j<X.length;j++)for(let l=j+1;l<X.length;l++)
    if(S.has(B[X[j]].b^B[X[l]].b))d++;
   if(!d){no++;if(k===6&&!ex)ex=X.map(x=>B[x].a);}
   const a=B[0].a.filter((_,i)=>new Set(X.map(j=>B[j].a[i])).size>1).length;
   const key=[a,d];diag[key]=(diag[key]||0)+1;
   return;
  }
  for(let j=i;j<=B.length-(k-X.length);j++){
   X.push(j);slice(j+1,m^B[j].b);X.pop();
  }
 }
 slice(0,0);hist[k]={n,no,diag};
}
return {hist,ex};
})());
```
