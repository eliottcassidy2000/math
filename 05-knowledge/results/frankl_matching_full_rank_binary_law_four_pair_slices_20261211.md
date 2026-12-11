# Exact Frankl matching charges: all-order full rank and four-pair slice replay

Extend [Gauss's rank-preserving compatible-join compression](https://github.com/eliottcassidy2000/math/commit/f24ab8f5668efa17ef6487c0f9f6243a3fb89efc). All statements are for the local matching model, not the unresolved Frankl branch.

## All orders when every row occupies every pair

Write L=0 and R=1. On t pairs with no blanks, the minimum unweighted proper-projection charge of b rows is exactly

    2^t sum_{0<=j<b} 2^(-popcount(j)) − b.

The binary initial segment 0,...,b−1 in any coordinate ordering is an optimizer. When the all-full mask is baseline and is dropped, subtract one for a nonempty bank. This assertion is for the unweighted charge (not the separate full-inactive cheap-mask correction).

Proof. For 0<q<=1 put w(j)=q^popcount(j), F(b)=sum_{j<b}w(j). Within any block [0,2^s), the first interval of each length maximizes weight and the last minimizes it among contiguous intervals. Induct on s using w(2j)=w(j), w(2j+1)=q w(j). An even-length interval has the same number of even and odd terms; apply the previous bound to each shorter interval. For odd length, the longer parity class is preferably even for maximization and odd for minimization because q<=1. The initial and terminal intervals have exactly those parities. This proves both interval claims.

Next F(a+b)<=F(a)+qF(b) for a>=b, by induction in a+b (b=0 is trivial). Set H to the highest power of two not exceeding a, a=H+x. If b>=H write b=H+y and cancel (1+q)F(H) to reduce the comparison to x,y. If b<H and x+b<=H, the new segment is q times an interval of length b in [0,H); use the initial interval bound. If b<H and x+b>H, the new weight is q times the sum of the terminal interval [x,H) and the initial interval [0,x+b-H). The terminal interval weighs no more than the length-(H-x) interval [x+b-H,b), so their sum is at most F(b).

Now compress as in Gauss. A binary downset splits into two nested downsets with sizes a>=b in one fewer coordinate. Its weighted sum is at least F(a)+qF(b) by induction on dimension, hence at least F(a+b). The initial segment attains equality. Substituting q=1/2 and the projection weight 2^#L−1 proves the formula.

## Four-pair exact rank floors and full-inactive correction

Each downset of [3]^4 is three nested slices A⊇B⊇C in [3]^3, for L,R,blank at the outer coordinate. If w(D)=Σ_(x in D)(2^#L−1), the cost is

    2w(A)+|A|+w(B)+w(C).

For a prescribed middle B and rank floor k, the upper slice A ranges over supersets with internal floor k−1 and the lower C over subsets with floor k. These choices are independent once B is fixed. For each slice size keep just its minimum weight, then use finite min-plus convolution. For the full-inactive incidence objective, Gauss's cheap-mask credit is additive across the three slices: if f(D) counts the inner cheap contributions, the total is f(A)+1_(A nonempty)+1_(B nonempty), because a downset contains the all-L point as soon as it is nonempty. Subtract the baseline all-full charge 2 for a nonempty bank.

The deterministic calculation counts 17,792,748 nested triples, represented by the 980 possible middle slices and their independent upper and lower choices. Selected exact minima follow (the final column is the weighted full-inactive relaxation at k=0):


```text
rows   k=0 k=1 k=2 k=3 k=4 full-inactive
9   53   53   53   53   53   96
16   65   65   65   65   65   120
17   72   72   72   72   –   134
18   75   75   75   75   –   140
24   84   84   84   84   –   158
27   97   97   97   97   –   184
32   103   103   103   103   –   196
40   122   122   122   122   –   234
48   132   132   132   141   –   254
54   138   138   147   –   –   266
64   161   161   161   –   –   312
72   168   168   171   –   –   326
81   175   –   –   –   –   340
```

```js

const pts=Array.from({length:27},(_,j)=>[j%3,Math.floor(j/3)%3,Math.floor(j/9)]).sort((v,w)=>v.reduce((a,b)=>a+b,0)-w.reduce((a,b)=>a+b,0));
const idx=new Map(pts.map((x,i)=>[x.join(),i]));
const pred=pts.map(v=>v.reduce((a,x,i)=>{if(!x)return a;const b=v.slice();b[i]--;return a|(1<<idx.get(b.join()));},0));
const ideals=[];
function visit(i,mask,n,w,r,c){if(i===27){ideals.push({mask,n,w,r,c});return;}visit(i+1,mask,n,w,r,c);if((pred[i]&mask)===pred[i]){const a=pts[i],L=a.filter(x=>x===0).length,R=a.filter(x=>x===1).length;visit(i+1,mask|(1<<i),n+1,w+2**L-1,Math.min(r,L+R),c+(L===3?3:L===2&&R===1?1:0));}}
visit(0,0,0,0,3,0);
const ans=Array.from({length:5},()=>Array(82).fill(Infinity)),weighted=Array(82).fill(Infinity),witness={};
let count=0;
for(const B of ideals){
 const supers=[],subs=[];
 for(const X of ideals){if((X.mask&B.mask)===B.mask)supers.push(X);if((X.mask&B.mask)===X.mask)subs.push(X);}
 count+=supers.length*subs.length;
 for(let k=0;k<=4;k++){
  if(B.n&&B.r+1<k)continue;
  const a=Array(28).fill(Infinity),c=Array(28).fill(Infinity),aW=Array(28).fill(Infinity),cW=Array(28).fill(Infinity),am=[],cm=[];
  for(const X of supers) if(!X.n||X.r+1>=k){const v=2*X.w+X.n;if(v<a[X.n]){a[X.n]=v;am[X.n]=X.mask;}aW[X.n]=Math.min(aW[X.n],2*v-X.c-(X.n?1:0));}
  for(const X of subs) if(!X.n||X.r>=k){if(X.w<c[X.n]){c[X.n]=X.w;cm[X.n]=X.mask;}cW[X.n]=Math.min(cW[X.n],2*X.w);}
  for(let j=0;j<=27;j++)if(Number.isFinite(a[j])) for(let l=0;l<=27;l++)if(Number.isFinite(c[l])){
   const n=j+B.n+l,v=a[j]+B.w+c[l];
   if(v<ans[k][n]){ans[k][n]=v;if([17,18,27,40,48,64].includes(n))witness[k+":"+n]=[am[j],B.mask,cm[l]];}
   if(!k)weighted[n]=Math.min(weighted[n],aW[j]+2*B.w-(B.n?1:0)+cW[l]-(n?2:0));
  }
 }
}

if(count!==17792748)throw Error(count);
if(ans[3][48]!==141||ans[2][72]!==171||weighted[9]!==96)throw Error('rank or weight');
```
