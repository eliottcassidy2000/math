# Counting internal triangles closes the sharp omission threshold down to 14 labels

The sharp n>3q threshold from the [31-label result](https://github.com/eliottcassidy2000/math/blob/e0b5a90903adb37d44d5ff713cdcd232e38d26d5/research/tournament-triangle-sharp-n-vs-3q-bound-and-31-bank.md) holds for every n>=14 and d=n-2-q>0. The original tripartite example establishes necessity when n<=3q. This extends the [25-label degree-prefix and common-neighbor proof](https://github.com/eliottcassidy2000/math/blob/2f8c2e6f1b513e77dc08cb7cdaa9a1acbd7d24d5/research/tournament-triangle-omission-n25-common-neighbor-fence.md).

For the residual parameters (r>d and r(n-3q)<=3(d-1)), the surviving weight is at least r(n-q)-sum(deg^2)+4t_3. Choose the top k vertices by degree, and compute the common-neighbor floor of the linked proof using the minimum number L of internal edges (from cut-minimality and total degree). That floor counts triangles with exactly two vertices inside. Count triangles with all three vertices inside as well. In a k-vertex graph with E edges, the sum of inside common-neighbor counts over edges is at least sum(deg_inside^2)-kE, since the union of the two neighborhoods at an edge has size at most k. The square-sum lower bound is 4E²/k, so there are at least max(0,ceil((4E²-k²E)/(3k))) inside triangles. The positive part is nondecreasing, so one can substitute L. The two bounds are additive, and then maximize over k.

The following replay checks all residual sizes through 30, including the prior degree-prefix cases not yet archived. It uses only necessary inequalities: an outside vertex contributes at most min(k,d_i) towards the top k degrees; the unknown tail contributes at most its total degree and at most its size times the cap per vertex. The square upper bound used to prune comes from concentrating the remaining sum at the cap. The only unproved cases by this replay below 14 are (n,q,r)=(7,2,6),(10,3,12),(13,4,18). These are not counterexamples.

```js
function test(n,r,D,capSq){
let nodes=0;function rec(ds,left,cap,sq){nodes++;const slots=n-ds.length;if(left>slots*cap||left<0)return true;
if(!left){if(sq<=capSq)return true;let p=0;for(let k=1;k<=ds.length;k++){p+=ds[k-1];if(p>k*(k-1)+ds.slice(k).reduce((s,d)=>s+Math.min(k,d),0))return true;}let T=0,m=ds.length,A=ds[0];for(let k=2;k<=m;k++){A+=ds[k-1];const lower=Math.max(0,A-r,Math.ceil((A-Math.floor(k*(n-k)/2))/2));if(lower>k*(k-1)/2)return true;const w=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)w.push(Math.max(0,ds[i]+ds[j]-m-k+2));w.sort((a,b)=>a-b);T=Math.max(T,w.slice(0,lower).reduce((s,x)=>s+x,0)+Math.max(0,Math.ceil((4*lower*lower-k*k*lower)/(3*k))));}return sq-4*T<=capSq;}
if(sq+Math.floor(left/cap)*cap*cap+(left%cap)**2<=capSq)return true;
for(let d=Math.min(cap,left);d>=Math.ceil(left/slots);d--){const next=[...ds,d], rem=left-d;let acc=0,ok=true;for(let k=1;k<=next.length;k++){acc+=next[k-1];if(acc>k*(k-1)+next.slice(k).reduce((s,y)=>s+Math.min(k,y),0)+Math.min(rem,(slots-1)*Math.min(k,d))){ok=false;break;}}if(ok&&!rec(next,rem,d,sq+d*d))return false;}return true;
}return [rec([],2*r,D,0),nodes];}
const unresolved=[];
for(let n=4;n<=30;n++)for(let q=0;3*q<n;q++){
 const d=n-2-q;if(d<=0)continue;
 for(let r=d+1;r*(n-3*q)<=3*(d-1);r++){
  if(!test(n,r,(n-1)>>1,r*(n-q)-d)[0])unresolved.push([n,q,r]);
 }
}
if(JSON.stringify(unresolved)!=="[[7,2,6],[10,3,12],[13,4,18]]")throw Error(JSON.stringify(unresolved));
```

The two triangle types are distinct named readouts of the same support graph. Replacing them by one undifferentiated degree cap loses the small-board certificate.
