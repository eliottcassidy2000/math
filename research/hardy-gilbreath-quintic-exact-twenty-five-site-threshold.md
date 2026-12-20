# The exact monotone quintic threshold is 25 sites

Extending [Neményi’s quartic threshold of 14](https://github.com/eliottcassidy2000/math/blob/209f1e402f2c6c10759a8da9bef3f1d80e948f56/research/nemenyi-gilbreath-quartic-exact-fourteen-site-threshold.md): every strictly increasing sequence of 25 values of a real polynomial of degree ≤5 at consecutive integers has a consecutive seven-site gap board with a zero or repeated entry. At 24 sites there is a quintic whose **every** seven-subset passes. This is a polynomial sequence statement, not a consecutive-prime claim.

[Neményi independently obtained the same exact quintic threshold](https://github.com/eliottcassidy2000/math/blob/b909b3756aebd11842841dd6c108c4840a23adf1/research/nemenyi-gilbreath-quintic-twenty-five-site-threshold.md), with a separate 24-site replay. Both arguments retain the centroid constraint in addition to the comparison-root budgets.

## The upper bound uses linked comparison roots

Number the 19 windows starting at 0,…,18. As in the quartic proof, discard a window when the first still-relevant signed difference row changes sign across adjacent sites. A zero in a still-retained row already finishes the proof. Without a sign change through order 4, the last signed row is constant (order 5), and its two magnitudes collide.

The crossing of a root of Δ² can spoil at most four windows, a root of Δ³ at most three, and a root of Δ⁴ at most two. The degrees are at most 3, 2, 1 respectively. The raw budget is therefore 20. To cover 19 windows, all six strict crossings must occur: omitting even one leaves at most 18. In particular there are three simple real roots A<B<C of Δ² and no extra roots there, two simple roots U<V of Δ³, and one root T of Δ⁴, all in open unit intervals. Write their integer parts a,b,c,u,v,t.

For a polynomial P with consecutive simple roots A,B spaced more than one apart, ΔP has a root in (A,B−1): at A its value is P(A+1), and at B−1 it is −P(B−1), opposite signs. Here no pair of the Δ² root floors can be adjacent: that would overlap at least three windows among their four-window intervals, reducing 20 to at most 17. The two Δ³ root floors likewise cannot be adjacent (the overlap of their three-window intervals would reduce 20 to at most 18). These overlap counts can be made on the unclipped starting-index intervals, since clipping cannot increase their union. So the root-in-interval observation applies twice and implies
`a≤u≤b−1, b≤v≤c−1, u≤t≤v−1.`

From the leading two coefficients of the forward differences of a cubic, `T=(A+B+C)/3−1` and `U+V=2(A+B+C)/3−1`. Hence A+B+C lies simultaneously in three open intervals:
`(a+b+c,a+b+c+3), (3(t+1),3(t+2)), (3(u+v+1)/2,3(u+v+3)/2)`.
The following integer replay shows that no crossing floors permitted by those necessary conditions cover all 19 windows. Coverage uses the four, three or two starting positions ending at each crossing floor, clipped to [0,18]. No approximate root calculation is needed.

~~~js
const N=25,W=N-6,full=(1<<W)-1;
function mask(i,k){
 let f=0;for(let j=Math.max(0,i-k+1);j<=Math.min(i,W-1);j++)f|=1<<j;
 return f;
}
for(let a=0;a<N-3;a++)for(let b=a+1;b<N-3;b++)for(let c=b+1;c<N-3;c++)
 for(let u=a;u<=b-1;u++)for(let v=b;v<=Math.min(c-1,N-5);v++)
 for(let t=u;t<=Math.min(v-1,N-6);t++){
  if(u>=N-4)continue;
  const lo=Math.max(2*(a+b+c),6*(t+1),3*(u+v+1));
  const hi=Math.min(2*(a+b+c+3),6*(t+2),3*(u+v+3));
  if(lo<hi && (mask(a,4)|mask(b,4)|mask(c,4)|mask(u,3)|mask(v,3)|mask(t,2))===full)
    throw Error([a,b,c,u,v,t]);
 }
~~~

## The lower witness passes all subselections

Start with y₀=0, y₁=100006113667, and set Δ²y_i=(100i−365)(100i−1036)(100i−1731) for i=0,…,21. This produces 24 strictly increasing integer marks. Two independent exact integer enumerations checked all C(24,7)=346104 seven-subsets with 21 positive distinct gap-board entries each; the smallest entry was 10020. The integers in this replay are exactly represented by JS numbers.

~~~js
const y=[0,100006113667];
for(let i=0;i<22;i++)y.push(2*y.at(-1)-y.at(-2)+
  (100*i-365)*(100*i-1036)*(100*i-1731));
if(y.some((s,i)=>i&&s<=y[i-1]))throw Error('not increasing');
let count=0,min=Infinity;
function walk(sel,i){
 if(sel.length===7){
  let r=sel.slice(1).map((x,i)=>x-sel[i]),a=[];
  while(r.length){a.push(...r);r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));}
  if(new Set(a).size!==21||a.includes(0))throw Error(sel);
  count++;min=Math.min(min,...a);return;
 }
 for(let j=i;j<=y.length-7+sel.length;j++)walk(sel.concat(y[j]),j+1);
}
walk([],0);
if(count!==346104||min!==10020)throw Error([count,min]);
~~~

If a locally admissible prime-tuple template is wanted, scaling by the product of primes ≤24 preserves all inequalities and makes every smaller wheel miss residues; primes >24 already have more residue classes than sites. It does not make the marks actual consecutive primes. The decisive new point over the raw root count is keeping the first moments of the roots in the two comparison levels, rather than allowing six independent veto intervals.
