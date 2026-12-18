# Three cyclic runs can beat every two-run central carry profile

The [one-short-run correction](https://github.com/eliottcassidy2000/abstract-structures/blob/2516b3e06b6a1fd6919903f9ea63b9e4a3382229/abstract-concepts/repunit-central-carry-one-short-run-exact-limit.md) gives 7/36 in its largest two-run limit. With more than one short run the dependence on run count is not monotone. In the binary two-block Mersenne model, **every residue with two runs of each color has normalized central count <1/5**, but the three-run profile (1,1,2,1,1,2) already gives **53/256>1/5**. Holding the four singletons fixed and increasing both length-2 runs to m makes the count tend to **5/24**. This does not challenge the single-run global candidate 1/3.

## A finite certificate covering arbitrary two-run lengths

Use the [independent cyclic reset model](https://github.com/eliottcassidy2000/math/blob/f203c4cd3cb7d67c06cb23e6ae8cbbf821a9c63d/research/hardy-binary-repunit-carry-resets-run-anticoncentration.md). Cap each run length at B=10 and couple the reset coins in the retained prefixes. If every capped run contains a reset in its first B positions, every omitted tail sits at its target carry. The discrepancy from central weight is unchanged: omitted carry ones and the change in the target count cancel exactly. The retained cyclic carry path agrees with the original because its run-to-run terminal states are the same. The exceptional event costs at most h·2^(−B) where h is the number of capped run coordinates, even if several tails can interact. For nonconstant residues the all-keep case has no central path.

The trace recursion below checks just 10^4 capped profiles, covering **all** lengths through the error bound. The maximum of normalized trace plus its cap error is 51740.125/262144 = 0.1973729133605957, from the profile (1,10,10,10) up to symmetry. The arithmetic is exact: every transfer uses binary dyadic halves, with exponent at most 40, and the cap error has denominator 2^10.

## The three-run limit

Take alternating bits with cyclic run lengths (1,1,m,1,1,m). The two long runs have opposite colors. Each resets with probability 1−2^(−m); expose independent coins and extend their tails indefinitely. Split the cycle into a two-singleton bridge followed by a long run, and its complemented copy. In the first bridge, orient the input carry to be 1; the next two targets are 0 and 1, and the long run's target is 0. If the first singleton keeps its input carry, the bridge contributes +1 and enters the long run at 1 (probability 1/2). If the first singleton resets and the second keeps, the bridge contributes −1 and enters at target 0 (probability 1/4). If both reset, it contributes 0 and enters the long run at 1 (probability 1/4).

Writing G for the number of keeps before a reset, with Pr(G=j)=2^(−j−1), the ideal discrepancy on this block is therefore 1+G, −1, or G with the respective probabilities above. The opposite block is its negative with independent coins. Their equality probability is the sum of squares of the first law, which has masses 1/4 at −1, 1/8 at 0, and (5/8)2^(−j) at j≥1. It is 5/24. The finite coupling error is at most 2·2^(−m). This explains why adding an alternating pair of short runs can raise the central count despite decreasing the all-long limiting count.

~~~js
function central(lens){
 const w=lens.reduce((a,b,i)=>a+(i%2?0:b),0),L=lens.reduce((a,b)=>a+b);let result=0;
 for(let t=0;t<2;t++){let x=new Float64Array(w+1),y=x.slice(),a=x.slice(),b=x.slice();(t?y:x)[0]=1;
 for(let i=0;i<lens.length;i++)for(let j=0;j<lens[i];j++){
  for(let s=0;s<=w;s++){a[s]=(i%2?(2*x[s]+y[s]):x[s])/2;b[s]=s?(i%2?y[s-1]:x[s-1]+2*y[s-1])/2:0;}
  [x,a]=[a,x];[y,b]=[b,y];}
 result+=(t?y:x)[w];}return result;
}
function grid(r,B){const f=Array(2*r).fill(1);let best=0,pure=0,who,nom;
function go(j){if(j<f.length){for(f[j]=1;f[j]<=B;f[j]++)go(j+1);return}
const p=central(f),u=p+f.reduce((s,a)=>s+(a===B?2**(-B):0),0);
if(u>best){best=u;who=f.slice()}if(p>pure){pure=p;nom=f.slice()}}
go(0);return {r,B,best,who,pure,nom}}

const A=grid(2,10);
if(A.best!==51740.125/262144)throw Error("envelope");
if(central([1,1,2,1,1,2])!==53/256)throw Error("witness");
console.log(A);
~~~

The [run-count Fourier bound](https://github.com/eliottcassidy2000/math/blob/f203c4cd3cb7d67c06cb23e6ae8cbbf821a9c63d/research/hardy-binary-repunit-carry-resets-run-anticoncentration.md) remains valid, but cannot be interpreted as a monotone pointwise ordering by run count. This is an integer multiplicity result with no prime indicators.
