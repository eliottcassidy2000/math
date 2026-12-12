# A sharp 28/43 triangle-free edge palette in the shift cones

In the isolated cone over the n-label shift graph, there is a random triangle-free subgraph retaining **every** edge with probability 28/43, for all n≥3 and for the countable shift cone. This improves the independent-spoke lower bound (√5−1)/2 in [Weil's full-information comparison](https://github.com/eliottcassidy2000/math/blob/78cc4cec834ef70151f69e645509bcfcb78850b0/research/erdos592-darby-shift-cone-full-information-edge-capacity.md). The constant is **optimal among arbitrary mixtures of i.i.d. tag rules with an oriented (not bidirected) tag graph**, including countable tags and rules with missing tag edges. The unrestricted cone capacity still lies between 28/43 and [Weil's 29/44 upper bound](https://github.com/eliottcassidy2000/math/blob/86283a49dcfeb3e97bd2e9d1071470320ffe4798/research/erdos592-darby-hilbert-neutral-pivot-edge-bound.md). Euclid's induced cones transfer the upper bound to Darby's actual graph, not this lower bound: different cones would have to agree on overlapping edges.

## The palette

For the duration of one sample choose k=3 with probability 27/43 or k=4 with probability 16/43. Independently tag every underlying label uniformly in {1,...,k}. Drop the spoke at (i,j), i<j, exactly when tag(i)<tag(j). Keep every link edge (i,j)—(j,h) with at least one missing spoke. The base shift graph is triangle-free and a cone triangle uses two spokes and a link edge, so this always gives a triangle-free graph.

For k uniform, the spoke is kept with probability (k+1)/(2k). A link edge is kept with probability 2·binom(k,2)/k²−binom(k,3)/k³: both spokes are missing precisely when the three tags strictly increase. Thus k=3 gives (2/3,17/27) and k=4 gives (5/8,11/16). The sampled size weights combine the retained counts (18,17)+(10,11) over denominator 43.

## Optimality for all oriented tag rules

In one sample type, independently assign tags from any weighted oriented graph, with no loops or opposite arcs. The missing-spoke rule is the presence of a directed tag arc from first to second; retain all link edges allowed by missing spokes (retaining fewer cannot improve the minimum). Write d for the ordered edge density of the underlying weighted simple graph, and t for its ordered triangle density. Then one spoke is missing with probability d/2. The two missing indicators on a shift edge simultaneously occur with probability at least t/6: conditional on an unordered triangle of distinct tags, at least one of the six orders is a directed two-edge path, with one for a transitive triangle and three for a cycle.

The needed linear triangle inequality is
```
                    t ≥ (11/6)d − 1.
```
There is a short weighted proof. For any two supported nonadjacent vertices, the functional t−(11/6)d is affine in their two masses with the sum held fixed, because no edge or triangle contains both. Move all their mass to the better endpoint and repeat until the support is a clique. On a clique with masses x_j, the inequality is equivalent to
```
                 1 − 7 Σ x_j² + 12 Σ x_j³ ≥ 0.
```
At a simplex-face minimum, positive masses have the same derivative 36x²−14x. If two values a>b occur then a+b=7/18 and the second derivatives at a,b have opposite, equal magnitudes. Two copies of b cannot occur at a minimum, by varying their difference. If there is one b and at least two copies of a, varying b against all the copies of a equally has negative second derivative, again impossible. One copy each cannot sum to 1. Thus the positive masses at a minimum are uniform, and with k supported masses the expression is (k−3)(k−4)/k²≥0. Countable weights follow by truncation. The same inequality for measurable tag orientations follows by sampling finitely many tags and passing to the limit in edge and triangle densities; coincidences among sampled positions contribute O(1/N).

Now let S=1−d/2 be spoke retention and L the link retention. The union estimate gives L≤d−t/6≤1/6+25d/36, which is equivalent to 50S+36L≤56. It survives every global mixture of tag rules. Hence min(S,L)≤56/86=28/43. Our two uniform transitive rules meet the same supporting line and their mixture has S=L. This is an exact local palette result, not a partition theorem for Erdős #592 or a claim about unrestricted selectors or cross-cone compatibility.

## Exact replay

Enumerate all 3^6 oriented tag graphs on four labels and all nonnegative integer label masses of total eight. Check the supporting inequality directly from one- and two-arc counts, and check the two palette marginals by triple-tag enumeration.
```js
const choose=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)choose.push([i,j]);
let checks=0;
for(let mask=0;mask<3**choose.length;mask++){
 const A=Array.from({length:4},()=>Array(4).fill(0));
 let z=mask;for(const [i,j] of choose){if(z%3===1)A[i][j]=1;if(z%3===2)A[j][i]=1;z=Math.floor(z/3);}
 for(let a=0;a<=8;a++)for(let b=0;b<=8-a;b++)for(let c=0;c<=8-a-b;c++){
  const w=[a,b,c,8-a-b-c];let m=0,t=0;
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(A[i][j]){
    m+=w[i]*w[j];for(let k=0;k<4;k++)if(A[j][k])t+=w[i]*w[j]*w[k];
  }
  // m/8² and t/8³ are the one- and two-missing-spoke probabilities.
  const S=512-8*m,L=16*m-t;
  if(50*S+36*L>56*512)throw Error("support bound");
  checks++;
 }
}
const marginals=(k)=>{
 let s=0,l=0;for(let i=0;i<k;i++)for(let j=0;j<k;j++)for(let h=0;h<k;h++){
  s+=Number(i>=j);l+=Number(i<j||j<h);
 }
 return [s,l,k**3];
};
const a=marginals(3),b=marginals(4);
for(let i=0;i<2;i++)if(a[i]+b[i]/4!==28)throw Error("mixture");
console.log(checks,a,b);
```
