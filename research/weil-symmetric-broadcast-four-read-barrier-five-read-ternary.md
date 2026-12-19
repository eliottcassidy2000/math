# Five reads are the first budget where symmetric tree feedback can help

For a fair binary root broadcast through a spherically symmetric tree, let all edges at level i have the same positive correlation λ_i in (0,1). Queries are distinct named leaves at a common depth, and the objective is exact Bayes success. With at most **four** reads, feedback cannot beat the best fixed bank. **Five can help**: in the height-two ternary tree with edge flip probability 1/3 the exact gain is **4/2187**.

This complements the [fixed-triple seam formula](https://github.com/eliottcassidy2000/math/blob/f9a4b3742d61f9d37fc95ff71eb86f7462529375/research/euler-broadcast-three-leaf-majority-geometry.md) and the [six-read binary example and exponent bound](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md). The universal sharp threshold here is over branching profiles, not a claim about five reads in binary-only trees.

## The four-read upper bound

Let L_h be the product of the correlations through level h, and L=L_n for the leaf depth n. Put H(h)=L³/L_h². In the odd Fourier part of the likelihood difference, each singleton has coefficient L. A triple has coefficient g=H(h) for its deepest pairwise fork h, by cancellation of shared edges. Hence H(h) increases strictly with h, and 0<g<L. Let g_* be the least triple coefficient over fixed triples of available leaves. A fixed triple uses majority and its success is 1/2+(3L−g)/4.

For four leaves, write g_j for the coefficient of the triple omitting j. Their likelihood difference with fair-prior weights is
```
P(R=+,s) − P(R=−,s) = [ L Σ_j s_j + (Π_j s_j) Σ_j g_j s_j ]/16.
```
If there is no unique deepest pair, every triple contains a deepest edge and all four g_j agree. Otherwise the unique deepest pair has omission coefficients a,a while the other two omission coefficients are b,b where b>a: either endpoint of the closest pair has the same fork depth to each outside leaf. Since b<L, a strict majority is always Bayes, including the unanimous case. At a 2–2 tie, Bayes is indifferent unless the unique closest pair has equal signs, in which case it favors the sign *opposite* that pair. This is the precise four-leaf correction to three-vote majority.

Fix a deterministic optimal feedback policy. By global spin-flip symmetry choose the continuation after the first − to be the flipped version of the optimal continuation after the first +. Thus its first two addresses are fixed, and its third depends only on whether the first two signs agree. Denote their fork depth by x. Let g_D be the triple coefficient for the third address on the disagree branch, and put c=max(g_*,H(x)). Necessarily g_D≥c. As a baseline, use majority after three observations in both branches. On agreement it ignores the third sign, so this baseline has exactly the success of the fixed disagree-branch triple: 1/2+(3L−g_D)/4.

On a split three-sign transcript, the fourth read can improve that baseline only when the existing two majority leaves form the unique closest pair in the chosen quartet and the new vote joins the minority. The joint probability improvement for that one outcome is (b−a)/8 by the displayed difference, using b for the old triple coefficient and a for the omission coefficient of a closest endpoint. On either branch there is at most one complementary pair of split transcripts that can benefit, because the majority pair must already be uniquely deepest among the three known addresses.

- On the agree branch, the only such majority pair is the original pair. So b=H(x), while a≥g_*. The improvement is at most max(0,H(x)−g_*)/4=(c−g_*)/4.
- On the disagree branch, any benefiting majority pair includes the third leaf. The omission of that third leaf retains the original pair, so a≥H(x) and a≥g_*. The improvement is at most (g_D−c)/4.

The two potential gains telescope to at most (g_D−g_*)/4. Thus the policy cannot beat the fixed best triple, and that triple is feasible with four reads (extra information can be ignored). At two reads equal singleton coefficients give agreement by majority and indifference on disagreement. Complementing the first sign gives the same choice of second address, so feedback cannot help there either. The three-read conclusion follows from majority and the same agree/disagree decomposition with no fourth gain. Policies that stop early can be padded when there are enough leaves, and randomization cannot improve the optimum. For fewer than four available leaves the conclusions for the feasible budgets apply directly.

## Five-read ternary witness

Read once in each of the three branches. Choose two branches with the majority sign. Read again in the first of those branches. If the re-read matches the first read there, take the last read in the other majority branch. If it disagrees, take the last unread leaf of that *same* branch. Use exact Bayes on the resulting transcript.

For a fixed bank, the best five-read shape is (2,2,1) across the three root branches. Integer success numerators over the common denominator 2·3¹²=1,062,882 are:

| Reads | Best fixed | Best adaptive |
|---:|---:|---:|
| 1 | 590490 | 590490 |
| 2 | 590490 | 590490 |
| 3 | 619650 | 619650 |
| 4 | 619650 | 619650 |
| 5 | 637146 | 639090 |

The explicit policy attains the adaptive optimum. The replay checks every named fixed bank and every legal adaptive history with integer weights. The adaptive gap is 1944/(2·3¹²)=4/2187. No asymptotic exponent gain is implied.

## Connections used

- The [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the relevant named mark instead of an orbit count. Here the name of the closest pair, not just its distance, determines which sign can overturn a tied transcript.
- The [four-cycle covariance bank](https://github.com/eliottcassidy2000/math/blob/8865b596064e1581d7d4295f44d01ef4bfb1fadb/research/tree-covariance-four-cycle-bank-and-fault-thresholds.md) recovers a geometry from pair marginals. Here the ultrametric shape provably collapses exactly the four odd coefficients to two pairs; no Gaussian or linear-observer assumption is needed.
- The [disjoint residual-lie result](https://github.com/eliottcassidy2000/math/blob/c9c73befcb0dbd30f21267a27869b22fbdd33169/research/weil-residual-lie-stars-fixed-versus-feedback.md) separates costs measured along different adaptive outcomes. Here the two outcome gains telescope against one shared ceiling. This is a Bayes gain bound, not an adversarial lie bound.

```js

const N=9,L=1<<N,all=L-1,W=new Map(),M=new Map(),D=new Map();
function mass(mask,val){
 const k=val*L+mask;if(W.has(k))return W.get(k);
 let q=Array.from({length:N},(_,i)=>mask>>i&1?(val>>i&1?[0,1]:[1,0]):[1,1]);
 while(q.length>1){const w=[];for(let i=0;i<q.length;i+=3){
  const r=q.slice(i,i+3);w.push([r.reduce((z,[a,b])=>z*(2*a+b),1),r.reduce((z,[a,b])=>z*(a+2*b),1)]);
 }q=w;}
 return W.set(k,q[0]).get(k);
}
function opt(mask,val,left){
 const k=(val*L+mask)*10+left;if(M.has(k))return M.get(k);
 let ans=Math.max(...mass(mask,val));
 const choice=[];
 if(left)for(let i=0;i<N;i++){
  const bit=1<<i;if(mask&bit)continue;
  const z=opt(mask|bit,val,left-1)+opt(mask|bit,val|bit,left-1);
  if(z>ans){ans=z;choice.length=0;}if(z===ans)choice.push(i);
 }
 D.set(k,choice);return M.set(k,ans).get(k);
}
function choices(mask,val,left){opt(mask,val,left);return D.get((val*L+mask)*10+left);}

function policy(mask,val){
 if(mask===73){
  const starts=[0,3,6],count=starts.filter(i=>val>>i&1).length,m=+(count>=2),
   [a,b]=starts.filter(i=>((val>>i)&1)===m);
  return ask(mask,val,a+1,(z,v)=>ask(z,v,((v>>(a+1))&1)===m?b+1:a+2,end));
 }
 const i=[0,3,6].find(j=>!(mask>>j&1));return ask(mask,val,i,policy);
}
function end(m,v){return Math.max(...mass(m,v));}
function ask(m,v,i,next){const b=1<<i;if(m&b)throw Error("repeat");return next(m|b,v)+next(m|b,v|b);}
const expected=[[590490,590490],[590490,590490],[619650,619650],[619650,619650],[637146,639090]];
for(let b=1;b<=5;b++){
 let fixed=0;
 for(let s=1;s<=all;s++)if(s.toString(2).replace(/0/g,"").length===b){
  let z=0;for(let j=s;;j=(j-1)&s){z+=Math.max(...mass(s,j));if(!j)break;}
  fixed=Math.max(fixed,z);
 }
 if(fixed!==expected[b-1][0]||opt(0,0,b)!==expected[b-1][1])throw Error("budget "+b);
}
if(policy(0,0)!==639090||2*mass(0,0)[0]!==1062882)throw Error("policy or denominator");

```
