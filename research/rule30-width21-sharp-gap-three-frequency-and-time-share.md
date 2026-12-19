# Sharp frequency and time share of three-zero gaps at Rule 30 width 21

In the free-boundary 21-site strip under a hypothetically alternating center, count m consecutive complete gaps and let K of them contain exactly three zero samples. Write L=Σ(g+1) over those gaps, so their elapsed physical time is 2L ticks. The exact uniform inequalities are

    4K − m ≤ 21,          13K − L ≤ 63

from the first mark; for every interval starting after at least one earlier complete gap they sharpen to **18** and **54**, respectively. Each of these four additive constants is attained: use the seven-gap startup run of 3s, or an interior six-run. This quantifies the [extremal-run and spill table](https://github.com/eliottcassidy2000/math/blob/80ca49ed7ec4aaa7e6c7b0151e8ce718c20269ff/research/rule30-21-site-gap-three-extremal-launch-and-spill.md), which alone only bounds consecutive repetitions.

Asymptotically, three-zero gaps are at most **one quarter of all complete gaps**, and their elapsed time is at most **4/13 of all ticks**. Both bounds are sharp in the strip: after the prefix `11134113411`, repeat the gap word **3411**. The condition is only necessary under eventual alternation of the actual singleton. The [width-21 exclusion of a constant 3-stream](https://github.com/eliottcassidy2000/math/blob/5423fbbb069f8a21a93bebe64bfd5b7dd0d9a7cb/research/rule30-gap-three-sharp-right-strip-exclusion.md) is much weaker than this frequency statement, but the present proof still leaves site 22 free.

## Exact potentials and one common maximizing cycle

After the first sampled one, construct the deterministic subset graph of all possible gap labels 1–4; the earlier four-site result justifies the alphabet. Its 4,531 vertices are reachable exact subsets of right states. This construction merges states only by exact sorted equality; the hash is a bucket address, not an equality test.

On an edge of gap g use the respective integer weights

    w₁(g)=4·1{g=3}−1,       w₂(g)=13·1{g=3}−(g+1).

Starting with potential zero on the relevant origins and no distance on other vertices, relax the inequalities `P(v)≥P(u)+w(u→v)` until no value changes. The replay verifies them again at stabilization. With only the first vertex initialized, maximum potentials are 21 and 63. With every vertex that has an incoming edge initialized, they are 18 and 54. Those latter vertices include every possible post-startup vertex and are closed under continuation. Every path score is bounded by terminal minus initial potential, proving the inequalities exactly. Explicit words of seven 3s and one 1 followed by six 3s certify sharpness of the two finite allowances.

At the state reached by `11134113411`, one pass of 3411 returns to the very same subset. Every finite prefix of its infinite repetition is realizable, and finite branching gives a single infinite realization. The cycle has one 3-gap among four, and `(3+1)+(4+1)+(1+1)+(1+1)=13` sampled intervals. Its 3-gap occupies four of those, so it saturates both asymptotic ratios. No floating-point spectral judgment is used.

Archive connections: [first births versus actual recurrence](https://github.com/eliottcassidy2000/math/blob/763570bcfa83f155557fa0e6ed9fcaae2b4ab8ce/research/rule150-exact-language-recurrence-gap.md) motivates weighting closed paths rather than the longest startup; [count-weighted Rule 150 birth polynomials](https://github.com/eliottcassidy2000/math/blob/663ad941b6a6e4c77231fd216c3d86a4fe50c3b7/research/rule150-birth-time-moments-near-dyadic-widths.md) keep distinct the normalization by observations and by elapsed time; [the finite Gilbreath weighted read curve](https://github.com/eliottcassidy2000/math/blob/756be9e7bf583c819428b105a81bcf54e0f54727/research/gilbreath-global-threshold-budget-for-every-distance.md) supplies a contrasting example where distinct constraints are met by one extremizer. The potential proof measures conditional strip traffic and supplies no proof of center alternation or of its impossibility.

## Node replay

~~~js

function fullGapGraph(w){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Int32Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  stamp++;let n=0;
  for(let i=0;i<S.length;i++){
   const s=S[i];if((s&1)!==b)continue;const x=F(s,0,0),y=F(s,0,1);
   for(const z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)])if(marks[z]!==stamp){marks[z]=stamp;buf[n++]=z;}
  }
  return buf.slice(0,n).sort();
 }
 
const least=step(Uint32Array.from({length:N},(_,i)=>i),1);
function key(S){let a=0,b=0;for(let i=0;i<S.length;i++){a=(a+Math.imul(S[i]+1,2654435761^(i<<4)))|0;b=Math.imul(31,b)^S[i];}return S.length+":"+a+":"+b;}
const Q=[least],seen=new Map([[key(least),[0]]]),E=[];
for(let i=0;i<Q.length;i++){
 let S=Q[i];E[i]=[];
 for(let gap=1;gap<=4;gap++){
  S=step(S,0);const R=step(S,1);if(!R.length){E[i].push(-1);continue;}
  const k=key(R),a=seen.get(k)??[];let z=a.find(u=>R.every((v,j)=>v===Q[u][j]));
  if(z===undefined){z=Q.length;Q.push(R);a.push(z);seen.set(k,a);}
  E[i].push(z);
 }
}
return E;
}

const E=fullGapGraph(21), all=E.flat().filter(j=>j>=0);
function cert(W,initial){
 const P=new Int32Array(E.length).fill(-1000000);for(const i of initial)P[i]=0;
 for(let j=0;j<E.length;j++){
  let changed=false;
  for(let a=0;a<E.length;a++)if(P[a]>-1000000)
   for(let i=0;i<4;i++){const b=E[a][i];if(b<0)continue;const s=P[a]+W[i];if(s>P[b]){P[b]=s;changed=true;}}
  if(!changed){
   if(E.some((row,a)=>P[a]>-1000000&&row.some((b,i)=>b>=0&&P[b]<P[a]+W[i])))throw Error("invalid potential");
   return {steps:j,max:Math.max(...P)};
  }
 }
 throw Error("positive cycle");
}
let out=[];
for(const w of [[-1,-1,3,-1],[-2,-3,9,-5]])out.push([cert(w,[0]),cert(w,all)]);
function path(a,s){for(const d of s){a=E[a][Number(d)-1];if(a<0)throw Error("word rejected");}return a;}
const v=path(0,"11134113411");
if(E.length!==4531||path(v,"3411")!==v||path(0,"3333333")<0||path(0,"1333333")<0||
   JSON.stringify(out)!=="[[{\"steps\":11,\"max\":21},{\"steps\":10,\"max\":18}],[{\"steps\":11,\"max\":63},{\"steps\":9,\"max\":54}]]")
 throw Error(JSON.stringify({n:E.length,v,out}));
console.log(JSON.stringify({n:E.length,v,out}));
~~~
