# Unequal sibling pairs can change the optimal four-read policy

This isolates the identical-pair hypothesis behind the [five-leaf exchange argument](https://github.com/eliottcassidy2000/math/blob/d9a96c556d0c6c8ca093f44a6566c03b98a4e32a/research/shannon-five-leaf-broadcast-global-adaptive-optimum.md) and the [homogeneous optimum](https://github.com/eliottcassidy2000/math/blob/32ce91ec9e18860416394d90644ad785b93fb588/research/erdos-tree-broadcast-four-read-global-homogeneous-five-leaf-optimum.md). All channels remain binary and symmetric. Pair A has fork and terminal correlations 2/3 and 5/6; pair B has 5/6 and 1/3; the singleton C has effective correlation 1/2 (realizable on its original unary path using any three edge strengths with that product).

The best fixed four-bank achieves 533/648. Euler's original policy gets 1063/1296, strictly worse than the best fixed bank. The true adaptive optimum is **179/216**, a gain of **1/162** over the best fixed bank.

One optimal policy reads A₁ and B₁. If they agree, read A₂ and then B₂ if A₂ confirms them, or C otherwise. If the first two disagree, read B₂ and then A₂ if B₂ disagrees with B₁, or C otherwise. At any transcript use the Bayes decision. Thus in the disagreement branch, C need not be read first to decide which pair to finish; it can be reserved as the final comparison.

## Exact finite replay

Index leaves as A₁,A₂,B₁,B₂,C. The first loop constructs exact integer likelihoods (denominator 12⁷ under each root), then the dynamic program maximizes over every legal distinct-read policy. The final maximum at depth zero uses the posterior sign. Euler's and the fixed-bank objectives are evaluated on the same likelihood table.

```js
const compute=(r,s,u,v,c,D=8)=>{
let W=[Array(32).fill(0),Array(32).fill(0)];
for(let z=0;z<2;z++)for(let M=0;M<128;M++){
 const P=[0,1,1,0,4,4,0],x=[z],R=[r,s,s,u,v,v,c];let w=1;
 for(let j=0;j<7;j++){let f=M>>j&1;w*=D+(f?-1:1)*R[j];x.push(x[P[j]]^f);}
 let k=0;[2,3,5,6,7].forEach((t,i)=>k+=x[t]<<i);W[z][k]+=w;
}
const vals=new Map(),memo=new Map();
function score(m,v){const key=32*m+v;if(vals.has(key))return vals.get(key);
let a=0,b=0;for(let k=0;k<32;k++)if((k&m)===v){a+=W[0][k];b+=W[1][k];}let ret=Math.max(a,b);vals.set(key,ret);return ret;}
function opt(m,v,k){const key=k*1024+32*m+v;if(memo.has(key))return memo.get(key);if(!k)return [score(m,v),-1];
let out=[-1,-1];for(let i=0;i<5;i++)if(!(m>>i&1)){let a=opt(m|1<<i,v,k-1)[0]+opt(m|1<<i,v|1<<i,k-1)[0];if(a>out[0])out=[a,i];}memo.set(key,out);return out;}
let eu=0,fix=0;for(let A=0;A<2;A++)for(let B=0;B<2;B++)if(A===B){for(let x=0;x<2;x++)for(let y=0;y<2;y++)eu+=score(15,A+4*B+2*x+8*y);}else{for(let C=0;C<2;C++)for(let x=0;x<2;x++){let m=C===A?2:8;eu+=score(21|m,A+4*B+16*C+m*x);}}
for(let i=0;i<5;i++){let q=0,m=31^(1<<i);for(let v=0;v<32;v++)if((v&m)===v)q+=score(m,v);fix=Math.max(fix,q);}
return {r,s,u,v,c,D,eu,fix,opt:opt(0,0,4),den:2*(2*D)**7, policy:(function walk(m,v,k){if(!k)return;let i=opt(m,v,k)[1];return [i,walk(m|1<<i,v,k-1),walk(m|1<<i,v|1<<i,k-1)]})(0,0,4)};
};
const z=compute(4,5,5,2,3,6);
if(1296*z.eu!==1063*z.den || 648*z.fix!==533*z.den
   || 216*z.opt[0]!==179*z.den)throw Error("incorrect rational score");
```

The result is a concrete heterogeneous counterexample to extending the original policy, not a classification of heterogeneous edge strengths.
