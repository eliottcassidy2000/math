# Exact full seams with separately balanced singleton and double populations

Let the frozen diagonal triangles of a complete tripartite seam have k copies of each of the three one-red words and l copies of each of the three two-red words, with k,l positive. Put m=3(k+l). The exact minimum number of red edges in a legal coloring (every triangle has both colors) is

    m² + 3l + k² + kl = 10k² + 19kl + 9l² + 3l.

This extends [Kaczynski's equal-population result](https://github.com/eliottcassidy2000/math/blob/273b533bbb42f0f1bfede846059b086b0b7cb340/05-knowledge/results/erdos151_full_seam_six_types_20261212/README.md) to arbitrary ratios. The minimum does not change mechanism at k=l, although its lower-bound certificate does.

## A six-layer weighted test

Put e(i,j) = (off-diagonal red count between layers i and j) − 2. The seam red total is m²+3l+sum e. Sample one layer of each of the six types. Let S, C, D be the sums of e on singleton–singleton, singleton–double, and double–double pairs of these six samples. All same-type e's omitted by the sample are nonnegative. The six-sample constraints are:

- S ≥ 1, C ≥ 0, D ≥ 0. A mixed singleton–double pair never has negative e. The unlike singleton triple is not tight. The three-double triple absorbs any negative pair.
- If C=0, then S ≥ 2 and D ≥ 1. These are separate exclusions: the six-layer test forbids (C=0,S≤1) and (C=0,D=0), with the remaining coordinate unrestricted.

In particular, if C≥1 the weighted charge k²S+klC+l²D is at least k²+kl. If C=0 it is at least 2k²+l²; this is at least k²+kl since k²−kl+l²>0. (Thus the support test is enough at all ratios; no ratio-specific search is needed.) Averaging over the six independent samples gives exactly the charge between distinct frozen types. Adding the nonnegative same-type charges finishes the lower bound.

## A single optimal schedule

Orient red cyclically A→B→C→A, blue oppositely. A chain label such as ABC gives the order of the three sites of one layer. The two-red chains are ABC, BCA, CAB. In the following schedule each ordinary item places all vertices named there; braces tie two parts and mean everything inside is blue except the forced diagonal reds. Read each chain in order:

    BAC:B, BCA:B, ABC:A, ACB:A, BAC:A,
    { BCA:CA, CAB:CA },
    ACB:C, BAC:C, CBA:C,
    { ABC:BC },
    ACB:B, CAB:B, CBA:B, CBA:A.

Every edge between distinct blocks is directed forward; there are at most two parts within any block. Hence no directed triangle and no monochromatic triangle. For a singleton batch in part U of size q, its cost is q times the earlier predecessor-part population. For a tied cyclic pair U,V with q layers, it is q times (earlier predecessor of U + earlier U + 1). The nonzero contributions in order are

    4l²+2l,   k(k+l) three times,   l(3k+4l+1),
    k(3k+2l), l(3k+2l), k(3k+2l), k(2k+4l).

Their sum is 10k²+19kl+9l²+3l.

## Standalone six-layer replay

Each layer pair has six off-diagonal bits. Load exactly its permitted masks after enforcing its own two-layer triangles. A triangle on three distinct layers reads one bit from each of three pair domains. If two domains force the same bit, delete that bit from the third; then branch over a whole pair mask, without a cap. The checks below include all lower bounds used above.
```js

function solve(D,spec){
 const m=D.length,P=[],key={};for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){key[i+','+j]=P.length;P.push([i,j]);}
 const slot=(i,j,p)=>i===j?[-1,D[i]>>p&1]:[key[Math.min(i,j)+','+Math.max(i,j)],2*p+ +(i>j)];
 const groups=Array.from(P,()=>[]),T=[];
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++){
  let Q=[slot(i,j,0),slot(i,k,1),slot(j,k,2)], I=[...new Set(Q.filter(([p])=>p>=0).map(([p])=>p))];
  if(I.length===1)groups[I[0]].push(Q);if(I.length===3)T.push(Q);
 }
 const valid=(Q,F)=>{const [a,b,c]=Q.map(([p,k])=>p<0?k:F(p,k));return a!==b||a!==c;};
 const N=P.map(([i,j],p)=>Array.from({length:64},(_,a)=>a).filter(a=>(spec[i+','+j]===undefined||a.toString(2).replaceAll('0','').length===2+spec[i+','+j])&&groups[p].every(Q=>valid(Q,(_,k)=>a>>k&1))));
 const inc=P.map((_,i)=>T.flatMap((Q,k)=>Q.some(([p])=>p===i)?[k]:[]));
 let nodes=0;
 function dfs(N,work){
  nodes++;const W=new Set(work);
  while(W.size){let t=W.values().next().value;W.delete(t);let Q=T[t],B=Q.map(([p,k])=>N[p].reduce((b,a)=>b|1<<(a>>k&1),0));
    for(let i=0;i<3;i++)if(B[(i+1)%3]===B[(i+2)%3]&&B[(i+1)%3]!==3){
     const [p,k]=Q[i], Z=N[p].filter(a=>1<<(a>>k&1)!==B[(i+1)%3]);if(!Z.length)return null;
     if(Z.length!==N[p].length){N[p]=Z;for(const u of inc[p])W.add(u);}
   }
  }
  let p=-1;for(let i=0;i<N.length;i++){if(!N[i].length)return null;if(N[i].length>1&&(p<0||N[i].length<N[p].length))p=i;}
  if(p<0)return N.flat();
  for(const w of N[p]){let X=N.slice();X[p]=[w];let R=dfs(X,inc[p]);if(R)return R;}return null;
 }
 const R=dfs(N,T.map((_,i)=>i));return {R,nodes,P};
}
const D=[1,2,4,3,5,6],S={};
for(let i=0;i<3;i++)for(let j=3;j<6;j++)S[i+','+j]=0;
const small=D.slice(0,3),large=D.slice(3);
for(const i of D)for(const j of D)for(let e=-2;e<(i>2&&i!==4&&j>2&&j!==4&&i!==j?-1:0);e++)
 if(solve([i,j],{'0,1':e}).R)throw Error('pair baseline');
const B=[-1,0,1,2,3,4];
for (const a of B) for(const b of B) for(const c of B){
 const q={'0,1':a,'0,2':b,'1,2':c};
 if(a+b+c<0&&solve(large,q).R)throw Error('double baseline');
 if(a===0&&b===0&&c===0&&solve(small,q).R)throw Error('single baseline');
 if(a+b+c===0&&solve(D,{...S,'3,4':a,'3,5':b,'4,5':c}).R)throw Error('cross or double');
 if(a>=0&&b>=0&&c>=0&&a+b+c<=1&&solve(D,{...S,...q}).R)throw Error('cross or single');
}
console.log('all checks passed');

```

The weighted charge test remembers which overlap paid for the repair. Three unconditional scalar minima would not suffice to recover the kl term. This is an exact frozen-seam theorem, not a proof of unrestricted Erdős #151.
