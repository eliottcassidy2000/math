# No 266-gap odd cap-nine prime run starts through 10^46

The [sharp admissible bound of 266](https://github.com/eliottcassidy2000/math/blob/0ef278725848fd537946d54ad2b1b8aef0e07b72/research/gilbreath-odd-cap-nine-sharp-admissible-ceiling-266.md) leaves two possible wheel phases through 61. Their optimal-path DAGs are reflections. Each phase has a unique start and end, **3,522,410,053,632** longest paths, **313** sites used by at least one of them, and **224 compulsory prime marks**. Counting paths rather than enumerating words makes it possible to sieve only these compulsory sites. This rules out actual runs of length 266 for starts at most **10^46**, so the unconditional ceiling there is **265**.

## Exact path intersection and CRT audit

Let D(i) be the longest incoming height at a site in the through-61 residue window. On each edge D increases by at most one in a longest-path traceback, with equality required at each step of a longest path. Count ways B(i) to reach a site from height zero along increasing-height edges, and ways C(i) from that site to a height-266 site. Their product counts all longest paths through i, because the join is unique. Compare B(i)C(i) against the total. In this way the two gigantic catalogs reduce to two lists of 224 marks.

For each phase the required start freezes one residue modulo each prime through 61. For q≤13 the full start is congruent to twice the local half start plus 1. For a later wheel prime with forbidden residue R, translation adds (q−1)/2−R in the half-coordinate, so the full start is congruent to twice the difference between the local half start and R. At each prime 67 through 113 sieve against the 224 marks. The number of surviving residues is 870,912 per phase modulo 31610054640417607788145206291543662493274686990. In [0,10^46] these lanes yield respectively 275,283 and 275,603 individual starts. Every one fails at a compulsory mark using a prime through 163. The separate small-start check through 163 requires testing a violating prefix only through 163+266·18; the largest run beginning there has far fewer than 266 gaps.

As in the [cap-seven compulsory-mark audit](https://github.com/eliottcassidy2000/math/blob/5ecb5f70b6b26f0105dd3775693ba3566a4f0aa1/research/gilbreath-cap7-no-68-run-through-223e18.md), these are necessary prime constraints, not an independence assumption. The unconditional all-height bound remains 266, and the admissible witness is unchanged.

```js
const M=15015,cut=4729,G=[1,3,5,7,9],base=[3,5,7,11,13],X=[];
for(let i=0;i<M;i++)if(base.every(p=>(2*(i+cut)+1)%p))X.push(i);
const D=new Int16Array(M),Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const mods=Q.map(p=>Uint8Array.from({length:M},(_,i)=>(i+cut)%p));
function scan(R){
 D.fill(-1);let max=0,end=0;
 outer:for(let i of X){
  for(let j=0;j<R.length;j++)if(mods[j][i]===R[j])continue outer;
  let z=-1;for(let g of G)if(i>=g&&D[i-g]>z)z=D[i-g];
  D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
 }
 return {max,end};
}

const R0=[[8,8,6,9,16,16,29,30,27,17,57,41],[12,15,12,12,25,13,20,20,41,51,30,28]];
let O=[];
for(const R of R0){const z=scan(R),B=Array(M).fill(0n),C=Array(M).fill(0n);
for(let i=0;i<M;i++)if(D[i]>=0){if(D[i]===0)B[i]=1n;else for(const g of G)if(i>=g&&D[i-g]===D[i]-1)B[i]+=B[i-g];}
for(let i=M-1;i>=0;i--)if(D[i]>=0){if(D[i]===z.max)C[i]=1n;else for(const g of G)if(i+g<M&&D[i+g]===D[i]+1)C[i]+=C[i+g];}
let tot=0n;for(let i=0;i<M;i++)if(D[i]===z.max)tot+=B[i];
const core=[],union=[],S=[],E=[];for(let i=0;i<M;i++)if(B[i]*C[i]>0n){union.push(i+cut);if(D[i]===0)S.push(i+cut);if(D[i]===z.max)E.push(i+cut);if(B[i]*C[i]===tot)core.push(i+cut);}
O.push({R,total:tot.toString(),S,E,core,union});
}
const B0=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61];
const Q0=[67,71,73,79,83,89,97,101,103,107,109,113];
const P0=[127,131,137,139,149,151,157,163],mod=(x,p)=>(x%p+p)%p;
for(let k=0;k<O.length;k++){
 const f=O[k];
 if(f.total!=="3522410053632"||f.S.length!==1||f.E.length!==1||f.core.length!==224||f.union.length!==313)throw Error("DAG");
 let a=[0n],m=1n;const c=f.core.map(i=>2*(i-f.S[0]));
 function join(p,R){const pp=BigInt(p),b=[];let u=1;while(Number(m%pp)*u%p!==1)u++;
   for(const x of a)for(const r of R)b.push(x+m*BigInt(mod((r-Number(x%pp))*u,p)));
   a=b;m*=pp;
 }
 B0.forEach((p,i)=>join(p,[p===2?1:i<=5?mod(2*f.S[0]+1,p):mod(2*(f.S[0]-f.R[i-6]),p)]));
 for(const p of Q0)join(p,Array.from({length:p},(_,r)=>r).filter(r=>c.every(x=>(x+r)%p)));
 if(a.length!==870912||m!==31610054640417607788145206291543662493274686990n)throw Error("CRT");
 let n=0;for(const b of a)for(let x=b;x<=10n**46n;x+=m){
   n++;if(x<=163n)throw Error("small routed start");if(!P0.some(p=>{const r=Number(x%BigInt(p));return c.some(z=>(r+z)%p===0)}))throw Error("survivor "+x);
 }
 if(n!==[275283,275603][k])throw Error("count");
}
const H=163+266*18, comp=new Uint8Array(H+1);
for(let p=2;p*p<=H;p++)if(!comp[p])for(let x=p*p;x<=H;x+=p)comp[x]=1;
let last=2,L=0,s=0,max=0;for(let p=3;p<=H;p++)if(!comp[p]){
 if(G.includes((p-last)/2)){if(!L)s=last;L++;if(s<=163)max=Math.max(max,L);}else L=0;
 last=p;
}
if(max>=266)throw Error("small start");
```
