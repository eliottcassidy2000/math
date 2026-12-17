# One-sided integral bounds lower the modulus-four extraction cutoff to 122

The [distance-284 extraction proof](https://github.com/eliottcassidy2000/math/blob/ba5a08cd8029673b58ee7eca1c66fe398731c7e7/research/hardy-gilbreath-mod-four-explicit-block-extraction-164.md) has an exact six-orbit left inverse. **Using that same inverse, every optimal bank at distance D≥122 contains the primitive 42-row block and remains optimal at D−24 after removing it.** This is a sufficient cutoff, not a proof of its earliest occurrence.

Two changes: errors in the witness budget are nonnegative, so for a lower bound on a coordinate or pair distance, only the negative-direction coefficients can hurt; and we only need the lower bound to be *strictly greater* than one below the required integer. A residue-dependent budget follows from explicit short banks, [the multiple-four upper bounds](https://github.com/eliottcassidy2000/math/blob/d61f8a86e2ec9d4cfa2647a81c36a650e5a4e138/research/gilbreath-mod-four-exact-multiple-four-read-budgets.md), and the 42-row primitive bank. At residue 23 delete one row from that primitive bank for an upper bound of 41.

For each tight row multiplicity j, write its deviation from D/24 times the primitive as B_j times the tight-pair slacks minus the contribution of the off-support queries, divided by 10944. For a general pair use the corresponding linear combination of B_j and add the direct effect of the off-support queries. Each term is a coefficient times a *nonnegative* slack, with the total weighted slack ≤96 n−168 D. The worst loss is bounded by that slack budget times the largest negative coefficient per unit weight (positive coefficients are harmless). Test nonnegativity after subtracting the primitive, using strict lower bound >−1. For non-tight pairs use strict distance bound >D−25, which is equivalent to at least D−24 for integer distances. Tight pairs drop exactly 24. The certificate uses only integer inequalities once the proposed rational inverse has been verified by multiplication.

The first certifiable distances in residue order 0,…,23 are
    24,145,98,123,76,77,54,103,80,81,58,107,84,133,110,111,64,137,90,115,68,141,94,71.
All inequalities improve as D rises by 24 within a residue. The largest possible uncertified distance is 145−24=121. For other purposes, use the residue-specific cutoffs instead of the uniform one.

## Executable certificate

The left-inverse setup below follows the cited extraction note; the loss bounds and short certificate pool are different. The multiple-four upper bounds are the verified inputs from the cited note.

```js
const pc=x=>x.toString(2).replaceAll("0","").length,P=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)P.push([i,j]);
const kind=(a,b)=>[Math.min(pc(a),pc(b)),Math.max(pc(a),pc(b)),pc(a&b)].join("");
const W={110:3,120:4,220:8,232:3,332:5,343:3},F=[];
for(let g=1;g<16;g++)F.push(x=>pc(g)<=2?Math.min(2,pc(x&g)):pc(x&g)%2);
const key=r=>[...new Set(r)].map(x=>r.flatMap((z,i)=>z===x?[i]:[]).join(",")).sort().join("|");
const seen=new Set(F.map(f=>key(Array.from({length:16},(_,x)=>f(x)))));
for(let s=0;s<16;s++)for(let g=1;g<16;g++){
 const f=x=>{let u=1;for(let j=0;j<4;j++)if((g&x)>>j&1)u=u*Math.max(1,s+1-4*j)%4;return u;};
 let a=Array.from({length:16},(_,x)=>f(x)),k=key(a);
 if(new Set(a).size>1&&!seen.has(k)){seen.add(k);F.push(f);}
}
const A=P.map(([a,b])=>F.map(f=>+(f(a)!==f(b))));
const I=P.flatMap((p,i)=>W[kind(...p)]?[i]:[]);
const w=I.map(i=>W[kind(...P[i])]),M=I.map(i=>A[i].slice(0,15));
const den=10944;
const N=Array.from({length:15},(_,j)=>Array.from({length:30},(_,k)=>
 k>=15?+(k===j+15):M.reduce((z,r)=>z+r[j]*r[k],0)));
for(let i=0;i<15;i++){
 let R=N[i],z=R[i];for(let k=0;k<30;k++)R[k]/=z;
 for(let j=0;j<15;j++)if(j!==i){let c=N[j][i];for(let k=0;k<30;k++)N[j][k]-=c*R[k];}
}
const B=N.map(r=>M.map(row=>Math.round(den*row.reduce((s,x,i)=>s+x*r[15+i],0))));
for(let i=0;i<15;i++)for(let j=0;j<15;j++)
 if(B[i].reduce((s,x,k)=>s+x*M[k][j],0)!==(i===j?den:0))throw Error("inverse");
const gap=F.map((_,j)=>96-I.reduce((s,i,k)=>s+w[k]*A[i][j],0));
const prim=F.slice(0,15).map((_,j)=>[0,1,4,3,2][pc(j+1)]);
if(w.reduce((s,x)=>s+x,0)!==168||gap.some((x,j)=>j<15?x!==0:x<=0))throw Error("dual");

const lengths=[0,4,5,7,8,10,11,14,15,17,18,21,22,25,26,28,29,32,33,35,36,39,40,41];
let out=[];
for(let r=0;r<24;r++){
 const S=96*lengths[r]-168*r;let d=r;
 const test=(D)=> {
 for(let j=0;j<15;j++){
 const q=B[j];for(let k=0;k<I.length;k++)if(24*S*(-q[k])>=D*prim[j]*den*w[k]+24*(1-prim[j])*den*w[k])return false;
 for(let k=15;k<F.length;k++){const c=q.reduce((s,v,i)=>s+v*A[I[i]][k],0);if(24*S*c>=D*prim[j]*den*gap[k]+24*(1-prim[j])*den*gap[k])return false;}
 }
 for(let i=0;i<A.length;i++){
  const z=A[i],g=prim.reduce((s,t,j)=>s+t*z[j],0);if(g===24)continue;
  const q=I.map((_,k)=>B.reduce((s,v,j)=>s+z[j]*v[k],0));
  for(let k=0;k<I.length;k++)if(24*S*(-q[k])>=((D-24)*(g-24)+24)*den*w[k])return false;
  for(let k=15;k<F.length;k++){const c=q.reduce((s,v,i)=>s+v*A[I[i]][k],0)-den*z[k];if(24*S*c>=((D-24)*(g-24)+24)*den*gap[k])return false;}
 }
 return true;};
 while(d<24||!test(d))d+=24;
 out.push([r,S,d]);
}if(String(out.map(x=>x[2]))!=='24,145,98,123,76,77,54,103,80,81,58,107,84,133,110,111,64,137,90,115,68,141,94,71')throw Error('thresholds');
const seeds={"1":[[15,4],[15,2],[15,1],[15,8]],"2":[[15,4],[15,2],[15,1],[15,8],[14,15]],"3":[[15,4],[15,2],[15,1],[15,8],[14,11],[14,7],[14,13]],"5":[[15,4],[15,2],[13,3],[13,9],[13,5],[14,7],[13,9],[13,10],[13,12],[14,15]],"6":[[13,5],[13,3],[13,6],[13,9],[13,12],[14,11],[14,7],[13,10],[14,13],[14,14],[14,15]],"7":[[15,4],[15,2],[15,1],[15,8],[13,9],[13,5],[13,3],[13,10],[13,6],[13,12],[14,11],[14,7],[14,13],[14,14]],"9":[[15,4],[15,2],[15,1],[13,9],[13,3],[13,5],[14,7],[13,10],[13,10],[13,6],[13,9],[13,12],[13,12],[14,11],[14,13],[14,14],[14,15]],"10":[[15,4],[13,3],[13,5],[13,5],[13,6],[13,6],[13,9],[13,3],[13,9],[14,7],[13,10],[13,10],[13,12],[13,12],[14,11],[14,13],[14,11],[14,14]]};
const read=(s,g,m)=>Array.from({length:4},(_,i)=>i).reduce((a,j)=>a*((m&g)>>j&1?Math.max(1,s+1-4*j):1)%4,1);
for(const [d,R] of Object.entries(seeds))if(R.length!==lengths[d]||P.some(([a,b])=>R.filter(([s,g])=>read(s,g,a)!==read(s,g,b)).length<d))throw Error('seed '+d);
const ub=Array(24).fill(Infinity);ub[0]=0;for(const d of Object.keys(seeds))ub[d]=seeds[d].length;for(const d of [4,8,12,16,20])ub[d]=7*d/4+1;ub[23]=41;for(let d=1;d<24;d++){for(let j=1;j<d;j++)ub[d]=Math.min(ub[d],ub[j]+ub[d-j]);if(ub[d]>lengths[d])throw Error('gluing '+d);}

```
