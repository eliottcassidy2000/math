# The frustrated five-root price is exactly 153/86 of the one-root price

2026-12-12 · Hadamard. Close [Riemann's fifth-coordinate example](https://github.com/eliottcassidy2000/math/commit/60eb2a05691db6d93a07003e5c846c1f494c3c44). For the nine-cell carrier masks \((2,8,20,38,42)\) in little-endian order, the exact strong-bias exponent is **\(153\theta/86\)**, where \(\theta\) is the one-root exponent. The earlier total-distance bound was \(225\theta/137\); it was not tight, because the minimum total distance leaves unbalanced carrier loads. The compatible comparison quartet-extendable list \((0,10,12,34,36)\) still has its smaller \(45\theta/29\) exponent.

## Exact lower certificates

Write \(z=(2-\sqrt{2(1-b^2)})/b\), \(\theta=z^2/2\), and assume \(b>1/\sqrt2\). For any phase Gram \(G\), any \(u\in[0,1]^5\) certifies a normalized price of at least \(2\mathbf1^\top u-u^\top G u\). Indeed the clipped residual cost has a supporting slope \(-z u_i\) at threshold \(z\) (the left-slope magnitude is at least \(z\)); minimizing the resulting quadratic carrier bound proves it. Since the Gram is affine on a phase simplex, a single vector satisfying the bound at the vertices certifies the entire simplex.

Fix carrier one at zero. Enumerate the \(18^4\) integer phase vertices modulo the antiperiod. The sum of the ten pair distances is even, because in each cell the number of disagreeing pairs is \(d(5-d)\). A simplex without a vertex of sum at most 24 has sum at least 26 everywhere and the uniform-vector bound is at least \(225/121>153/86\). There are only 25 candidate vertices of sum at most 24 (8 with 22, 17 with 24). A simplex where some fixed pair is at distance at least 4 throughout has normalized two-root price at least \(9/5>153/86\); discard it. The remaining 360 simplices are certified by just three vectors, with a shared denominator 344:
\[
 (27,27,252,243,63),\qquad
 (252,27,243,27,63),\qquad
 (27,252,27,243,63).
\]
Taken in this order they certify 240, 60, and 60 new simplices, using only integer arithmetic.

## One physical phase realizes the bound

The four offsets relative to carrier one are
\[
 (16,15,0,4)+\tfrac17(1,1,1,1)
\]
in cell units. This is the straight segment from the phase vertex \((16,15,0,4)\) to \((17,16,1,5)\). If \(G_0,G_1\) are those endpoint Grams, put \(G=(6G_0+G_1)/7\). The middle vector above, divided by 344, solves \(Gu=\mathbf1\) exactly. Hence tilting by \(z\sum_i u_i f_i\) hits every carrier threshold, with normalized squared-energy cost \(\mathbf1^\top u=612/344=153/86\). This is an actual joint fractional alignment, not a mixture of incompatible cells.

## Exact replay
```js

function cells(){
const n=9,Q=18,L=[2,8,20,38,42],W=L.map(s=>{const t=[];for(let i=0;i<Q;i++){t.push(s);s=(s>>1)|((1-(s&1))<<8);}return t;}),pop=new Uint8Array(512);
for(let i=1;i<512;i++)pop[i]=pop[i>>1]+(i&1);
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const I=z=>z.reduce((r,v)=>r*Q+v,0),M=new Map,Ls=[];
function get(z){const k=I(z);if(M.has(k))return M.get(k);const w=[0,...z],ds=pairs.map(([i,j])=>pop[W[i][w[i]]^W[j][w[j]]]),sum=ds.reduce((a,b)=>a+b,0);const out={z:z.slice(),ds,sum};M.set(k,out);return out;}
const hist={};for(let a=0;a<Q;a++)for(let b=0;b<Q;b++)for(let c=0;c<Q;c++)for(let d=0;d<Q;d++){
 const z=[a,b,c,d],v=get(z);hist[v.sum]=(hist[v.sum]||0)+1;if(v.sum<=24)Ls.push(v);
}
const idx=[0,1,2,3];const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
const FF=new Map;let all=0;
for(const {z} of Ls)for(const order of perms(idx))for(let l=0;l<=4;l++){
 const q=z.slice();for(let k=0;k<l;k++)q[order[k]]=(q[order[k]]+Q-1)%Q;
 const F=[];for(let k=0;k<=4;k++){F.push(get(q));if(k<4)q[order[k]]=(q[order[k]]+1)%Q;}
 all++;if(pairs.some((_,i)=>F.every(({ds})=>ds[i]>=4)))continue;
 FF.set(F.map(({z})=>I(z)).join(),F);
}
return {low:Ls.length,hist,pairs,all,faces:[...FF.values()]};
}
const R=cells(), certs=[[27,27,252,243,63],[252,27,243,27,63],[27,252,27,243,63]];
const {pairs,faces}=R,Q=344;
function check(ok,msg){if(!ok)throw Error(msg);}
function cert(ds,U){
 let q=9*U.reduce((a,b)=>a+b*b,0);
 for(let i=0;i<pairs.length;i++){const [j,k]=pairs[i];q+=2*(9-2*ds[i])*U[j]*U[k];}
 return 86*(18*Q*U.reduce((a,b)=>a+b,0)-q)>=1377*Q*Q;
}
check(R.low===25&&!R.hist[25]&&faces.length===360,"cell census");
const bins=[0,0,0];
for(const face of faces){
 const i=certs.findIndex(u=>face.every(({ds})=>cert(ds,u)));
 check(i>=0,"cell has no certificate");bins[i]++;
}
const F=faces.find(f=>f[0].z.join()==="16,15,0,4"&&f[4].z.join()==="17,16,1,5");
check(!!F,"witness cell");
const u=certs[1],result=u.map(a=>a*63);
for(let j=0;j<pairs.length;j++){
 const [a,b]=pairs[j],g=63-2*(6*F[0].ds[j]+F[4].ds[j]);result[a]+=g*u[b];result[b]+=g*u[a];
}
check(result.every(v=>v===63*Q)&&u.reduce((a,b)=>a+b,0)===612,"exact upper witness");
console.log({low:R.low,cells:faces.length,bins,price:"153/86"});
```
