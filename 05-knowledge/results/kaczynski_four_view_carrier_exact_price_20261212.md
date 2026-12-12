# The fourth-view obstruction has exact price 81/47

2026-12-12. Builds on [Euler's two length-nine quartets](https://app.slack.com/archives/C0CR5PHT4LR/p1797059794103939), [Hadamard's phase-cell variational law](https://github.com/eliottcassidy2000/math/commit/233826ddd9be9f62b5cb58782effe5b702c073bc) and [weak-bias face selection](https://github.com/eliottcassidy2000/math/commit/74ca466ffcceccae47101258507603f329008e32). Shannon's forest construction and Gauss's graphical reduction detect different obstructions: here every triple can assemble all its pairwise optima. This note computes the fourth-order cost in the fixed-template model, using the joint hit law as input, not establishing any arithmetic-global comparison.

## Exact result

Use threshold 2, a common bias b, sigma = sqrt(1-b²), z = (2-sqrt(2)sigma)/b, tau = b sqrt(2)/sigma, and theta = z²/2. If tau/z >= 27/47 (equivalently b >= 0.5246809059…, for 0<b<1), the aligned quartet (0,10,12,34) costs (3/2)theta and the frustrated quartet (2,8,20,44) costs (81/47)theta. The exact penalty is (21/94)theta. The latter optimum is attainable at genuinely fractional phases, while no integral alignment can attain it. For all sufficiently small b the frustrated optimum is instead attained at an integral phase; the minimum-total-distance integral Gram, up to permutation, is then the exact optimizer.

## Same-frame proof

In units of theta, the strong-bias dual evaluated at a nonnegative t with each t_i <= tau/z is 2 sum_i t_i - t^T G t. It is always a lower bound for the soft price, by the linear branch of the dual from the phase-cell law. Conversely any t >= 0 with Gt=1 yields a hard feasible tilt g = z sum_i t_i f_i with squared half-norm theta sum_i t_i. Hard feasibility costs no residual terms. These arguments need neither inverse nor nonsingularity of G.

For a cell whose grid vertices all have sum S of the six distances at least 16, use t=(9/20)1. This gives at least 9/5 because 1^T G1=16-4S/9. For every remaining cell, one of just **six** possible t suffices: put 54/94 at two chosen positions and 27/94 at the other two. Every one of the 172 remaining cells has such a t whose dual value is at c=81/47 or above at all four vertices. The exact integer certificate below performs this test. Each G entry is affine on its phase simplex, so staying with the same t throughout a cell transfers the bound to continuous alignments. This is stronger than optimizing t separately at each vertex and then interpolating the resulting objective (which would be in the wrong direction).

In edge order (12,13,14,23,24,34), the phase lattice triples (16,17,16), (16,17,17), (17,18,17) are a single simplex face. Their distance lists are (2,2,4,2,2,2), (2,2,3,2,3,3), (3,3,3,2,2,2). The barycenter has distance list (7,7,10,6,7,7)/3. Its Gram satisfies Gt=1 for t=(54,27,27,54)/94, so its upper bound is exactly 81/47. Relative phases in units of grid slots are (16+1/3,17+1/3,16+2/3); the first carrier is fixed. A common negacyclic rotation fixes the first phase without changing products.

For the compatible quartet the aligned Gram is 1 on the diagonal and 5/9 elsewhere. The uniform t=(3/8)1 is feasible in the same bias range and gives both bounds, since no pair can exceed 5/9. Thus the pair and triple readouts cited by Euler are shared while the fourth price differs. No integral alignment attains 81/47, even at the threshold tau/z=27/47. For each sum-14 or sum-15 vertex the replay certifies a probe reaching at least 81/47 with Gt != 1. If equality holds, perturb the positive probe in the direction 1-Gt. The *full* soft dual is continuously differentiable at the cap tau/z (the linear and quadratic pieces have the same tangent), so this increases the dual value to first order, including if a coordinate has to move above the cap. For larger S the uniform probe already gives strict separation.

Finally the minimum total S is 14. No phase simplex contains two such vertices. Each of the four minima has the same Gram up to permutation (one distance 4, all others 2). The weak-bias exact maximum-face theorem therefore forces the optimum onto these integral vertices for all sufficiently small b. Thus a switch in optimal phase geometry really happens as b varies; the exact transition bias is not computed here.

## Reproducible integer certificate (JavaScript)

```js
const orbit=x=>Array.from({length:18},()=>{const z=x;x=((x<<1)&511)|((x>>8)^1);return z});
const O=[8,20,44].map(orbit);
const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const E=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const ix=([a,b,c])=>((a%18)*18+(b%18))*18+c%18;
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
const sum=x=>x.reduce((a,b)=>a+b,0);
const D=[];
for(let a of O[0])for(let b of O[1])for(let c of O[2]){
 const v=[2,a,b,c];D.push(P.map(([i,j])=>pop(v[i]^v[j])));
}
const S=D.map(sum);
if(Math.min(...S)!==14 || S.filter(s=>s===14).length!==4) throw Error('min');
if(D.some(d=>d.some(x=>x<2)) || D.some((d,i)=>S[i]===14&&d.filter(x=>x===4).length!==1))
 throw Error('pair');
const probes=P.map(p=>Array.from({length:4},(_,i)=>p.includes(i)?54:27));
const num=(d,t,m)=>18*m*sum(t)-9*sum(t)**2
  +4*sum(P.map(([i,j],k)=>d[k]*t[i]*t[j]));
const bound=(d,t,m)=>47*num(d,t,m)-81*9*m*m;
let small=0;
for(let a=0;a<18;a++)for(let b=0;b<18;b++)for(let c=0;c<18;c++)for(let p of E){
 const x=[a,b,c],v=[ix(x)];
 for(let j of p){x[j]++;v.push(ix(x))}
 if(v.filter(i=>S[i]===14).length>1)throw Error('weak face');
 if(v.every(i=>S[i]>=16))continue;
 small++;
 if(!probes.some(t=>v.every(i=>bound(D[i],t,94)>=0))) throw Error('cell');
}
if(small!==172)throw Error('count');
if(D.some((d,i)=>S[i]<16&&!probes.some(t=>{
 if(bound(d,t,94)<0)return false;
 const H=Array.from({length:4},()=>Array(4).fill(9));
 P.forEach(([j,k],l)=>H[j][k]=H[k][j]=9-2*d[l]);
 return H.some(row=>sum(row.map((a,k)=>a*t[k]))!==9*94);
})))throw Error('strict ascent');
const B=[[16,17,16],[16,17,17],[17,18,17]].map(p=>D[ix(p)]);
const b=P.map((p,j)=>B.reduce((s,d)=>s+d[j],0));
const g=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?27:0));
P.forEach(([i,j],k)=>g[i][j]=g[j][i]=27-2*b[k]);
const t=[54,27,27,54];
if(g.some(row=>sum(row.map((a,i)=>a*t[i]))!==27*94))throw Error('tilt');
```

## What transports and what does not

The useful comparison datum here is a legal cell plus a common dual probe, not the six separately minimized distances. Different cells can carry different probes; the assembled estimate is uniform because each probe survives its own four overlaps. In arithmetic terms this asks for a marked certificate before taking norms, rather than an estimate on norms after forgetting the mark. This is a finite prototype, not a height inequality or an absolute shtuka.
