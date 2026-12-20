# Gilbreath staircase: exact two-row supports and a prime wheel at the first unresolved wall depth

The [sharp shared-parent cap](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) keeps the same middle input and computes a maximum without intermediate screens. The [prior six-screen local test](https://github.com/eliottcassidy2000/math/blob/6a0f023227288a77949c311c19a92ecc620bfd88/research/gilbreath-shared-middle-progression-screening.md) finds a maximum or tests a proposed height by fixed-dimensional lattice feasibility. In the common-modulus case there is a stronger output: all feasible heights, including missing interior values, have a constant-size representation without sweeping through the height range.

## Exact local support packet

Write the three inputs A,B,C, two intermediate heights P=|A−B| and Q=|C−B|, and output W=|P−Q|. For each of these six variables prescribe a nonnegative arithmetic progression of common step M (the colors and endpoints can differ). The exact two-row output set is a union of at most 1,536 progressions, each of step M or 2M. The number of integer arithmetic and comparison operations is bounded independently of all interval lengths and of M.

Choose the signs of the three absolute values (eight choices); inconsistent colors eliminate a choice. Write every variable as its canonical residue plus M times an integer index. If j is B's index, the normalized P interval is the intersection of its stated screen with an interval whose endpoints are ±j+constant, and the same holds for Q. Check the two intervals for nonemptiness. Subtract them in the sign of W: independently chosen integers in intervals give every integer between the minimum and maximum difference. Intersect with the stated W screen. There are six max/min selections (four from P,Q, then two from W), hence at most 64 choices for a fixed sign triple. Each choice is valid over an interval of integers j, cut out by affine inequalities expressing the chosen endpoints and nonemptiness. Over it the remaining W interval has affine endpoints with slopes in {−2,−1,0,1,2}.

If the normalized output width is identically zero on a piece, the support of that piece is a progression of step 1 or 2 (a constant is a singleton). Otherwise width zero can occur only at an endpoint or in a singleton piece. Peel these at most two endpoint singletons. In the rest every output interval contains two consecutive integers, and neighboring lower endpoints differ by at most two; the intervals overlap or touch, so their union is one integer interval. Multiply by M and restore the residue. This gives 8·64·3 as a simple uniform bound. It concerns a shared **local** triple with its screens; overlapping triples are not automatically a single consistent global prime history.

For example use M=2, A={0}, B={0,2,4,6,8}, C={10}, P={2,4}, Q={6,8}, and allow every even output 0 through 10. Only B=2 and B=4 survive. The exact output is {2,6}, with a missing 4 that every ordinary parity interval containing both would admit. Intermediate screens therefore call for a support rather than just a cap.

## One arithmetic toll for the actual depth-508 bottleneck

[Euclid's path audit](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md) finds that at depth 508 all maximizing orange-and-parity paths pay the cell (3,257). That cell must pay **at least four**, rather than the coarse two, to close the finite wall bound.

Its input half-gap tape is locally (a,3,2,1), with a even and positive; the first folded height |a−3| is known orange (≥2). The other two first-fold entries are both 1, so the third-fold value is ||a−3|−1|. Positivity, parity, and that first orange entry leave a≥6. The third-fold height could be 2 only at a=6. But the named start prime is 1637, and that half-gap puts the next prime at 1637+12=1649=17·97. This kills the only low support value; the next possible height is at least 4. In particular we do not need to read the actual critical height 6. In the finite replay the other three local gaps and the first orange flag are read from the prime panel, and the divisibility test is independent of the height of the bottleneck itself.

The mechanism generalizes to a tape (a,b,c,d) with |b−c|=|c−d|: the third-fold output is ||a−b|−|b−c||, so a hypothesized small toll permits only a short list of named prime endpoints. A residue covering can remove that list before the path bound is applied. This is a route from adjacency information to a concrete local wall toll, not a uniform guarantee that such tests exist at arbitrarily large depth or a proof of Gilbreath.

## Exact replays

The support routine matches brute force on 12,600 nonnegative six-screen fixtures; 4,811 of the supports are nonempty. A second replay matches the actual wall value 0 at 508, the orange-only upper bound 2, and the repaired upper bound 0.

```js
(()=>{
function compact(M,R) {
 // Each set is [least, greatest], and the endpoints differ by a multiple of M.
 const mod=x=>(x%M+M)%M;
 const S=R.map(([a,b])=>{const r=mod(a);if(b<a||mod(b)!==r||a<0)throw Error("bad interval");return [r,(a-r)/M,(b-r)/M]});
 const [A,B,C,P,Q,W]=S, cons=x=>[0,x], val=(f,j)=>f[0]*j+f[1],out=[];
 const plus=(x,y)=>[x[0]+y[0],x[1]+y[1]],times=(u,x)=>[u*x[0],u*x[1]];
 const limits=(X,s,k)=>s===1?[[-1,X[1]+k],[-1,X[2]+k]]:[[1,-X[2]+k],[1,-X[1]+k]];
 function push(lo,hi,s){out.push([W[0]+M*lo,W[0]+M*hi,M*Math.max(1,s)])}
 for(const s of [1,-1])for(const t of [1,-1])for(const u of [1,-1]){
  const b=s*(A[0]-B[0])-P[0],c=t*(C[0]-B[0])-Q[0],e=u*(P[0]-Q[0])-W[0];
  if(b%M||c%M||e%M)continue;
  const [a0,a1]=limits(A,s,b/M),[c0,c1]=limits(C,t,c/M);
  for(let bits=0;bits<64;bits++){
   let lo=B[1],hi=B[2];
   function ge(f,g){ // f >= g
    const a=f[0]-g[0],d=g[1]-f[1];if(a>0)lo=Math.max(lo,Math.ceil(d/a));
    else if(a<0)hi=Math.min(hi,Math.floor(d/a));else if(d>0)hi=lo-1;
   }
   function choose(k,mode,x,y){
    if(bits>>k&1)[x,y]=[y,x];
    if(mode)ge(x,y);else ge(y,x);
    return x;
   }
   let L=choose(0,1,a0,cons(P[1])),U=choose(1,0,a1,cons(P[2]));
   let V=choose(2,1,c0,cons(Q[1])),Y=choose(3,0,c1,cons(Q[2]));
   ge(U,L);ge(Y,V);
   let a=u===1?plus(L,times(-1,Y)):plus(V,times(-1,U));
   let z=u===1?plus(U,times(-1,V)):plus(Y,times(-1,L));
   a=choose(4,1,plus(a,cons(e/M)),cons(W[1]));z=choose(5,0,plus(z,cons(e/M)),cons(W[2]));ge(z,a);
   if(lo>hi)continue;
   if(lo===hi){push(val(a,lo),val(z,lo),1);continue}
   if(a[0]===z[0]&&a[1]===z[1]){const f=val(a,lo),g=val(a,hi);push(Math.min(f,g),Math.max(f,g),Math.abs(a[0]));continue}
   for(const j of [lo,hi])if(val(a,j)===val(z,j)){push(val(a,j),val(a,j),1);if(j===lo)lo++;else hi--}
   if(lo<=hi)push(Math.min(val(a,lo),val(a,hi)),Math.max(val(z,lo),val(z,hi)),1);
  }
 }
 return out;
}
const exp=(a,b,m)=>Array.from({length:1+(b-a)/m},(_,i)=>a+i*m);
let state=4562;const rand=()=>{state=(Math.imul(1664525,state)+1013904223)|0;return state>>>0};
let n=0,step2=0,nonempty=0;
for(const M of [1,2,3,4,7,8,13])for(let it=0;it<1800;it++){
 const c=[rand()%M,rand()%M,rand()%M], signs=[rand()%2?1:-1,rand()%2?1:-1,rand()%2?1:-1];
 const rem=x=>(x%M+M)%M;
 c.push(rem(signs[0]*(c[0]-c[1])),rem(signs[1]*(c[2]-c[1])));
 c.push(rem(signs[2]*(c[3]-c[4])));
 const R=c.map(r=>{let a=r+M*(rand()%4);return [a,a+M*(rand()%8)]}),Z=R.map(([a,b])=>exp(a,b,M));
 const v=new Set();for(const a of Z[0])for(const b of Z[1])for(const c of Z[2]){const p=Math.abs(a-b),q=Math.abs(c-b),w=Math.abs(p-q);if(Z[3].includes(p)&&Z[4].includes(q)&&Z[5].includes(w))v.add(w);}
 const co=compact(M,R),y=new Set(co.flatMap(z=>exp(...z)));
 if(y.size!==v.size||[...y].some(z=>!v.has(z)))throw Error([M,R,[...y],[...v]]);
 step2+=+co.some(([a,b,s])=>a<b&&s===2*M);
 nonempty+=+(y.size>0);n++;
}
if(n!==12600)throw Error(n);
const example=compact(2,[[0,0],[0,8],[10,10],[2,4],[6,8],[0,10]]);
if([...new Set(example.flatMap(x=>exp(...x)))].sort((a,b)=>a-b).join()!=="2,6")throw Error("stride-two example");
if(nonempty!==4811)throw Error(nonempty);
return {n,nonempty};
})();
```

```js
const n=512,M=5000,z=new Uint8Array(M),P=[];for(let j=2;j<M;j++)if(!z[j]){P.push(j);if(j*j<M)for(let i=j*j;i<M;i+=j)z[i]=1;}
const seed=P.slice(2,n+3).map((q,j)=>(q-P[j+1])/2),A=Int32Array.from(seed),U=Int32Array.from(seed),V=Int32Array.from(seed);
if(P[258]!==1637||z[1649]!==1||17*97!==1649||seed.slice(258,261).join()!=="3,2,1")throw Error("local");
function l(x){return (x&1)+2*(x>=2)}
let got=[];
for(let t=0;t<=508;t++){
 if(t===1&&A[257]<2)throw Error("orange was absent");
 if(t===508)got=[A[0],U[0],V[0]];
 for(let j=0;j+1<seed.length-t;j++){
  const a=A[j],b=A[j+1],ell=j?l(a):(a&1),m=l(b);
  U[j]=Math.max(U[j]-m,U[j+1]-ell);
  V[j]=Math.max(V[j]-Math.max(m,t===3&&j+1===257?4:0),V[j+1]-Math.max(ell,t===3&&j===257?4:0));
  A[j]=Math.abs(a-b);
 }
}
if(got.join()!=="0,2,0")throw Error(got);

```
