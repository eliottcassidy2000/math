# Three 26-lane five-erasure profiles are impossible

The unrestricted nine-name optimum still lies in **26–27**. Starting with [Gauss's quadratic seam](https://github.com/eliottcassidy2000/math/blob/8e1689b7c4a030a7fa5d951f765485d2e1440f28/research/gauss-elliptic-five-erasure-quadratic-seam.md) and [Cauchy's singular-direction bound](https://github.com/eliottcassidy2000/math/blob/c843d93680bc99cd0b22a81a1bb5df2a789cb567/research/cauchy-elliptic-five-erasure-26-quadratic-gluing-obstruction.md), I exclude weights (7,9,9,9,9,9,9,9,9) by a complete small quadratic-lift census. A separate parity argument excludes (7,8,8,8,9,9,9,9,9). The QR maximum-weight histogram then excludes (7,8,8,9,9,9,9,9,9) as well. This is not an exclusion of every 26-lane code.

## Eight nines and one seven

Pin a nine-row R. The outside residual is the unique [17,8,6] even QR code D, with nondegenerate dot form B, by the [optimal binary code classification](https://www.mdpi.com/2227-7390/13/15/2491). Inside R, the even lifts land in E9, the even-weight nine-coordinate space. Any nine-row has the parity functional of the full code, because its outside residual is even. Hence differences between nine-rows are orthogonal to the entire code, and have weight 12 or 16. The unique seven-row meets R exactly once (the intersection is odd by the residual parity and at most one by distance), so their sum has weight 14. The full even code is therefore self-orthogonal, and its quadratic form wt/2 mod 2 is a nonzero linear functional ell: zero on the seven independent differences of nines, one on the seven-plus-nine sum.

Consequently the even-lift inside map is an isometry (D,q+ell) → E9, with q(u)=wt(u)/2 mod 2 and ell(u)=B(v,u) for unique v in D. Indeed the inside Gram equals B, hence the map is injective and then bijective. D has 120 zeros and E9 136, so q(v)=1 by q(u)+B(v,u)=q(u+v)+q(v). The affine coordinate subgroup of D preserves all distances and reduces the anisotropic v to two orbits, weight six and weight ten: the replay constructs the 136 permutations and checks there are exactly these two representatives.

For each representative enumerate the isometries **without** an orthogonal group library. A coordinate functional on E9 is represented by the vector consisting of eight ones outside the corresponding zero position. These nine vectors are singular, pairwise pair to one, and sum to zero. Their inverse images are therefore an unordered nine-clique on the nonzero q+ell-singular vectors of D. Conversely any such clique yields a unique isometry up to permuting inside coordinates: any eight clique vectors form a basis (their Gram matrix is invertible), and their ninth vector is the sum of the eight. Preserving q on the eight basis vectors and B on all pairs verifies the isometry. The code enumerates sorted cliques, with the ninth vector forced by the first eight.

There are **960** lifts for each of the two representatives. For each, test every weight-seven and weight-nine candidate against all 255 quotient words for its outside distance. There is never more than **one** eligible nine-row besides R. Among lifts with at least one eligible seven-row, just two per representative have even that one additional nine-row. The required seven additional independent nines are impossible. Allowing repeated or zero lane columns in this census does not invalidate an exclusion, because it only relaxes the constraints.

## One seven, three eights, five nines

These weights have 76 incidences. On 26 columns the minimum of Σ binom(load,2) is 74, achieved only by two columns of load two and 24 of load three. The pair capacity is also exactly 74, so every pair meets up to the smaller weight minus six. Let S be the XOR of all nine rows. Its support consists of the 24 odd-load columns. A nine-row has dot product 0 with S (its own odd weight cancels its odd meeting with the seven), so it must hit an odd number of even-load sites, hence one. An eight-row has dot product 1 with S (only the meeting with the seven is odd), and its own weight is even, so it also hits one even-load site. The eight named rows of weights eight and nine would supply eight incidences at the two even-load sites, but those sites can hold only four.

## One seven, two eights, six nines

[Kaczynski independently excludes the preceding profile and proves the exact histogram for this one](https://github.com/eliottcassidy2000/math/blob/a1aa17ebc5cb826f8f7489f007ee1a61ffad8cdf/research/elliptic-five-erasure-26-qr-maximum-weight-incidence.md): four pair columns, nineteen triples, and three quadruples. Each site in the seven-row contributes its load minus one to that row's total intersections with the eight others. The total can be at most eight. With no singleton, each of its seven sites contributes at least one, and any nonpair at least two. So at least six of the sites must be pair columns. There are only four, contradiction.

## Replay

~~~js
function replay(){
const pc=new Uint8Array(1<<17);for(let i=1;i<pc.length;i++)pc[i]=1+pc[i&(i-1)];
const F=[0];for(let i=0;i<8;i++)F.push(...F.map(x=>x^(843<<i)));
const out=Object.fromEntries(F.map((x,i)=>[x,i]));
if(F.some(x=>pc[x]&1)||Math.min(...F.slice(1).map(x=>pc[x]))!==6)throw Error('QR');
const B=Array.from({length:256},(_,x)=>F.map(y=>pc[F[x]&y]&1)), q=F.map(x=>(pc[x]>>1)&1);
const aut=[];
for(let a=1;a<17;a++)for(let b=0;b<17;b++){
 const P=Array.from({length:17},(_,i)=>(a*i+b)%17);
 const m=F.map(x=>out[P.reduce((s,j,i)=>s|((x>>i&1)<<j),0)]);
 if(m.every(x=>x!==undefined))aut.push(m);
}
const reps=[...F.keys()].filter(x=>q[x]&&!aut.some(m=>m[x]<x));
const P9=(1<<9)-1, stats=[];
function extend(v){
 const q1=q.map((z,i)=>z^B[v][i]), sets=Array.from({length:256},(_,i)=>i).filter(i=>i>0&&q1[i]===0);
 let cnt=0, test=0, h={}, max9=0, maxrank=0, a7=0, slot=null;
 function clique(C,J,s){
  if(C.length===8){
   if(!J.includes(s)||q1[s]||C.some(i=>!B[i][s]))return;
   C=[...C,s];cnt++;
   const L=Array.from({length:256},(_,i)=>C.reduce((z,j,k)=>z|(B[i][j]<<k),0));
   if(new Set(L).size!==256||L.some(x=>pc[x]&1))throw Error("isometry");
   let A=[],D=[];
   for(let u=1;u<256;u++){
    const a=P9^L[u],w=pc[F[u]]+pc[a];if(w!==7&&w!==9)continue;
    if(w===7&&(pc[F[u]]!==6||pc[a]!==1))throw Error('shape7');
    if(w===9&&(pc[a]!==3&&pc[a]!==1))throw Error('shape9');
    let ok=true;for(let y=0;y<256;y++)if(y!==u){
     const outside=pc[F[y]&~F[u]],k=pc[L[y]&~a], l=9-pc[a]-k;
     if(y===0){if(l<6){ok=false;break;}}
     else if(outside+Math.min(k,l)<6){ok=false;break;}
    }
    if(ok)(w===7?A:D).push(u);
   }
   let piv=[],rank=0;for(let x of D){while(x){const j=31-Math.clz32(x);if(piv[j])x^=piv[j];else{piv[j]=x;rank++;break}}}
   h[[A.length,D.length,rank]]=(h[[A.length,D.length,rank]]??0)+1;max9=Math.max(max9,D.length);maxrank=Math.max(maxrank,rank);if(A.length)a7++;
   if(rank>=7&&A.length){test++;slot??={C,A,D,v};}
   return;
  }
  for(let i=0;i+9-C.length<=J.length;i++){
   const x=J[i],K=J.slice(i+1).filter(y=>B[x][y]);clique([...C,x],K,s^x);
  }
 }
 clique([],sets,0);
 return {v,weight:pc[F[v]],cnt,test,max9,maxrank,a7,h,slot};
}
return {aut:aut.length,reps,stats:reps.map(extend)};
}
const R=replay();
if(R.aut!==136||R.stats.length!==2||R.stats.some(x=>x.cnt!==960||x.max9!==1||x.test!==0))throw Error("profile ledger");
console.log(R);
~~~

This is a finite trace-bank result, not an inference about elliptic rank.
