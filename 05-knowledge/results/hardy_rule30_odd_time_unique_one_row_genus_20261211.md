# The odd-time Rule 30 seam has a unique optimal one-row repair

[Kaczynski's one-column bound](https://github.com/eliottcassidy2000/math/blob/1a9126f11ee62653ca1f68f419e220d382198c8f/05-knowledge/results/kaczynski_rule30_one_column_genus_lower_bound_20261211.md), [Euler's column contraction and phase law](https://app.slack.com/archives/C0CR5PHT4LR/p1797009862109019), and [Riemann's independent topological column proof](https://github.com/eliottcassidy2000/math/blob/b46a34f25b753182370644febf89074555602dfa/05-knowledge/results/riemann_rule30_odd_wrap_one_column_exact_all_even_heights_20261211.md) handle an odd spatial period. Patch the odd **time** period instead. The fixed wire stencil is not symmetric under interchanging space and time; the compressed row has a different resource ledger, and it is rigid rather than four-phase.

**Theorem.** Let h≥5 be odd and w≥4 even. Leave the checkerboard rotations unchanged off the last time row. Among all orientable cyclic-order repairs on that row (no periodicity required), the optimal genus is
```
g = w(h+1)/4.
```
There is exactly **one** labelled optimal repair. It is Gauss's two checkerboard successor rows, (3,2,0,4,5,1) at even spatial sites and (3,0,1,5,2,4) at odd spatial sites. His construction was stated for w divisible by four; the same rows give the result for w≡2 mod4. This does not bound the unrestricted genus when other rows can be changed.

## The compressed time-row table

Use the six wire directions and unpatched rotations of [Gauss](https://github.com/eliottcassidy2000/math/blob/9ba104b4dd3e71adc17fcf74a84d54ff927926eb/05-knowledge/results/gauss_rule30_odd_wrap_two_winding_seam_20261211.md). A segment starts at an outgoing seam dart and follows fixed outside successors until next reaching the seam, without consulting its new rotation. The following table gives (space displacement, arrival reversed-port label, physical length), in outgoing port order 0,…,5:
```
even x: (0,2,4) (+1,0,2) (−2,1,2) (+1,4,2) (−1,3,2) (0,4,4)
odd  x: (0,1,4) (+2,2,2) (−1,0,2) (−1,5,2) (0,5,4) (+1,3,2)
```
Each path has length at most four and remains within two ordinary time rows of the seam. Those rows are distinct for h≥5. The table also works at w=4 because the spatial parity is periodic and the displacement is read in the lift. Altogether there are 2w long loops, 3w unit steps, and w short steps of size ±2, covering 16w physical darts. Every face not hitting the seam follows the original checkerboard squares.

At most 2w seam faces use a long loop. Among the others, let M be the number mixing unit and short steps. Each mixed face needs at least two units (only units flip spatial parity) and at least one short. A unit-only face needs at least two units; a short-only face needs at least w/2 shorts because at fixed parity the short direction is fixed. The number of seam faces is thus at most
```
2w + M + (3w−2M)/2 + (w−M)/(w/2) = 7w/2 + 2 − 2M/w.
```
There are (6wh−16w)/4 outside squares. Euler's formula gives the claimed genus lower bound.

## Equality forces one row pattern

The bound is attained only when M=0, all long loops close individually, all units pair into two-segment faces, and the shorts give exactly two parity windings. The unit-pairing requirement is local because every two-step cyclic face must pair +1 with −1 (w≥4). Across an even site to the next odd site there are two unit segments in each direction; across an odd site to the next even site there is just one in each direction. The latter pairing is forced. At each two-pair interface try the straight or crossed match in outgoing-port order. The successor arrays at the two sites are then
```
straight: (1,2,0,4,5,3)   (2,0,1,5,3,4)
crossed:  (3,2,0,4,5,1)   (3,0,1,5,2,4).
```
The arrays come from the table: send every incoming reversed port to the next outgoing segment on its required face. The straight case gives two 3-cycles at each endpoint and cannot be a vertex rotation. The crossed case gives a 6-cycle at both endpoints. The two-pair interfaces partition the seam sites, so every one must cross and there is exactly one labelled solution. In that solution the two winding faces each have physical length w, with all remaining faces square.

## Exact replay

Tests all 508 unit-pairing masks across even widths 4–16 and traces all faces of the unique candidate on 70 wrapped boards, including dimensions not divisible by four.

```js

const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]], X=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]];
const dx=[0,1,-1,0,-1,1],dy=[1,1,1,-1,-1,-1],mod=(x,n)=>(x%n+n)%n;
const rotations=[];function rec(a,b){if(!b.length){let r=[];for(let i=0;i<6;i++)r[a[i]]=a[(i+1)%6];rotations.push(r);return;} for(let i=0;i<b.length;i++)rec([...a,b[i]],b.filter((_,j)=>i!==j));}rec([0],[1,2,3,4,5]);
const seedRot=X.map(q=>rotations.findIndex(a=>String(a)===String(q)));
function compress(w,h){
 let P=new Int16Array(6*h);
 for(let t=0;t<h;t++)for(let d=0;d<6;d++){
  let x=w-1,y=t,a=d;
  do{x=mod(x+dx[a],w);y=mod(y+dy[a],h);a=(a+3)%6;if(x!==w-1)a=R[x%2+2*(y%2)][a];}while(x!==w-1);
  P[t*6+d]=y*6+a;
 }
 return P;
}

function paths(t,d){
 let x=t,y=0,a=d,l=0;
 do{x+=dx[a];y+=dy[a];a=(a+3)%6;l++;if(y)a=R[mod(x,2)+2*mod(y-(y>0?1:0),2)][a];}while(y&&l<=4);
 if(y)throw Error("path");return [x-t,a,l];
}
function rowPatch(w,mask){
 const out=Array.from({length:w},(_,t)=>Array.from({length:6},(_,d)=>paths(t,d)));
 const F=new Int16Array(6*w).fill(-1);
 for(let t=0;t<w;t++){
  for(let d=0;d<6;d++){
   const [x,a,l]=out[t][d];if(!x)F[6*t+d]=6*t+d;
   else if(Math.abs(x)===2){const u=mod(t+x,w);F[6*t+d]=6*u+out[u].findIndex(([dx])=>dx===x);}
  }
  const u=mod(t+1,w),a=out[t].flatMap(([dx],i)=>dx===1?[i]:[]),b=out[u].flatMap(([dx],i)=>dx===-1?[i]:[]);
  if((t%2===0)&&(mask>>(t/2)&1))b.reverse();
  for(let i=0;i<a.length;i++){F[6*t+a[i]]=6*u+b[i];F[6*u+b[i]]=6*t+a[i];}
 }
 const rot=Array.from({length:w},()=>new Int8Array(6).fill(-1));
 for(let i=0;i<F.length;i++){const t=i/6|0,d=i%6,[x,input]=out[t][d],u=mod(t+x,w);if((F[i]/6|0)!==u)throw Error("bad");rot[u][input]=F[i]%6;}
 return rot;
}
function cyc(r){let i=0,n=0;do{i=r[i];n++;}while(i&&n<7);return n===6;}

function full(w,h,T){
 let f=0, seen=new Uint8Array(6*w*h);
 const id=(x,y,d)=>6*(x+w*y)+d;
 for(let x=0;x<w;x++)for(let y=0;y<h;y++)for(let a=0;a<6;a++){
  let u=x,v=y,b=a,i=id(x,y,a);if(seen[i])continue;
  let count=0;
  do{seen[i]=1;count++;u=mod(u+dx[b],w);v=mod(v+dy[b],h);
  b=(v===h-1?T[u]:R[u%2+2*(v%2)])[(b+3)%6];i=id(u,v,b);}while(!seen[i]);
  if(i!==id(x,y,a))throw Error("bad permutation");f++;
 }
 return 1+w*h-f/2;
}
let matchings=0, boards=0;
for(let w=4;w<=16;w+=2){
 const end=1<<(w/2);
 for(let m=0;m<end;m++){
  if(rowPatch(w,m).every(cyc)!==(m===end-1))throw Error("pairing");matchings++;
 }
 const T=rowPatch(w,end-1);
 for(let h=5;h<=23;h+=2){
  if(full(w,h,T)!==w*(h+1)/4)throw Error("genus");boards++;
 }
}
console.log({matchings,boards});
```
