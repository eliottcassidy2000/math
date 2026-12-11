# The odd-time Rule 30 seam costs one handle to make all faces local

The [unique minimum-genus last-row patch](hardy_rule30_odd_time_unique_one_row_genus_20261211.md) has two opposite winding faces. [Cauchy's one-column tradeoff](https://github.com/eliottcassidy2000/math/blob/cb2cea6da5266cc5ee81ace731061d6269bfa177/05-knowledge/results/cauchy_rule30_one_column_all_even_genus_phase_defect_20261211.md) suggests asking for the exact cost of suppressing them, now on the odd-time row. The cost is precisely one handle. Unlike the unpatched column-holonomy alternatives, the minimum row patch retains one labelled phase on every lifted seam ring.

## The local two-site patch

On an even spatial width W≥4 and an odd time period h≥5, leave off-row rotations fixed. The unconstrained optimal row has
```
T_even = (3,2,0,4,5,1),  T_odd = (3,0,1,5,2,4).
```
Its unique labelled optimum has genus W(h+1)/4 and two winding faces of length W. Replace its successor arrays at adjacent even/odd sites 0,1 by
```
U_0 = (1,3,0,4,5,2),   U_1 = (2,0,3,5,1,4).
```
Both are 6-cycles. There are no winding faces left, the genus grows by one, and the only nonsquare face has length 2W+4. Since the labelled optimum had winding, integrality rules out a smaller cost.

Here is a direct splice proof using the compressed row table from the prior note. In the original face permutation the two squares on the double interface are ((0,1),(1,3)) and ((0,3),(1,2)), with sites and outgoing ports as pairs. After the change, one square becomes ((0,1),(1,2)). The other four interface dart occurrences are redistributed as follows: the exits (0,3) and (1,3) are now the connecting arcs in the single cycle formed from the two former short-only windings. (The original square pairs use the four occurrences (0,1),(0,3),(1,2),(1,3).) More explicitly, start at (0,2) and follow the even −2 short cycle all the way back to site 0; take outgoing (0,3) to site 1; follow the odd +2 short cycle back to site 1; take (1,3) back to site 0 and close. All of these segments have physical length two. The signed spatial displacement is −W+1+W−1=0 and the physical length is 2W+4. Every other face is untouched. Thus four faces become two exactly.

## Any sheared finite cover of the odd-time torus

Let the base periods be (w,0),(0,h) with w even ≥4 and h odd ≥5. Take a sublattice of index d and let r be the order of (w,0) in the deck quotient. The preimages of the marked time row consist of a=d/r independent seam rings, each of spatial length W=wr. The compressed paths always return to the *same lifted time coordinate*, so they cannot couple different rings even if the cover has a shear. All other faces remain fixed squares.

If at most B faces may have nonzero lifted displacement, for any integer B≥0, the exact minimum among repairs of just those rings is
```
1 + dw(h+1)/4 − min(d/r, floor(B/2)).
```
To see the bound, every ring that attains its unconstrained face optimum contributes two winding faces. Every other ring costs at least one handle. A ring can never have exactly one nonzero winding, since the total displacement of its compressed segments is zero. Choose as many optimal rings as the budget permits, and use the local splice on all the others. The unconstrained optimizer is unique on all rings and descends to the base because every deck translate preserves the even/odd spatial labels. The statement does not allow other rows to be repaired or claim an unrestricted genus.

## Replay

Traces all physical darts in 756 labelled cases with both twisted and untwisted covers, and checks the genus, winding count, and length 2W+4 of each local repaired face.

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

const T=[[3,2,0,4,5,1],[3,0,1,5,2,4]],U=[[1,3,0,4,5,2],[2,0,3,5,1,4]];
function trial(w,h,r,a,j,k){
 const W=w*r,H=h*a,s=w*j;
 const done=new Uint8Array(6*W*H),key=(x,y,d)=>{let v=mod(y,H);return 6*(mod(x-((y-v)/H)*s,W)+W*v)+d;};
 let f=0,z=0,p={};
 for(let x=0;x<W;x++)for(let y=0;y<H;y++)for(let d=0;d<6;d++){
  const first=key(x,y,d);if(done[first])continue;
  f++;let u=x,v=y,b=d,i=first,n=0;
  do{done[i]=1;n++;u+=dx[b];v+=dy[b];let q=mod(v,H),t=mod(u-((v-q)/H)*s,W);
   b=(q%h===h-1?(q/h|0)>=k&&t<2?U[t]:T[t%2]:R[t%2+2*(q%h%2)])[(b+3)%6];
   i=key(u,v,b);
  }while(i!==first);
  const winding=u!==x||v!==y; z+=+winding;p[n]=(p[n]||0)+1;
  if(winding&&n!==W)throw Error("wrong winding length");
  if(!winding&&n!==4&&n!==2*W+4)throw Error("wrong local length");
 }
 const g=1+W*H-f/2;
 if(g!==1+a*r*w*(h+1)/4-k||z!==2*k||(p[2*W+4]||0)!==a-k)throw Error(JSON.stringify({w,h,r,a,j,k,g,z,p}));
}
let checks=0;
for(let w of [4,6,8])for(let h of [5,7,9])for(let r=1;r<=3;r++)
for(let a=1;a<=4;a++)for(let j=0;j<r;j++)for(let k=0;k<=a;k++){trial(w,h,r,a,j,k);checks++;}
console.log({checks});
```
