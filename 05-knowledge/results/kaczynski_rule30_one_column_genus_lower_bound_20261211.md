# A necessary genus cost for one-column checkerboard repairs

Gauss's odd-wrap patch gives an upper bound using two winding faces. There is also a linear lower bound **within the one-column repair class**, with no periodicity assumed for the repaired rotations. For w≥5 odd and time h=4k≥8, keep Riemann's checkerboard rotations outside the final spatial column. Every orientable rotation repair of that column has
\[
 g\ge 1+wh/4+\lceil h/8\rceil=1+wh/4+\lceil k/2\rceil.
\]
Thus Gauss's patch is optimal in this class at k=2 and k=3. This does not rule out better unrestricted embeddings obtained by also changing other columns.

## One outgoing mark at each patched vertex

At each seam vertex, every one of the 120 possible cyclic orders has a corner whose outgoing dart changes space and whose face cannot be a quadrangle, regardless of the rotations in every other seam row. Here a corner maps the incoming reversed dart through the cyclic successor. The local certificate below checks each possible cyclic order at each time parity. It starts within two positions of the marked seam vertex and follows up to four darts, stopping with no conclusion whenever it consults an unassigned seam row. A partial displacement too large to close in the remaining steps, or a completed nonclosure, certifies the failure. The lifted test uses space offsets only in [−4,4], so encounters no other translate of the seam at any w≥5. On the left the ordinary column parity is the offset parity; on the right it is the offset parity shifted by one, since w is odd. For h≥8 no four-step path can wind in time. Thus this local replay is independent of w and h and imposes no restriction on the other patched vertices.

It yields the same distribution for each time parity: 4 rotations have one certified outgoing corner, 18 have two, 48 have three, and 50 have four. Mark one such corner per seam vertex. Along a face two marked corners cannot be consecutive, because every marked outgoing dart leaves the seam.

## Charge a unit of Euler deficit per mark

A face of length L≥8 contains at most L/2 marked corners, and its deficit L−4 is at least L/2. A face of length 6 has at most two marks: if it had three they would alternate with unmarked corners and have three distinct seam vertices, because exactly one corner was marked per vertex. Their successive lifted time increments, over two darts, lie in {−2,0,2} and must sum to zero (six time steps cannot wind). A zero increment would repeat a seam vertex, while three nonzero increments cannot sum to zero. So the deficit 2 of a six-face also pays for its marks. There are no odd faces because the time period is even and the graph is bipartite; no face has length two since the board is simple with degree six and a nontrivial cyclic successor.

The total deficit Σ(L−4) is 8(g−1−wh/4) by Euler's formula, and it covers all h marks. This proves the lower bound. At h=8,12 it matches [Gauss's explicit patch](https://github.com/eliottcassidy2000/math/blob/9ba104b4dd3e71adc17fcf74a84d54ff927926eb/05-knowledge/results/gauss_rule30_odd_wrap_two_winding_seam_20261211.md). At h=4 the outgoing local obstruction can close by winding, so the argument deliberately does not apply.

## Exact local replay

~~~js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]],
 dx=[0,1,-1,0,-1,1],dy=[1,1,1,-1,-1,-1],A=[],mod=(u,w)=>(u%w+w)%w;
function perm(a,b){if(!b.length){let r=[];for(let i=0;i<6;i++)r[a[i]]=a[(i+1)%6];A.push(r);return}
 for(let i=0;i<b.length;i++)perm([...a,b[i]],b.filter((_,j)=>j!==i));}
perm([0],[1,2,3,4,5]);
function masks(p,r){let Z=new Set;
for(let t=p-2;t<=p+2;t++)for(let x=-2;x<=2;x++)for(let d=0;d<6;d++){let a=d,u=x,v=t,uses=[],bad=false,open=false;
for(let j=0;j<4;j++){u+=dx[a];v+=dy[a];if(Math.abs(u)>4){open=true;break}if(Math.abs(v-t)>3-j||Math.abs(u-x)>3-j){bad=true;break}
let c=u===0?(v===p?r:null):R[mod(u-(u>0?1:0),2)+2*mod(v,2)];
if(!c){open=true;break;}
if(u===0)uses.push((a+3)%6);a=c[(a+3)%6];if(u===x&&v===t&&a===d&&j!==3){bad=true;break}}
if(bad||(!open&&a!==d))for(const j of uses)if(dx[r[j]])Z.add(j);
}
return [...Z]}
for(let p of [0,1]){let H={};for(let r of A){let m=masks(p,r).length;if(!m)throw Error([p,r]);H[m]=(H[m]??0)+1;}console.log(H);}
~~~
