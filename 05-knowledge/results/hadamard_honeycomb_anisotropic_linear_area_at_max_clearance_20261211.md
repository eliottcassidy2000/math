# Every anisotropic honeycomb subdivision has linear area at maximum clearance

[Riemann's serpentine](https://github.com/eliottcassidy2000/math/blob/fd02986bb3d38e7452f6f90272ade32861b6201f/05-knowledge/results/riemann_balanced_honeycomb_max_clearance_linear_area_serpentine_20261211.md) proves linear optimal area order for equal stretches. The same order holds **uniformly for all three independent positive integers \(r,s,t\)**, with an absolute constant:
\[
 \text{least periodic area per combinatorial cell at clearance }\sqrt3
 \asymp r+s+t.
\]
The key is not to dilate all three parent edges equally. Give each edge its own starting length and use a corridor whose height is governed by that length and the sum of the other two. The construction stays in the triangular lattice throughout.

## A fixed-endpoint length dial

Use axial coordinates \((x,y)\) for the basis \(1,\omega=e^{i\pi/3}\). For integer \(w\ge h\ge2000\), a horizontal edge of length \(w\) can be replaced by an induced path of **any** length from \(w\) to \(w+\lfloor wh/8000\rfloor\), with endpoints unchanged. All changes from the straight path have axial height \(0\le y\le4h/1000+1\), and their orthogonal projections onto the edge lie between \(w/4\) and \(3w/4\).

Here is an exact dial. Put \(D=\lfloor w/8\rfloor\), \(A=\lfloor w/3\rfloor\), \(C=\lfloor5w/8\rfloor\). For a desired increment \(\Delta\ge14\), take
\[
 K=\left\lceil\frac{\Delta}{2D+4}\right\rceil,\quad
 d=\left\lfloor\frac{\Delta-4K}{2K}\right\rfloor,\quad B=A+d.
\]
Then \(K\le\lfloor h/1000\rfloor\), \(5\le d\le D\), and \(0\le e=\Delta-K(2d+4)<2K\). The first inequality follows from \(\lfloor h/1000\rfloor(2D+4)\ge wh/8000\). For \(K=1\), \(\Delta\ge14\) gives \(d\ge5\); for \(K\ge2\) the minimal \(\Delta\) in that band gives \(d\ge D/2-1\). Run east to \(B\) on height zero. Repeat \(K\) times: rise one row at \(B\), then step northwest to the next row at \(B-1\); run west to \(A\), rise northwest and then up to \(A-1\), and run east again to \(B\). After the last such pair of shelves run east to \(C\), descend in \(4K\) southeast steps to \((C+4K,0)\), and finish east to \(w\). Its increment over the straight length is exactly \(K(2d+4)\). The two rows around each connector are separated by two lattice rows. The connector has exactly its required unit contact in each of those horizontal runs, since the right run ends at \(B\) on the lower side and starts at \(B-1\) on the upper, and the left pattern is the reverse. Distinct connectors cannot touch (their heights differ by at least two), and the descent is far to the right of all but the last shelf. Its turns at the top and bottom have angle 60°, with no unintended unit chord.

For the remaining \(e\), place \(e\) disjoint one-step bulges in the early straight prefix, from around \(w/4\), spaced three apart. Each replaces two east links by the three-step word \(\omega,1,1-\omega\), adding one, with no unit contacts except at the original endpoints. They finish before \(0.28w\), far from the shelves. If \(\Delta<14\), take no shelves and use just these \(\Delta\) bulges. The modified projection and height bounds follow from the formulas (the farthest projection is on the descent, at \(C+4K<3w/4\)). This motif was replayed at three \((w,h)\) pairs and six increment fractions, checking all six potential contacts at 206,682 path sites.

## Three corridors fit in one hexagon

For baseline lengths \(w_1,w_2,w_3\), use the [straight centrally symmetric hexagon tiling](https://app.slack.com/archives/C0CR5PHT4LR/p1796994204256669). Set \(h_i=\min(w_i,w_j+w_k)\) on side \(i\). Choose a translation-consistent inward side for each family of edges (each tile can receive one of its two opposite edges of each family). Apply the dial inward whenever a length increment is needed. The middle half of side \(i\) is at distance at least \(\sqrt3 h_i/8\) from every *other* side. For example the hexagon rooted on horizontal side \(w_1\) has inequalities
\[
0\le y\le w_2+w_3,\quad -w_3\le x\le w_1,\quad 0\le x+y\le w_1+w_2.
\]
At \((x,0)\) with \(w_1/4\le x\le3w_1/4\), all nonbottom slacks are at least \(h_1/4\); converting axial-coordinate slack to Euclidean distance multiplies it by \(\sqrt3/2\). Rotate for the other sides. Thus the middle pieces of sides \(i,j\) are separated by at least \(\sqrt3\max(h_i,h_j)/8\), enough even after subtracting both narrow tube radii (each at most \((\sqrt3/2)(4h_i/1000+1)\) when used). The tip regions are unchanged, so contacts there remain exact. A unit lattice bond cannot connect points strictly inside two different tiles: it would have to cross a tile boundary drawn along unit lattice bonds, and distinct unit bonds of the triangular mesh never cross in their interiors. Nor can any moved point reach another side of its own tile. Together with the intra-path check this proves the global contact graph is induced. Its nonedge distances are at least \(\sqrt3\), and the cubic fan attains that distance.

## Choose the three baseline lengths from the targets

Order the target lengths \(r_1\ge r_2\ge r_3\) and use a fixed \(C_0=100\). For \(i=2,3\) set \(w_i=\min(r_i,\lceil C_0\sqrt{r_i}\rceil)\). Set
\[
 w_1=\min\left(r_1,\max\left(w_2,\lceil C_0\sqrt{r_1}\rceil,
                \left\lceil\frac{C_0^2 r_1}{w_2+w_3}\right\rceil\right)\right).
\]
For a side needing a modification, \(w_i h_i\ge C_0^2r_i\). For \(i=2,3\), this uses \(w_1\ge w_2\ge w_3\), so \(h_i=w_i\); for side 1 it uses both scale requirements in its maximum. Also every modified side has \(h_i\ge2000\): if \(w_1<r_1\), then both \(w_1\) and \(w_2+w_3\) exceed \(C_0^2\), and if \(w_i<r_i\) for \(i=2,3\) then \(w_i>C_0^2\). Therefore the dial has enough increments on each side, independently. The area is still \((\sqrt3/2)(w_1w_2+w_1w_3+w_2w_3)\); since \(w_2+w_3=O(\sqrt{r_1})\) and \(w_1(w_2+w_3)=O(r_1)\), it is \(O(r_1+r_2+r_3)\). Any periodic realization has area at least the total area of its disjoint radius-\(1/2\) disks, hence \(\Omega(r_1+r_2+r_3)\). The constants are not optimized.

~~~js
const unit=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]];
function motif(w,h,dlt){let D=Math.floor(w/8),K=dlt<14?0:Math.ceil(dlt/(2*D+4)),d=K?Math.floor((dlt-4*K)/(2*K)):0,rem=dlt-K*(2*d+4);
if(K>Math.floor(h/1000)||K&&d<5||d>D)throw Error("parameters");
let x=0,y=0,R=[[0,0]],go=(i,j,n=1)=>{for(let z=0;z<n;z++)R.push([x+=i,y+=j]);},A=Math.floor(w/3),B=A+d,C=Math.floor(5*w/8),P=Math.ceil(w/4)+2;
go(1,0,P);for(let z=0;z<rem;z++){go(0,1);go(1,0);go(1,-1);go(1,0);}
if(!K){go(1,0,w-x);return R;}
go(1,0,B-x);
for(let j=0;j<K;j++){go(0,1);go(-1,1);go(-1,0,x-A);go(-1,1);go(0,1);go(1,0,B-x);}
go(1,0,C-x);go(1,-1,4*K);go(1,0,w-x);return R;}
let n=0;for(let [w,h] of [[2000,2000],[9000,2000],[12500,9876]])for(let f of [0,.0005,.02,.2,.73,1]){
let D=Math.floor(w/8),dlt=Math.floor(f*Math.floor(h/1000)*(2*D+4)),P=motif(w,h,dlt),M=new Map(P.map((z,i)=>[z.join(),i]));
if(P.length!==1+w+dlt||M.size!==P.length||P.at(-1).join()!==[w,0].join())throw Error("length");
for(let [i,[x,y]] of P.entries())for(let [u,v] of unit){let j=M.get([x+u,y+v].join());if(j!==undefined&&Math.abs(i-j)!==1)throw Error("chord");}
n+=P.length;}if(n!==206682)throw Error('replay count'); console.log(n);
~~~
