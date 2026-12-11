# One extra handle removes both odd-time windings

Let \(h\ge5\) be odd and \(w=2n\ge4\) even. Keep the checkerboard rotations outside the last time row fixed, as in [Hardy's unique optimum](https://github.com/eliottcassidy2000/math/blob/8f3205410b03711a692724e89d328bd1e2893440/05-knowledge/results/hardy_rule30_odd_time_unique_one_row_genus_20261211.md). The genus minimum is \(g_0=w(h+1)/4\), attained by one labelled repair with two oppositely winding faces.

For every nonempty subset \(S\) of the \(n\) adjacent even–odd pairs there is a distinct repair **of genus \(g_0+1\)**, changing exactly those \(2|S|\) sites. Every face has zero winding in both periodic coordinates. The nonsquare face lengths are \(4(\ell+1)\), one per circular gap of length \(\ell\) between consecutive selected pairs. Thus the second genus level has at least \(2^n-1\) labelled repairs. The minimum genus for zero-winding one-row repairs is \(g_0+1\); the smallest achievable maximum face length in this class is **eight**, even without a genus restriction. No claim is made for free changes to other rows.

## The paired reversal of winding tracks

Write \(E_j=2j,\ O_j=2j+1\), with \(j\bmod n\). Use these successor arrays (indexed by reversed incoming port), with row 1 exactly at chosen cells:
\[
\begin{array}{c|cc}
 &E_j&O_j\\\hline
0&(3,2,0,4,5,1)&(3,0,1,5,2,4)\\
1&(1,3,0,4,5,2)&(2,0,3,5,1,4).
\end{array}
\]
All four rotations are 6-cycles. Directly from Hardy's compressed table, the four long loops per cell and the single unit pair across \(O_j,E_{j+1}\) remain square. The doubled interface \(E_j,O_j\) contributes two squares in an unselected cell and one in a selected cell. The leftover segments make two tracks: the negative uses outgoing port 2 at even sites and travels left; the positive uses port 1 at odd sites and travels right. A negative arrival at a chosen cell is sent from even to odd via outgoing port 3 and enters the positive track. A positive arrival there is sent from odd to even via port 3 and enters the negative track.

Between two consecutive chosen cells the opposite tracks therefore close into one face, using \(\ell\) short segments in each direction and two unit crossings. Each segment has physical length two, so the length is \(4(\ell+1)\). The displacement in the lift is zero, even when a single chosen cell closes the two tracks after a complete turn each way. Each compressed segment returns to time zero in the lift; the unchanged exterior squares also have zero winding. For \(k>0\) chosen cells, \(k\) squares and the two original winding faces are replaced by \(k\) faces. Hence the genus rises by one, and Hardy's uniqueness proves that this is the least possible price.

In a horizontal cover of degree \(m\), every face of a nonempty pattern lifts to \(m\) copies. After filling faces this is an unbranched surface cover, of genus \(1+mg_0\). For the optimum with no chosen cells the two winding faces lift instead to one face each, with boundary degree \(m\), and give two branch points after filling. The genus is \(mg_0\). This links the construction to the [deck-phase calculation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_sheared_seam_twisted_deck_phases_20261211.md).

## The length-eight obstruction

Choose all cells to achieve maximum face length eight. For the lower bound suppose every face has length below eight, with zero winding; all segment lengths are even. A long segment must be a singleton, since adding a single nonloop cannot return to its starting place in the lift. Every short segment must be closed by two unit steps of the opposite sign: shorts alone have fixed parity and fixed sign, and one unit cannot return to the same parity.

A negative short from \(E_{j+1}\) to \(E_j\) must return across \(E_j,O_j\) and \(O_j,E_{j+1}\). A positive short from \(O_{j-1}\) to \(O_j\) must return across \(O_j,E_j\) and \(E_j,O_{j-1}\). The two leftover unit darts at each doubled interface must pair (no three-unit return can preserve parity). The two triangular faces use a forward port \(f\in\{1,3\}\) and a backward port \(b\in\{2,3\}\) on that interface. From Hardy's table, for \((f,b)=(1,2),(1,3),(3,2),(3,3)\), the endpoints with legal 6-cycle rotations are respectively neither, odd only, even only, and neither. Interfaces partition the sites, so there is no legal row with all lengths below eight.

## Exact replay

The code checks the complete face lengths and windings on 4,092 compressed rows, genus on 1,260 physical boards and the four local triangular cases.

```js
console.log((()=>{


const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1],dy=[1,1,1,-1,-1,-1],mod=(x,n)=>(x%n+n)%n;
function paths(t,d){
 let x=t,y=0,a=d,l=0;
 do{x+=dx[a];y+=dy[a];a=(a+3)%6;l++;if(y)a=R[mod(x,2)+2*mod(y-(y>0?1:0),2)][a];}while(y&&l<=4);
 if(y)throw Error("path");return [x-t,a,l];
}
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

const target=[[3,2,0,4,5,1],[3,0,1,5,2,4]];
function seam(T){
 let w=T.length,F=T.flatMap((r,i)=>r.map((_,j)=>{
  const [dx,a]=paths(i,j), x=mod(i+dx,w);return 6*x+T[x][a];
 }));
 let seen=new Uint8Array(F.length),c=0;
 for(let i=0;i<F.length;i++)if(!seen[i]){
  c++;let j=i;do{seen[j]=1;j=F[j];}while(j!==i);
 }
 return (7*w/2+2-c)/2;
}

const A=[[1,3,0,4,5,2],[2,0,3,5,1,4]];
function lengths(T){
 const w=T.length, seen=new Uint8Array(6*w), out=[];
 for(let x=0;x<w;x++)for(let d=0;d<6;d++){
  const id=6*x+d;
  if(seen[id])continue;
  let y=x,b=d,len=0;
  do{
   const j=6*mod(y,w)+b;
   if(seen[j])throw Error("collision");
   seen[j]=1;
   const [dx,a,l]=paths(y,b);y+=dx;len+=l;b=T[mod(y,w)][a];
  }while(6*mod(y,w)+b!==id);
  out.push([len,(y-x)/w]);
 }
 return out.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
}
let rows=0,boards=0;
for(let n=2;n<=11;n++)for(let m=0;m<1<<n;m++){
 const S=Array.from({length:n},(_,i)=>i).filter(x=>m>>x&1);
 const T=Array.from({length:n},(_,i)=>m>>i&1?A:target).flat();
 const k=S.length;
 const expected=Array.from({length:7*n-k},()=>[4,0]);
 if(k)S.forEach((t,i)=>expected.push([4*((S[i+1]??(S[0]+n))-t+1),0]));
 else expected.push([2*n,-1],[2*n,1]);
 expected.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 if(JSON.stringify(lengths(T))!==JSON.stringify(expected)||seam(T)!==+(k>0))throw Error("face length or winding");
 if(n<=7)for(let h=5;h<=13;h+=2){
  if(full(2*n,h,T)!==n*(h+1)/2+(k>0))throw Error("full board genus");
  boards++;
 }
 rows++;
}
function cyc(r){let i=0,n=0;do{i=r[i];n++;}while(i&&n<7);return n===6;}
let cases=0;
for(const f of [1,3])for(const b of [2,3]){
 const E=[null,f,0,2,5,null], O=[null,0,b,1,null,4];
 E[b===2?0:5]=4; E[b===2?5:0]=4-f;
 O[f===1?0:4]=5; O[f===1?4:0]=5-b;
 if(cyc(E)!==(f===3&&b===2)||cyc(O)!==(f===1&&b===3))throw Error("triangular case");
 cases++;
}
return {rows,boards,cases};
})());
```
