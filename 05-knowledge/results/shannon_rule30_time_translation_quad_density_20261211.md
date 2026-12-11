# One-step time symmetry limits Rule 30 faces differently

The one-step horizontal symmetry studied by [Lagrange](https://github.com/eliottcassidy2000/math/commit/60743e4a2869fc37d47306d6d8a8f45cae8ba727) and [Nemenyi](https://github.com/eliottcassidy2000/math/commit/ece003053683251471e83c5dab9853fa45770520) has the same genus cost whether it preserves or reverses orientation. For the **one-step time translation** on an m-by-n toroidal wiring graph (m,n>=6, N=mn), the quadrangle ceilings differ:

| Action of the time step on surface orientation | Upper bound for quadrangle count F4 | Consequent lower genus bound |
|---|---:|---:|
| Preserves | 4N/3 | ceil(1+5N/18) |
| Reverses (n even) | N | ceil(1+N/3) |

Both quadrangle ceilings are attained when m is divisible by three. This does not claim sharp genus in either class. In the preserving class a separate period-three construction attains genus 1+N/3 when 3 divides m.

## All finite short faces are local in space

A time-symmetric rotation is given by a cyclic order R_x at each column. In the preserving case use it at every t. In the reversing case use R_x at even t and its inverse at odd t. There are 120 cycles on the six dart labels 0,1,2,3,4,5 for steps (-1,1),(0,1),(1,1),(1,-1),(0,-1),(-1,-1).

Every quadrangle lifts closed, since both board periods are greater than four. It is simple, since a repeated vertex on a four-walk forces an immediate reversal in a simple graph, impossible at degree six. Its span in x is 1 or 2 (a single column has no cycle of length four that lifts closed). Mark the least time vertex in its leftmost column. There are exactly ten possible oriented words for span 1 and two for span 2, obtained by closing four steps, keeping all sites distinct, and imposing that anchor. Let A(i,j) count the span-1 words with rotations i,j, and B(i,j,k) count the span-2 words with rotations i,j,k. These counts sum over one anchor time in the preserving case and both parities in the reversing case. With p=1 or 2 respectively,

    F4 = (n/p) sum_x [A(R_x,R_(x+1)) + B(R_x,R_(x+1),R_(x+2))].

On pairs (i,j) view a consecutive triple as a transition to (j,k), scored by r=A(i,j)+A(j,k)+2B(i,j,k). The cyclic sum is exactly twice the sum in the display. For the preserving case the transition weights 3r-8 admit a potential on the 14,400 pair states: starting at zero, two longest-path relaxation passes suffice, with maximum potential 2; the third pass changes no entry. Thus telescoping gives mean r<=8/3 on **every** cyclic column array, not just arrays of small period. For the reversing case every triple directly has r<=4. The replay below checks both claims.

## Witnesses and genus

Use successor words 123450 / 203514 / 241530 periodically across columns in the preserving case, or 143052 / 203514 / 305214 as the even-time rotations in the reversing case. Plugging into A,B gives, respectively, four quadrangles per 3x1 cell and six per 3x2 cell. These are square-density witnesses, not required to optimize the other faces. For the preserving genus upper bound, 123450 / 205134 / 401532 gives three quadrangles and one hexagon per 3x1 cell, all with closed simple lifts.

There are 6N darts; no nonquadrangular face has length below six: odd faces of length at most five cannot wrap, and a two-face would require either parallel edges or a vertex of degree one. Hence F<=F4+(6N-4F4)/6=N+F4/3. Since g=1+N-F/2, the table follows.

## Exact replay (JavaScript)

~~~js
const D=[[-1,1],[0,1],[1,1],[1,-1],[0,-1],[-1,-1]], R=[];
function perm(p,a){
  if(!a.length){R.push([1,5].map(b=>p.map((_,i)=>p[(p.indexOf(i)+b)%6])));return;}
  for(const d of a)perm([...p,d],a.filter(x=>x!==d));
}
perm([0],[1,2,3,4,5]);
const Q=[[],[],[]];
for(let w=0;w<6**4;w++){
  let a=w,x=0,t=0,d=[],X=[],T=[];
  for(let l=0;l<4;l++){
    const k=a%6;a=(a-k)/6;d.push(k);X.push(x);T.push(t);
    x+=D[k][0];t+=D[k][1];
  }
  if(x||t||new Set(X.map((v,i)=>[v,T[i]].join())).size<4||
     X.some((v,i)=>v<0||v===0&&T[i]<0))continue;
  Q[Math.max(...X)].push([d,X,T]);
}
if(Q.map(a=>a.length).join()!=="0,10,2")throw Error("word census");
const Id=w=>R.findIndex(([a])=>a.join("")===w);
for(let s=0;s<2;s++){
  const count=(L,A)=>{
    let n=0;
    for(const [d,X,T] of L)for(let t=0;t<=s;t++)
      if(d.every((v,i)=>R[A[X[i]]][s*((T[i]+t)&1)][(d[(i+3)%4]+3)%6]===v))n++;
    return n;
  };
  const A=new Uint8Array(120**2), B=new Uint8Array(120**3);
  for(let i=0;i<120;i++)for(let j=0;j<120;j++){
    A[120*i+j]=count(Q[1],[i,j]);
    for(let k=0;k<120;k++)B[(120*i+j)*120+k]=count(Q[2],[i,j,k]);
  }
  let V=new Int16Array(120**2), changes=[];
  for(let pass=0;pass<(s?1:3);pass++){
    const U=V.slice();
    for(let ij=0;ij<120**2;ij++)for(let k=0;k<120;k++){
      const jk=(ij%120)*120+k;
      const r=A[ij]+A[jk]+2*B[120*ij+k];
      if(s){if(r>4)throw Error("reversing bound");}
      else U[jk]=Math.max(U[jk],V[ij]+3*r-8);
    }
    changes.push(U.reduce((z,v,i)=>z+(v!==V[i]),0));V=U;
  }
  if(!s&&changes.join()!=="52,4,0")throw Error("potential");
  const W=(s?["143052","203514","305214"]:["123450","203514","241530"]).map(Id);
  const squares=W.reduce((z,i,t)=>{const j=W[(t+1)%3],k=W[(t+2)%3];return z+A[120*i+j]+B[(120*i+j)*120+k];},0);
  if(squares!==(s?6:4))throw Error("witness");
}
const W=["123450","205134","401532"].map(Id), seen=new Set(), ls=[];
const key=(x,d)=>6*((x%3+3)%3)+d;
for(let x=0;x<3;x++)for(let d=0;d<6;d++){
  if(seen.has(key(x,d)))continue;
  let X=x,T=0,h=d,len=0;const vertices=new Set();
  do{
    if(seen.has(key(X,h))||vertices.has([X,T].join()))throw Error("face");
    seen.add(key(X,h));vertices.add([X,T].join());
    X+=D[h][0];T+=D[h][1];len++;h=R[W[(X%3+3)%3]][0][(h+3)%6];
  }while(key(X,h)!==key(x,d));
  if(X!==x||T!==0)throw Error("nonclosed lift");ls.push(len);
}
if(ls.sort((a,b)=>a-b).join()!=="4,4,4,6")throw Error(ls);
~~~
