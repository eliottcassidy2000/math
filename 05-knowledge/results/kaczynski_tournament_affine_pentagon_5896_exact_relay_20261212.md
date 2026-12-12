# Exactly 5,896 reads for the fixed affine pentagon architecture on 121 labels

Close the gap between [Euler's 88-relay lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797076892276899) and his [5,917-read construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797076967935159). Under [Gauss's transitive-order fiber and fixed 44-per-line charts](tournament_rooted_quartet_permutation_fiber_20261212.md), the optimum is exactly **5,808+88=5,896**. The relay groups are forty-four geometric triangles, each using just two probes. There is no additional anchored class.

## Geometry of the printed construction

Identify the nonroot labels with the points of the affine plane F_11^2. Use slopes 0,...,10, and 11 for vertical. A finite line is y=sx+t, and vertical intercept t means x=t. For each t mod 11 take these four triples of lines (notation (s,intercept)):

    ((0,t),(1,t),(2,t+1))
    ((3,t),(4,t),(5,t+1))
    ((6,t),(7,t),(8,t+1))
    ((9,t),(10,2t),(11,1−t)).

Arithmetic is modulo 11. These triples partition the 132 lines and each has three distinct corners. In the first three, the first two lines meet at (0,t), missed by the third. In the last, their meeting has x=−t, missed by the vertical line x=1−t. Pick any two sides of a spanning tree on the three lines. At their intersection, read the product of any incident comparison on each line. This is a permissible rooted signed quartet, and it ties their flips because the order promise already forces all comparison components on a line to have the same flip. Hence the 88 additional reads tie each triple internally.

## Why disconnected relay groups still suffice

A putative collision gives one binary flip per triangle group. Ignore the two constant assignments, which are the permitted global reversal. On a triangle of lines choose one interior point on each side, besides the three fixed corners. The six edges from corners to their incident interior points and the three edges of the corner triangle belong to that group. The other six pair edges lie on the three lines joining the interior points to each other and the three lines joining each interior point to the opposite corner. Record the **set** of triangle groups owning these six cross lines.

If all six cross lines have the opposite flip to the base triangle, the discordance graph or its complement contains an induced 3-sun. Its complement is a triangle with a leaf at each vertex; that graph cannot admit a transitive orientation. Indeed orient the core triangle in increasing order; the edge to the leaf at the middle vertex forces a forbidden length-two directed path whichever way it points. So neither such discordance graph nor its complement can arise from two orders. Only this necessary obstruction is used, not a black-box permutation-graph recognition algorithm.

The replay generates cross-group masks from the 9^3 choices per triple. Discarding supersets of other masks on the same triple leaves **244 masks of size two or three** (5 and 239). These alone certify that a nonconstant flip assignment always has a forbidden sun: assume the first group flips, by complement symmetry; for each mask the group's flip must agree with at least one element of the mask. Unit propagation applies in either sign; the exact Boolean tree closes in **709 visits, 355 conflict leaves**. With size-four masks allowed it closes in 137 visits. The input to the replay is only the slope/intercept formula above, not a sampled list of orders.

For the matching lower bound, collapse each fixed local line to its common flip. Any proper relay component with one line or two lines is inadmissible: its union of cliques is a permutation graph. For the intersecting two-line case put the common point first in one order and last in the other, keep the two private blocks in the same relative order, and reverse each block internally. Disjoint cliques are easier (reverse the blocks internally, no change between blocks). Thus every proper component needs at least three of the 132 lines, and at most 44 components are possible. Connecting inside them takes at least 132−44=88 added probes, also a lower bound when the relay is fully connected. This proves exactness **within the fixed architecture**, not an unrestricted lower bound for 121 labels.

## Even-dimensional amplification

View 121^k labels as an affine space over F_121. Each pair belongs to exactly one 121-point line, whose F_11 chart inherits the result above. Every discordance restriction to a 121-point line is a permutation graph, so all its flips agree. The incidence graph of these large lines is connected (join a point of either line to a point of the other). On a spanning tree, one probe at an intersection ties the two line flips. With B=binom(121^k,2)/7260 this uses at most **5897B−1** probes. This is a new upper bound for the order-promise reader, not for arbitrary tournaments.

## Odd-dimensional amplification with just 121 leftover directions

The same leading constant holds for **all** m=11^d, not just even d. For odd d>=3, split V=W⊕U over F_11 with dim U=3 and dim W=d−3 even. Regard W as a vector space over F_121. Its one-dimensional F_121 subspaces split its nonzero directions into disjoint two-dimensional F_11 subspaces P. For each P, identify it linearly with a two-dimensional subspace of U=F_(11^3), say by i_P. In P⊕U take all 11^3 two-dimensional graphs

    { (v, a i_P(v)) : v in P },   a in F_(11^3).

For each v!=0, multiplication by i_P(v) is invertible. Thus these graphs and those from the other P partition every vector with nonzero W coordinate into two-dimensional direction blocks. Add any one two-dimensional subspace in U. The only remaining projective directions are the 121 points of PG(2,11) outside that one line.

In each affine coset of a two-dimensional direction block use the 5,896-reader chart. For each of the 121 leftover directions use the 44-reader chart on each of its affine eleven-point lines. Every pair belongs to exactly one chart, and the intersection graph of all charts is connected: the unique chart containing the pair of a point from each of two charts connects them. One relay per spanning-tree edge ties the chart flips under the same order promise. Therefore, with N=binom(m,2), the number of probes is at most

    5897 · (N−605m)/7260 + 495m − 1.

Here the leftover line count is 121m/11=11m, each with 55 comparison pairs, and each costs at most 45 with its allocated relay. Together with the even-dimensional construction this gives a uniform leading coefficient 5897/7260 on all powers of 11, with only a linear loss in odd dimension. This is an upper bound for the order-promise problem; the fixed 121-label chart lower bound does not apply to all architectures in higher dimension.

## Exact replay

Each branch probes only finite Boolean feasibility, and removes a branch only by a violated six-point obstruction or by the explicit nonconstant constraint.

```js
console.log((()=>{

const q=11,n=121,m=132,pairs=Array.from({length:n},()=>new Uint16Array(n)),inv=[0];
for(let x=1;x<q;x++)for(let y=1;y<q;y++)if(x*y%q===1)inv[x]=y;
const mod=x=>((x%q)+q)%q, G=[];
for(let a=0;a<=q;a++)for(let b=0;b<q;b++)G.push(Array.from({length:q},(_,x)=>a===q?b+q*x:x+q*mod(a*x+b)));
for(let a=0;a<G.length;a++)for(let i=0;i<q;i++)for(let j=0;j<i;j++)pairs[G[a][i]][G[a][j]]=pairs[G[a][j]][G[a][i]]=a;
const owner=new Int8Array(m),groups=[];
for(let d=0;d<12;d+=3)for(let t=0;t<11;t++){
 let A=d<9?[d*q+t,(d+1)*q+t,(d+2)*q+mod(t+1)]:[d*q+t,(d+1)*q+mod(2*t),(d+2)*q+mod(1-t)];
 A.forEach(l=>owner[l]=groups.length);groups.push(A);
}
const bit=i=>1n<<BigInt(i),FULL=(1n<<BigInt(groups.length))-1n;
function witness(A,g){
 const [a,b,c]=A.map(i=>G[i]),xy=a.find(u=>b.includes(u)),yz=b.find(u=>c.includes(u)),zx=c.find(u=>a.includes(u));
 if([xy,yz,zx].some(i=>i===undefined)||new Set([xy,yz,zx]).size!==3)throw Error("not triangle");
 const B=new Map;
 for(const p of a)if(p!==xy&&p!==zx)for(const q of b)if(q!==xy&&q!==yz)for(const r of c)if(r!==yz&&r!==zx){
  const T=[[p,q],[q,r],[r,p],[p,yz],[q,zx],[r,xy]].map(([u,v])=>owner[pairs[u][v]]);
  if(T.includes(g))throw Error("diagonal on base group");
  const x=T.reduce((s,i)=>s|bit(i),0n);
  if(!B.has(x))B.set(x,[p,q,r]);
 }
 const arr=[...B.keys()],C=arr.filter(x=>!arr.some(y=>y!==x&&(x&y)===y));
 return C;
}
const W=groups.map(witness),H={};
for(const A of W)for(let x of A){let n=x.toString(2).replaceAll("0","").length;H[n]=(H[n]||0)+1;}

const cap=x=>x.toString(2).replaceAll("0","").length;
function solve(limit){
 const T=W.map(A=>A.filter(x=>cap(x)<=limit)),n=T.length;
 let cnt=0, leaf=0,cut=0, sol=[],vbest=[];
 const rank=Array(n).fill(0);
 T.forEach((A,i)=>A.forEach(x=>{
   rank[i]+=1<<(6-cap(x));for(let j=0;j<n;j++)if(x&bit(j))rank[j]+=1<<(6-cap(x));
 }));
 const order=Array.from({length:n},(_,i)=>i).sort((a,b)=>rank[b]-rank[a]),ord=order.map(bit);
 function rec(U,V){
  cnt++;if(cnt>2000000)throw Error("node limit: "+cnt);
  for(;;){
   let A=U,B=V;
   for(let i of order){
    const b=bit(i);
    if(U&b){
      for(let S of T[i])if(!(S&U)){
       let Z=S&~V;if(!Z){cut++;return null;}if(!(Z&(Z-1n)))A|=Z;
      }
    }else if(V&b){
      for(let S of T[i])if(!(S&V)){
       let Z=S&~U;if(!Z){cut++;return null;}if(!(Z&(Z-1n)))B|=Z;
      }
    }else{
      for(let S of T[i]){if((S&U)===S){A|=b;break;}if((S&V)===S){B|=b;break;}}
    }
   }
   if(A&B){cut++;return null;}
   if(!B){
    let x=FULL&~A;if(!x){cut++;return null;}if(!(x&(x-1n)))B|=x;
   }
   if(A===U&&B===V)break;
   U=A;V=B;
  }
  let k=ord.find(b=>!((U|V)&b));if(k===undefined){leaf++;return [U.toString(16),V.toString(16)];}
  return rec(U|k,V)||rec(U,V|k);
 }
 let out=rec(1n,0n);
 return {limit,cnt,leaf,cut,out,groups};
}
return [solve(3),solve(4)];


})().map(({groups,...x})=>x));
```
