# Erdős #19: every disjoint family of internally uniform loose cycles, at every order

In the linear-hypergraph formulation relevant to [Erdős problem 19](https://conjectures.io/problems/erdos19-erdos-19), suppose the edges of size at least three form vertex-disjoint loose cycles, and every cycle is uniform internally (different components may have different sizes). Then the hypergraph on \(n\) vertices has a proper \(n\)-edge-coloring, with arbitrary ordinary pairs, **for every ambient order \(n\)**. In particular the argument closes the last even-order, zero-slack uniform-component case left by [Hadamard's one-hole charts](https://github.com/eliottcassidy2000/math/commit/d21216b912010f4d5404d7eb388015591b6cec9d). It does not cover varying edge sizes within a cycle or arbitrary linear hypergraphs.

The existing integer charts cover every uniform cycle of length at least four ([uniform prefixes](https://github.com/eliottcassidy2000/math/commit/52f504285a3484263e1ab8d95cfbbacdc13058d1)), and every uniform loose triangle of edge size at least four ([even sizes](https://github.com/eliottcassidy2000/math/commit/8a20f27d69abbe958606c7d47ce5913fada5a743), [odd sizes at least five](https://github.com/eliottcassidy2000/math/commit/1ef4b02d7f9fce49788ae8ce43c02538c26fb7d8)). Only the six-vertex triple triangle lacks a no-slack integer chart. If there are at least two short triple triangles, partition their number into twos and threes and use [Hadamard's exact group charts](https://github.com/eliottcassidy2000/math/commit/7f28a7a5e484d97455d80554c2cf09782c38f117). A single short triple triangle can use a spare coordinate, or use the old mixed chart with a longer triple cycle. If it is alone on its six vertices use the circular chart. Otherwise some other component can donate a one-hole chart: even uniformities and odd lengths were previously covered. The missing donors are odd uniformity \(r\ge5\), even length. Here are donors for every such component.

## A four-cycle donor for every odd uniformity

On 0 through 16 except 1, start with the four five-edges in cyclic order
\[
 [0,2,3,4,6],\quad[2,7,8,9,14],\quad
 [9,10,11,12,13],\quad[4,5,10,15,16].
\]
Their centers are \(3,8,11,10\). Following [Fermat's gap inflation](https://github.com/eliottcassidy2000/math/commit/1ef4b02d7f9fce49788ae8ce43c02538c26fb7d8), insert \(h\) fresh sites before each of the eight gaps \(3,4,7,8,9,11,12,14\); gaps \((3,4),(8,9),(11,12),(7,14)\) belong only to the first, second, third and fourth edge respectively. The old labels move by \(h\) times their cumulative gap counts. On an old reflected pair the total count is \(2,8,12,10\) on the respective edges, including each center counted twice. On the pair of inserted intervals the sum of their opposite endpoint counts gives exactly those same values. Thus the reflected colors become
\[
 6+2h,\quad16+8h,\quad22+12h,\quad20+10h.
\]
Successive differences in absolute value are \(10+6h,6+4h,2+2h,14+8h\), positive and below \(17+8h\). The eight gaps add no intersections and never move labels 0 or 1. This gives a one-hole chart with the hole fixed at the second site, at every size \(r=5+2h\).

## Donors of the remaining even lengths

For \(k\ge6\) even and \(r\ge5\) odd, take the four-edge no-slack left prefix of the uniform odd-length construction, and at the right use Hadamard's reflected two-edge one-hole prefix with its sockets the first two positions. Connect both ends by equal step-two lanes of \((k-6)/2\) edges (identify the consecutive sockets directly at \(k=6\)). The right prefix has length \(2r\) and colors \(2r-4,2r\) relative to its own origin. The resulting length is \(k(r-1)+1\), with the hole penultimate at the right end; reversing makes it the second site. For \(r\ge11\) and no lanes, the two cross-prefix gaps are \(6r-10\) and \(4r\), below \(6r-5\). For \(r=5,7,9\) the direct gaps are respectively \((18,18),(32,28),(44,36)\), below the footprints \(25,37,49\). With lanes, the left gaps have the earlier bounds for four-edge prefixes, and the final lane-to-right gap is at most \(4r-4\); these are below the minimum footprint \(8r-7\).

Finally pair the short triple triangle's one-hole chart with the donor by reflecting one and overlapping the last/first two positions as in Hadamard's reciprocal filling. Each occupies the other's hole. The charts have disjoint occupied labels and retain their local colors; all remaining charts translate without slack. Adjacent color differences are smaller than the size of their local interval and hence nonzero modulo the ambient order. Ordinary pairs use endpoint sums, whose only possible conflict would be the reflected partner already in the large edge and forbidden by linearity.

[Hadamard's concurrent neighbor-credit chart](https://github.com/eliottcassidy2000/math/commit/f6038322f904691a08525f7b536967ec92657622) also closes the uniform family by directly packing the small short triangle without slack. The construction here gives the alternative using full reflection in every large edge, and specifically gives one-hole donors for the even-length odd-uniform components.

## Exact donor replay

```js
function proofDonor(r,k){
 const h=(r-5)/2,range=(a,b)=>Array.from({length:b-a+1},(_,i)=>i+a);
 if(k===4){const e=[[0,2,3,4,6],[2,7,8,9,14],[9,10,11,12,13],[4,5,10,15,16]],G=[[3,4],[8,9],[11,12],[7,14]],g=G.flat().sort((a,b)=>a-b);const f=x=>x+h*g.filter(v=>v<=x).length;
 return [4*(r-1)+1,1,e.map((X,i)=>[...X.map(f),...G[i].flatMap(u=>range(u+h*g.filter(v=>v<u).length,u+h*g.filter(v=>v<u).length+h-1))].sort((a,b)=>a-b))];}
 let L;
 if(r===5)L=[[3,5,9,13,15],[0,1,2,3,4],[0,6,7,8,14],[6,10,11,12,16]];
 else if(r===7)L=[[1,7,9,12,15,17,23],range(0,6),[6,8,10,14,18,20,22],[8,11,13,16,19,21,24]];
 else if(r===9)L=[[1,9,11,14,16,18,21,23,31],range(0,8),[8,10,12,13,19,25,26,28,30],[12,15,17,20,22,24,27,29,32]];
 else {
   const F=(T,c)=>[...T,c/2,...T.map(x=>c-x)].sort((a,b)=>a-b);
   L=[F([1,r,...range(r+2,(3*r-3)/2)],4*r-4),range(0,r-1),F([r-1,r+1,...range((3*r-1)/2,2*r-4)],5*r-7),F([2*r-6,2*r-3,...range(2*r-1,(5*r-9)/2)],6*r-10)];
 }
 const j=(k-6)/2,start=4*r-5,H=2*j*(r-1),foot=start+H+2*r;
 for(let e of [0,1])for(let i=0;i<j;i++)L.push(Array.from({length:r},(_,v)=>start+e+2*i*(r-1)+2*v));
 const RB=Array.from({length:r},(_,i)=>2*i);
 const RA=[...Array.from({length:r-1},(_,i)=>3+2*i),r+1];
 L.push(...[RA,RB].map(X=>X.map(v=>start+H+2*r-1-v).sort((a,b)=>a-b)));
 return [foot,foot-2,L];
}
function audit(r,k){const [L,h,A]=proofDonor(r,k);if(L!==k*(r-1)+1||A.length!==k)throw Error("length");const counts=Array(L).fill(0);const G=A.map(()=>[]);for(let i=0;i<A.length;i++){const e=A[i],c=e[0]+e.at(-1);if(e.length!==r||e.some(x=>!e.includes(c-x)))throw Error("reflection");for(let x of e)counts[x]++;for(let j=0;j<i;j++){const z=e.filter(x=>A[j].includes(x));if(!z.length)continue;if(z.length!==1||Math.abs(c-A[j][0]-A[j].at(-1))===0||Math.abs(c-A[j][0]-A[j].at(-1))>=L)throw Error("arc");G[i].push(j);G[j].push(i);}}
 if(counts.some((x,i)=>i===h?x!==0:x===0||x>2)||G.some(x=>x.length!==2))throw Error("coverage");const S=new Set([0]),q=[0];for(let i of q)for(let j of G[i])if(!S.has(j)){S.add(j);q.push(j);}if(S.size!==k)throw Error("connect");}
let count=0;for(let r=5;r<=43;r+=2)for(let k=4;k<=42;k+=2){audit(r,k);count++;}if(count!==400)throw Error('coverage count');
```
