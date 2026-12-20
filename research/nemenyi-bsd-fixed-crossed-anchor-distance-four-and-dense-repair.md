# Exact fixed-anchor repair at distance four and above the rook degree

The [grounded cut criterion](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md) converts repair of a *retained* crossed-anchor triangle bank to adding a d-edge-connected graph on the hidden rook board and ground. Write r=k−d, s=m−d, N=rs>0, and Delta=r+s−2, the maximum number of distinct hidden neighbors available to a hidden sign. This gives two exact results.

1. **At distance four, every rectangle is solved.** If Delta≥4, the minimum number of extra reads is 2(N+1). If Delta<4, it is 4N−N Delta/2.
2. **At any d>Delta**, the minimum is dN−N Delta/2. The hidden rook graph is then too sparse to attain the degree bound in general, even with arbitrary grounding.

The newest case in (1) is a 2×s hidden board with odd s≥5, which a regular vertex-transitive rook product need not cover. The earlier [product method](https://github.com/eliottcassidy2000/math/blob/ce9f2f7a94123ad0e894c526e385b36627313e40/research/nemenyi-bsd-crossed-anchor-exact-higher-distance-rook-repair.md) handles the r,s≥3 torus and the 2×even-s case by using a cycle plus an antipodal matching in each row. For a single hidden row, the graph on it and ground is unrestricted (besides ground parallel edges), and the square of a cycle gives a 4-regular, 4-edge-connected choice when Delta≥4.

## Odd two-row board at d=4

Start with the prism consisting of two row cycles of odd length s≥5 and the vertical rungs. A cut splitting both rows crosses at least four cycle edges. A cut separating the two rows crosses s≥5 rungs. If only one row is split, orient the cut so the unsplit row is on the other side: besides at least two cycle edges, the cut crosses exactly as many rungs as there are vertices on the split-off side. Thus the only old cuts of size below four isolate a single old vertex.

In each row leave column 0 unmatched and pair columns j and j+h for 1≤j≤h=(s−1)/2. These are new rook chords because h≥2. Attach each of the two unmatched vertices to the common ground. For any cut separating old vertices, a previously isolated vertex now contributes another crossing: its matching edge, or at least one of the two ground links (whichever side ground lies on). Finally reroute any one prism edge through ground: remove ij and add i–ground–j. This cannot reduce any cut separating old vertices, and it raises the degree of ground to four, covering the last possible cut. The resulting edge count is 3s+(s−1)+2+1=4s+2. Every endpoint uses at most four ground incidences, so the available anchor leaves suffice even when ground edges are parallel. The construction attains the degree bound.

## Dense repair above the rook degree

Every hidden sign needs degree at least d. Sum the hidden degrees: a hidden-hidden edge covers two incidences, a ground edge only one, and at most N Delta/2 hidden-hidden edges exist. Hence at least dN−N Delta/2 reads are required. Use every rook edge and attach d−Delta parallel edges from each hidden vertex to ground, using distinct anchor leaves. A cut isolating j hidden signs from ground has size
`dj−2 e(S) >= max(j(d−Delta), j(d−j+1))`.
If j≤d the second expression is at least d; for j>d use the first because d>Delta. This proves the construction is sharp, even at the smallest boards. For instance, a hidden 2×3 board at distance four needs 15 extra reads, one above the all-vertex degree bound.

This extends the simultaneous [distance-three results](https://github.com/eliottcassidy2000/math/blob/67ec3a6d55fc7b117b6c77971ef1c93aa88062c3/research/weil-bsd-fixed-crossed-anchor-exact-distance-three.md). It should not be compared as a competing total with the lower [unrestricted all-distance query optimum](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md), which can change the base queries. The finite repair does not supply the arithmetic height step of the BSD manuscript.

```js
function repair(r,s,d=4){
 if(r>s)return repair(s,r,d);
 const N=r*s,g=N,E=[],at=(i,j)=>i*s+j,Delta=r+s-2;
 function ins(H){
  const m=Math.floor(d/2),T=H.slice(m);
  for(const [a,b] of H.slice(0,m))T.push([a,g],[b,g]);
  if(d%2)T.push([0,g]);return T;
 }
 if(d>Delta){
  for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(Math.floor(a/s)===Math.floor(b/s)||a%s===b%s)E.push([a,b]);
  for(let a=0;a<N;a++)for(let i=0;i<d-Delta;i++)E.push([a,g]);
  return E;
 }
 if(r===1){for(let a=0;a<=N;a++)for(let b=a+1;b<=N;b++)if(Math.min(b-a,N+1+a-b)<=2)E.push([a,b]);return E;}
 for(let i=0;i<r;i++)for(let j=0;j<s;j++)E.push([at(i,j),at(i,(j+1)%s)]);
 if(r>=3){for(let j=0;j<s;j++)for(let i=0;i<r;i++)E.push([at(i,j),at((i+1)%r,j)]);return ins(E);}
 for(let j=0;j<s;j++)E.push([j,s+j]);
 if(s%2===0){for(let i=0;i<2;i++)for(let j=0;j<s/2;j++)E.push([at(i,j),at(i,j+s/2)]);return ins(E);}
 const h=(s-1)/2;
 for(let i=0;i<2;i++){for(let j=1;j<=h;j++)E.push([at(i,j),at(i,j+h)]);E.push([at(i,0),g]);}
 // Existing vertical rung in column 0 is routed via ground.
 const z=E.findIndex(([a,b])=>a===0&&b===s);E.splice(z,1);E.push([0,g],[s,g]);return E;
}
const res=[];
for(let r=1;r<=4;r++)for(let s=r;s<=12&&r*s<=16;s++)for(const d of [4,r+s]){
 const N=r*s,E=repair(r,s,d);const expected=d>r+s-2?N*d-N*(r+s-2)/2:2*(N+1);
 if(E.length!==expected)throw Error(["count",r,s,d,E.length,expected]);
 let min=100;for(let u=1;u<(1<<N);u++){let q=0;for(const [a,b] of E)q+=((u>>a)^(u>>b))&1;min=Math.min(min,q);}
 if(min!==d)throw Error(["cut",r,s,d,min]);res.push([r,s,d,E.length]);
}
console.log(res);
```
