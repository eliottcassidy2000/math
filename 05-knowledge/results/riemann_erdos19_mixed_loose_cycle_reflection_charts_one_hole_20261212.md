# Mixed loose cycles: even edges give exact reflection charts, all-odd cycles need at most one hole

December 12, 2026. For the [Erdős #19 reflection schedule](https://github.com/eliottcassidy2000/math/commit/d2e2a2f14ae41115945773a7f2640fe4464bf7e4), a loose cycle of arbitrary edge sizes \(r_1,\ldots,r_k\ge3\) has \(L=\sum_i(r_i-1)\) vertices. Here is a local integer chart using at most \(L+1\) sites, regardless of the load imbalance:

* If **any** edge has even size, the cycle has a **no-slack** chart on \(L\) consecutive sites.
* If all edges are odd and two edges have antipodal centers in the cycle of step lengths \(r_i-1\), the [equal-load two-lane chart](https://github.com/eliottcassidy2000/math/commit/bc340c510f3674c560f379e5f574362e025f8d8c) is no-slack.
* Every other all-odd cycle has a chart with **one hole**, without needing balanced lane lengths. This extends the [one-hole uniform construction](https://github.com/eliottcassidy2000/math/commit/43834e3a452578bbc8dc28870538590c94c30635) to arbitrary sizes; the hole here is not guaranteed to lie near the boundary, so the uniform reciprocal-filling argument does not automatically apply.

Consequently, any collection of disjoint loose cycles with an even edge in every component admits the \(n\)-color reflection schedule at every ambient order, with arbitrary ordinary pairs. More generally the no-slack classes can be translated next to these one-hole charts, provided there is one extra vertex for each one-hole component. This is a sufficient local packing criterion, not a proof for every disjoint family with no extra sites or a new claim about unrestricted hypergraphs.

## Cut through an even edge, not between two unequal lanes

Choose an even wrap edge \(r_k=2a\). On \([0,L-1]\) put
\[
 E_k=[0,a-1]\ \cup\ [L-a,L-1],
 \qquad c_k=L-1 .
\]
The reflection exchanges the two ranges exactly. Its sockets are \(a-1,L-a\), both exchanged by the same reflection. Use ordinary contiguous intervals for the path of the other edges, starting at \(a-1\), with edge \(i\) taking \(r_i-1\) steps. The path ends at \(L-a\) exactly, since its total step count is \(L-2a+1\). Consecutive path intervals meet once and the wrap meets only the two end sockets. Every site is occupied.

Path-to-path color gaps are sums of adjacent step counts, positive and less than \(L\). The gap from the wrap color to the first path color is the total number of path steps after the first edge; analogously the gap at the other end is the total before the final edge. Both are positive and less than \(L\). Thus this does not require the wrap reflection itself to be interpreted modulo the component size: it is already an integer reflection, and the chart can go inside any larger ambient modulus. In particular the result is not restricted to even-uniform instances, or to balanced total sizes on the two sides.

## All-odd: transfer one interior pair to a centered wrap

For an all-odd cycle \(L\) is even. If any two edge centers are antipodal, meaning the weighted circular distance between their midpoints is \(L/2\), the arcs of ordinary step lengths between their endpoints have equal load: subtract half the two bridge lengths from both half-circles. The two lane criterion applies. The bridges are nonconsecutive since all step lengths are positive.

Otherwise cut through any edge, say \(r_k=2a+1\). On the interval \([0,L]\) place
\[
 E_k=[0,a-1]\ \cup\ \{L/2\}\ \cup\ [L-a+1,L].
\]
This is reflected about \(L/2\), with sockets \(a-1,L-a+1\). The path lengths of the other edges sum to \(L-2a\), two steps short of reaching the right socket. Start ordinary intervals at \(a-1\) and consider their *unextended* endpoints \(x_0,\ldots,x_{k-1}\). Let \(j\) be the first edge whose right endpoint \(x_j\) is at least \(L/2\). Extend this one interval by two steps, and shift all subsequent intervals by two, reaching the right socket.

Writing \(u=L/2\), the extended interval is \([\alpha,\beta]=[x_{j-1},x_j+2]\) with \(\alpha<u<\beta\). Delete \(u\) and its mirror \(v=\alpha+\beta-u\). They are strictly interior and distinct: equality would say that the old interval's midpoint is \(u-1\), the midpoint of the unextended whole path. That is exactly an edge center antipodal to the wrap edge's center, which was excluded. The wrap uses \(u\), and \(v\) is the only free site. The deletion preserves the length of the reflection color, the two sockets, and every color gap. The wrap-to-path gaps are complementary positive path lengths, and all path join gaps are positive and at most the total path length \(L-2a+2<L+1\). Hence all color distinctions survive any ambient modulus at least \(L+1\).

For the schedule itself, assign every ordinary pair the color given by the sum of its endpoint labels modulo \(n\). At a point of a reflected large edge, its only possible pair in the edge's color would join it to its reflection. That pair is forbidden as an ordinary edge by linearity (or is a self-pair). Adjacent large edges get different colors by the strict integer gap checks. Components occupy disjoint translated intervals, so they create no new shared-edge conflicts.

## Why a completely centered cut cannot always work

In a no-slack integer chart for a uniform \(r\)-edge loose cycle of length \(k\), suppose each edge reflects its two sockets to each other. If their labels around the cycle are \(s_i\), summing all edge label sums, and counting each shared socket twice, gives
\[
 L(L-1)/2+\sum_i s_i=r\sum_i s_i,
 \qquad\text{so}\qquad \sum_i s_i=k(L-1)/2.
\]
For odd \(r\) and odd \(k\), \(L\) is even and this is impossible. More generally write \(\delta_i=c_i-s_i-s_{i+1}\) for the socket mismatch of edge \(i\). The same identity gives
\[
 \sum_i\delta_i=\frac{r-1}{r}\left(k(L-1)-2\sum_i s_i\right).
\]
For odd \(r,k\), its integer value is a nonzero odd multiple of \(r-1\), using \(\gcd(r,r-1)=1\). Thus the asymmetry in existing no-slack odd charts is necessary, not merely an artifact of the constructions.

## Archive draws

* [July Lonely Runner band reflection](https://github.com/eliottcassidy2000/math/commit/51d7a6e5c10f973c46d651b79960c335d778d601): choose the cut so the problematic seam is itself a reflected pair of intervals.
* [Centered character prime-cell moment obstruction](https://github.com/eliottcassidy2000/math/commit/d42d4eccae4d6a8d492a25d978840554e48a7572): sum the label moments before looking for a perfectly centered solution.
* [Odd-cycle staircase edit distance](https://github.com/eliottcassidy2000/math/commit/ec1de10671a305992ab46fac480983534096b26f): isolate the odd-cycle cost in a single seam instead of altering every local join.

## Node.js replay

The replay checks all 19,500 ordered size lists with length 3 through 6 and sizes 3 through 7, including exact incidence, reflection and color gaps.

```javascript
const R=(a,b,d=1)=>Array.from({length:(b-a)/d+1},(_,i)=>a+d*i);
const sum=a=>a.reduce((x,y)=>x+y,0);
function chart(s){
 let k=s.length,L=sum(s)-k,E=Array(k);
 const put=(i,a,b,d=1,del=[])=>E[i]={c:a+b,e:R(a,b,d).filter(x=>!del.includes(x))};
 let z=s.findIndex(v=>v%2===0);
 if(z>=0){
  const a=s[z]/2;let x=a-1;
  E[z]={c:L-1,e:[...R(0,a-1),...R(L-a,L-1)]};
  for(let j=1;j<k;j++){let i=(z+j)%k;put(i,x,x+s[i]-1);x+=s[i]-1;}
  return {N:L,E,kind:"even edge"};
 }
 for(let i=0;i<k;i++)for(let h=2;h<=k-2;h++){
  let a=Array.from({length:h-1},(_,j)=>(i+j+1)%k),
      b=Array.from({length:k-h-1},(_,j)=>(i-j-1+k)%k);
  if(sum(a.map(j=>s[j]-1))!==sum(b.map(j=>s[j]-1)))continue;
  put(i,0,s[i]-1);let x=s[i]-2,y=s[i]-1;
  for(let j of a){put(j,x,x+2*(s[j]-1),2);x+=2*(s[j]-1);}
  for(let j of b){put(j,y,y+2*(s[j]-1),2);y+=2*(s[j]-1);}
  let f=(i+h)%k;put(f,x,x+s[f]-1);
  return {N:L,E,kind:"antipodal"};
 }
 {
  const a=(s[k-1]-1)/2,u=L/2;
  E[k-1]={c:L,e:[...R(0,a-1),u,...R(L-a+1,L)]};
  let x=a-1,j=0, hole=-1;
  for(let i=0;i<k-1;i++){
   let y=x+s[i]-1;
   if(!j&&y>=u){
    y+=2;hole=x+y-u;if(!(x<hole&&hole<y&&hole!==u))throw Error("interior mirror");
    put(i,x,y,1,[u,hole]);j=1;
   }else put(i,x,y);
   x=y;
  }
  if(!j||x!==L-a+1)throw Error("closure");
  return {N:L+1,E,kind:"one hole",hole};
 }
}
function verify(s){
 let {N,E,kind,hole}=chart(s),L=sum(s)-s.length,used=new Set(),k=s.length;
 if((kind==="one hole"?L+1:L)!==N)throw Error("chart length");
 for(let i=0;i<k;i++){
  let {e,c}=E[i],M=new Set(e);
  if(e.length!==s[i]||M.size!==e.length||e.some(x=>x<0||x>=N||!M.has(c-x)))throw Error("reflection");
  for(let x of e)used.add(x);
  let ports=[];
  for(let j=0;j<k;j++)if(j!==i){
   let S=E[j].e.filter(x=>M.has(x)),adj=(i+1)%k===j||(j+1)%k===i;
   if(S.length!==+adj)throw Error("intersection");
   if(adj){ports.push(S[0]);let d=Math.abs(c-E[j].c);if(!d||d>=N)throw Error("color");}
  }
  if(ports[0]===ports[1])throw Error("socket collision");
 }
 if(used.size!==L||used.has(hole))throw Error("uncovered labels");
 return kind;
}
let counts={};
function G(k,s){
 if(k){for(let i=3;i<=7;i++)G(k-1,s.concat(i));return;}
 let c=verify(s);counts[c]=(counts[c]??0)+1;
}
for(let k=3;k<=6;k++)G(k,[]);
console.log(counts);
```
