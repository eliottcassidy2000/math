# Thick cap-two fibres: exact near-saturation law from missing pairs

**Local result for [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean).** Let $F(a,b,c)$ be the maximum edge count in a tripartite graph with class sizes $1\le a\le b\le c$, each edge lying in one or two triangles. By the [unique-page fibre factorization](https://github.com/eliottcassidy2000/math/commit/7ac3115b6c85b0f09737ebe43566a362321d5c81), these local maxima are exact and can be combined at fixed fibre sizes on a one-page host. The new rule covers every small shore $a\le4$ throughout $c\ge ab$ and locates exactly where a complete smaller-shore board first loses on the thick side.

Assume $b\ge2$ and $c\ge ab$. Write $t=2ab-c$. A complete $A$–$B$ board gives
```
F_complete = min(5ab, 3ab+c).
```
It is globally optimal if $a\le4$, or if $t\le25$ for any $a$. For $a\ge5$ and $25<t\le a(a+1)$ (still $c\ge ab$), put $d=\lfloor(\sqrt{1+4t}-1)/2\rfloor$. Then the **exact optimum** is
```
F(a,b,c) = 5ab − min(t, 5(d+1), 5d + t − d(d+1)).
```
The bound is not asserted below this thick near-saturation range. In particular $F(5,6,34)=125$, whereas a complete board reaches only 124. The remaining one-size exception excluded by $b\ge2$ is $F(1,1,1)=3$ and $F(1,1,c)=5$ for $c\ge2$.

## Upper bound: each disconnected pair needs two holes

Let $m=ab-r$ be the count of old $A$–$B$ board edges, with $r$ holes. Let $T$ be the number of triangles, so $T\le2m$. For a tip $v\in C$, its link on $A\cup B$ has no isolated active vertices. Its number of spokes is at most its link-edge count plus the number $s_v$ of nonempty components. Ignore the inactive tips. Thus
```
|E| <= m+T+c+sum_v (s_v−1) <= 3(ab−r)+c+sum_v (s_v−1).
```
Choose one representative edge per active component. Use one component as anchor, pairing its representative with each of the others. Every pair uses two absent cross edges: otherwise the representatives would lie in one component. The two holes are distinct, and these charged pairs are distinct within a link.

Across all $C$ links, any specific pair of holes determines both original representative edges (the opposite diagonals), so it is charged at most twice by the page cap on either representative. Consequently the total bonus is at most $2\binom r2=r(r-1)$. Also each *individual* hole $(x,y)$ can appear in a link only if both ends are active, so some old edge adjacent to $y$ in $A$–$B$ must spend a page at that tip. There are at most $a-1$ such edges, each with two pages. Each hole is charged at most once per tip in the anchored scheme (distinct components cannot share a representative endpoint). Dividing the total hole incidences by two yields a second bound $(a-1)r$ for the bonus. Finally, every spoke belongs to a triangle, so there are at most $2T\le4m$ spokes. In summary,
```
|E| <= min(5ab−5r, 3ab+c+r(r−4), 3ab+c+(a−4)r).
```
This proves the claim for $a\le4$. For $t\le25$, $r\le4$ cannot beat the complete-board value and $r\ge5$ loses at least 25 from $5ab$. In the remaining range the deficit for $r\ge5$ is at least $\max(5r,t-r(r-4))$. The increasing and decreasing terms cross at $r(r+1)=t$. Its minimum on integer $r\ge5$ is therefore one of the two neighboring integers, with $r\le4$ handled by the complete board. This yields the displayed bound (when $d=4$ its term is exactly $t$).

## Attainment: the hole square and its split pages

With the complete board, each old board edge has two occurrences to support. Pair occurrence one at $(i,j)$ with occurrence two at $(i,j+1)$ in cyclic column order, yielding $ab$ disjoint two-occurrence packets of the form one row and two columns. A packet can stay together at one tip or split over two tips. Keeping exactly $2ab-c$ packets together when $ab\le c\le2ab$ gives $3ab+c$ edges; after that split everything and leave surplus tips isolated.

For a chosen $r\le a$, select $r$ rows and columns and delete their $r$ matching diagonal edges. Every unordered pair of labels $i,j$ in the chosen square gives a two-edge **induced matching** $(i,j),(j,i)$ in the remaining board. Use two tips for each such matching, with both representative edges its pages. Give two singleton tips to each board edge outside these off-diagonal pairs. This puts exactly two pages on every remaining board edge, exactly one on each spoke, and gives $5(ab-r)$ edges using $2ab-r(r+1)$ tips. Thus $r=d+1$ achieves its candidate if it is needed (when $d=a$ the exact root term wins instead). It also realizes the strict boundary example by using $r=5$ and isolating the surplus.

For $r=d\ge5$, the shortage of tips relative to that construction is $e=t-d(d+1)$. This candidate can beat $d+1$ only if $0\le e<5$; at equality use $d+1$. If $e>0$ then $d<a$ in the asserted range. There is a spare row, in which all edges originally have two singleton tips. Apply the complete-board pairing in just this row to $e$ packets (possible since $b\ge a\ge6$). Each meld reduces the required tip count by one and loses one edge, giving exactly the third deficit in the formula. The tie or exact-root cases need no melds.

The missing-pair argument is a capacity version of the [paired witness-arm ledger](https://github.com/eliottcassidy2000/each-problem/commit/c87f83f2f234d5222cada0f5e94822de56616e9f): raw tip counts do not by themselves price a useful disconnection. At present there is no derivation that a dense #600 extremizer admits enough of these fibre weights at unchanged order.

## Replay of all constructive menus in the checked range

This verifies actual spoke pages, board pages and edge totals for 4,642 parameter triples; the upper bounds above are analytic.

```js
function check(a,b,c,d){
 const useCrown=d>0;
  const cells=[];
  for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(!(i===j&&i<d))cells.push([i,j]);
  const Q=[];
  if(useCrown){
    for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)
      for(let z=0;z<2;z++)Q.push([[i,j],[j,i]]);
    for(const [i,j] of cells)if(i>=d||j>=d)for(let z=0;z<2;z++)Q.push([[i,j]]);
  }else{
    // First appearances are indexed by (i,j); second appearances rotate one column.
    const paired=Math.max(0,2*a*b-c);
    for(let h=0;h<a*b;h++){
      const i=Math.floor(h/b),j=h%b,k=(j+1)%b;
      if(h<paired)Q.push([[i,j],[i,k]]);
      else Q.push([[i,j]],[[i,k]]);
    }
  }
  if(Q.length>c && d){
    const need=Q.length-c;
    if(d>=a||need>b)throw Error("not enough spare row");
    const split=Q.filter(L=>!(L.length===1&&L[0][0]===d)), row=[];
    for(let j=0;j<b;j++)if(j<need)row.push([[d,j],[d,(j+1)%b]]);
    else row.push([[d,j]],[[d,(j+1)%b]]);
    Q.length=0;Q.push(...split,...row);
  }
  if(Q.length>c)throw Error("too many tips");
  const rc=new Map(cells.map(([i,j])=>[`${i}:${j}`,0]));let edges=cells.length;
  for(const L of Q){
    const I=[...new Set(L.map(e=>e[0]))],J=[...new Set(L.map(e=>e[1]))];
    edges+=I.length+J.length;
    for(const i of I){let degree=0;for(const j of J){const key=`${i}:${j}`;if(rc.has(key)){rc.set(key,rc.get(key)+1);degree++;}}
      if(degree<1||degree>2)throw Error("tip-to-row cap");
    }
    for(const j of J){const degree=I.filter(i=>rc.has(`${i}:${j}`)).length;if(degree<1||degree>2)throw Error("tip-to-column cap");}
  }
  if([...rc.values()].some(x=>x!==2))throw Error("base cap");
  if(edges!==(useCrown?5*(a*b-d)-Math.max(0,2*a*b-d*(d+1)-c):Math.min(5*a*b,3*a*b+c)))throw Error("wrong count");
  return edges;
}
let tested=0;
for(let a=1;a<=10;a++)for(let b=Math.max(a,2);b<=14;b++){
 for(let c=a*b;c<=2*a*b+1;c++){
   const t=2*a*b-c, base=check(a,b,c,0);tested++;
   if(a<5||t<=25||t>a*(a+1))continue;
   let d=0;while((d+1)*(d+2)<=t)d++;
   const D=Math.min(t,5*(d+1),5*d+t-d*(d+1));
   const target=D===t?base:check(a,b,c,D===5*(d+1)?d+1:d);
   if(target!==5*a*b-D)throw Error([a,b,c,d,target,D]);
 }
}
console.log(tested,check(5,6,34,5),check(5,6,34,0));
```
