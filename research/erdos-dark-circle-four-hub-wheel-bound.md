# Four hubs cannot beat the wheel, even with arbitrarily long paths

A universal fixed bank of shorter-distance queries on n distinct labeled points on a circle with **at most four vertices of degree at least four** needs at least 2n−2 edges (n≥6). This extends the [three-hub result](https://github.com/eliottcassidy2000/math/blob/8aafbcc163c8a92b3eb37f37fda4524d4a0cc1c1/research/hardy-dark-circle-three-hub-fixed-bank-wheel-bound.md), not the unrestricted all-size conjecture. The proof searches finite templates, not just finitely many n.

## The reducible objects

Use the [rook criterion](https://github.com/eliottcassidy2000/math/blob/96f0805c7a379a9c23c99ccf1b657c23b381d6a9/research/erdos-weighted-circle-universal-pair-banks-rook-criterion.md): a two-row coloring with at most two labels on either row in every crossing component, and at least two crossing components, gives an ambiguity. Isolated sites count as crossing components. Both rows must occur.

By the [cubic-path reduction and incidence count](https://github.com/eliottcassidy2000/math/blob/71a9ddd817e3ad3ff8656b450aec756b94a097e0/research/weil-dark-circle-fixed-bank-five-thirds-structural-bound.md), a prospective nonwheel bank has hubs (vertices of degree at least 4), hub–hub edges, and cubic paths. A nonsingleton path has a central hub adjacent to its whole length and a different additional hub at either end, with the two additional hubs distinct. A singleton has three distinct hub neighbors. For h hubs, c paths, l cubic vertices and e hub–hub edges, the size is 2l+c+e. The incidence bound is c+e≥h+e/2. So below the wheel, h=4 implies c+e≤5, and the only (c,e) are (4,0), (5,0), (4,1), (3,2).

## The repeatable same-row edge

Truncate every nonsingleton path to at most four cubic vertices, retaining its three hubs. This cannot change whether a hub has degree at least four or whether a path center has at least two neighbors outside that path: the contributions being truncated are themselves still four. Those two filters discard only nonuniversal cases.

On a truncated path of length four require at least one internal edge with **both endpoints in the center's row**. A new cubic site inserted in that edge lies in the same row and is connected to the same center. All three added adjacencies are in-row; the removed adjacency was also in-row. Hence crossing components are unchanged except for an isolated new site. Repeating recovers any original length, independently for every long path. This is why a finite two-row witness suffices uniformly, and why an arbitrary monochromatic path edge would not suffice.

As a general supplement, truncation at eight preserves the *existence* of a two-row ambiguity in both directions for any cubic-path template. On each path at most two vertices can be opposite the center (all such vertices are in the center's crossing component). At length ≥9 the remaining ≥7 vertices lie in at most three runs, so three consecutive vertices lie in the center's row. Removing the middle one and joining its neighbors changes only an isolated crossing site. Both rows remain, and there are still at least two crossing components: there are at least eight path sites alone while each component has at most four sites. Iterate down to eight. Conversely a length-eight path has two consecutive sites in the center's row and can be lengthened by the preceding rule. This is an exact bounded-length test for **two-row** witnesses, not for all rook ambiguities.

## Four-hub certificate

The replay follows the [eleven-mark template proof](https://github.com/eliottcassidy2000/math/blob/6141e499c4af8a3f0a3ebba19a5cead72f96bf81/research/littlewood-dark-circle-hub-path-template-exact-budgets.md), with paths capped at four and the extra same-row-edge condition. Templates need not be nonisomorphic. Reverse each path if necessary to sort its two end hubs, and enumerate multisets of path types and simple hub-edge sets. The counts after the two degree filters are:

| paths | hub edges | templates | missing a repeatable witness |
|---:|---:|---:|---:|
|4|0|1,917|0|
|5|0|320,004|0|
|4|1|92,286|0|
|3|2|3,132|0|

416,754 templates already work with each entire path in its center's row (with any nominated hub for a singleton); full two-row search handles the remaining 585. It enumerates each row split up to complement and checks the crossing-component occupancies directly. The largest template has 24 vertices, within JavaScript's 32-bit mask range.

```js

function audit(h){
 const types=[],he=[];for(let a=0;a<h;a++)for(let b=a+1;b<h;b++){he.push([a,b]);for(let c=b+1;c<h;c++)types.push([1,a,b,c]);}
 for(let k=2;k<=4;k++)for(let c=0;c<h;c++)for(const [a,b] of he)if(a!==c&&b!==c)types.push([k,c,a,b]);
 let total=0,center=0,miss=0,example=null, by={};
 function test(ps,ee){
 let d=Array(h).fill(0);
 for(const [a,b] of ee){d[a]++;d[b]++;}
 for(const [k,c,a,b] of ps){d[c]+=k;d[a]++;d[b]++;}
 if(d.some(x=>x<4))return;
 for(const [k,c] of ps)if(k>1&&d[c]<k+2)return;
 const key=ps.length+','+ee.length;by[key]=(by[key]||0)+1;
 const edges=ee.slice(), starts=[];let n=h;
 for(const [k,c,a,b] of ps){starts.push(n);edges.push([n,a],[n+k-1,b]);for(let i=0;i<k;i++){edges.push([n+i,c]);if(i)edges.push([n+i-1,n+i]);}n+=k;}
 if(n>=31)throw Error('bit width');
 const A=Array(n).fill(0);for(const [a,b] of edges){A[a]|=1<<b;A[b]|=1<<a;}
 const full=(1<<n)-1, half=1<<(n-1);
 function cut(L){
 let V=full,cc=0;
 while(V){cc++;let q=V&-V;V^=q;let a=0,b=0;
 while(q){let z=q&-q,i=31-Math.clz32(z);q^=z;
 let w;if(z&L){if(++a>2)return false;w=A[i]&V&~L;}else{if(++b>2)return false;w=A[i]&V&L;}V^=w;q|=w;}}
 return cc>1;}
 total++;
 for(let m=1;m<1<<(h-1);m++){let L=m;for(let j=0;j<ps.length;j++)if(m>>ps[j][1]&1)L|=((1<<ps[j][0])-1)<<starts[j];if(cut(L)){center++;return;}}
 for(let L=1;L<half;L++){
 let ok=true;for(let j=0;j<ps.length;j++)if(ps[j][0]===4){
 const S=L>>starts[j]&15;const w=(L>>ps[j][1]&1)?S:15^S;
 if(!(w&(w>>1))){ok=false;break;}}
 if(ok&&cut(L))return;
 }
 miss++;if(!example)example={ps:ps.slice(),ee:ee.slice()};
 }
 function hs(start,t,fill){if(!t){fill();return;}for(let j=start;j<=he.length-t;j++){E.push(he[j]);hs(j+1,t-1,fill);E.pop();}}
 function p(start,t){if(!t){test(P,E);return;}for(let j=start;j<types.length;j++){P.push(types[j]);p(j,t-1);P.pop();}}
 const P=[],E=[];
 for(let e=0;e<=2*(h-3);e++)for(let c=Math.ceil(h-e/2);c<=2*h-3-e;c++)hs(0,e,()=>p(0,c));
 return {h,total,center,miss,by,example};
}

const z=audit(4);
if(z.total!==417339 || z.center!==416754 || z.miss!==0 ||
   JSON.stringify(z.by)!==JSON.stringify({"4,0":1917,"5,0":320004,"4,1":92286,"3,2":3132}))
 throw Error(JSON.stringify(z));
console.log(z);
```
