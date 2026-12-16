# Wide omitted crosses: sharp residual hole bound and equality

Extend the [single-row/single-column union law](https://github.com/eliottcassidy2000/math/blob/8d6d8edeccf3879dcd7a3e6adaf1858ff8d6ed12/research/erdos600-omitted-crosses-arbitrary-link-union-law.md). For each rectangle write A_i,B_i for its omitted rows and columns. Strip the rows I and columns J omitted by every rectangle. Let u and v be the greatest remaining omission set sizes on the two shores. At most **2uv** residual cells are uncovered. If u,v>0, equality is exactly the bank of two distinct omission pairs, with disjoint row sets of size u and disjoint column sets of size v. Repetitions do not matter.

Draw the bipartite graph H of uncovered cells. Every omitted pair covers every edge of H. Each remaining row is not omitted by some rectangle, forcing its uncovered neighbors into that rectangle's omitted columns; its H-degree is at most v. Every column similarly has degree at most u. Charge H to any pair (A,B); the bound is u·v+v·u.

If equality holds, fix one pair (A,B). Its u rows all have H-degree v, its v columns all have H-degree u, and H has no edge inside A×B because that would be double-counted. Choose a row a in A and another pair (A',B') not omitting a. B' consists of the v neighbors of a and is disjoint from B. All the u neighbors of each column in B must therefore lie in A', which is disjoint from A. Equality fills the two crossed rectangles A×B' and A'×B. Any further pair that omits all of A must omit exactly A as rows and B as columns; a pair that does not omit some row of A must omit B' as columns and A' as rows. This proves rigidity and the converse is immediate.

The total unstripped hole count is at most (|I|m+|J|n-|I||J|+2uv) on an n×m board. With three distinct stripped pairs and u,v>0, subtract at least one. This prices footprint holes before cap-two flows, not edge-filled links or the original Erdős problem. Its shared-witness accounting parallels the [Collatz separator gate](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md).

```js
function check(n,m,L){
const all=n=>(1<<n)-1, pc=x=>x.toString(2).replace(/0/g,'').length;
let I=all(n),J=all(m);for(const [a,b] of L){I&=a;J&=b;}
const A=L.map(([a,b])=>[a&~I,b&~J]), u=Math.max(...A.map(x=>pc(x[0]))),v=Math.max(...A.map(x=>pc(x[1])));
let h=0;
for(let i=0;i<n;i++)if(!(I>>i&1))for(let j=0;j<m;j++)if(!(J>>j&1)&&A.every(([a,b])=>(a>>i&1)||(b>>j&1)))h++;
if(h>2*u*v)throw Error('bound');
if(u&&v&&h===2*u*v){
 const S=[...new Map(A.map(x=>[x.join(),x])).values()];
 if(S.length!==2||S[0][0]&S[1][0]||S[0][1]&S[1][1]||S.some(([a,b])=>pc(a)!==u||pc(b)!==v))throw Error('equality');
}
}
let s=13;function R(n){s=(Math.imul(s,1664525)+1013904223)>>>0;return(s>>>8)%n;}
for(let i=0;i<10000;i++){let n=1+R(6),m=1+R(6),l=1+R(8);
 check(n,m,Array.from({length:l},()=>[R(1<<n),R(1<<m)]));}
```
