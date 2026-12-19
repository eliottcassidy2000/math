# The first nonrigid strong witness in the sevenfold prime lane

The [Chan–Pak prime frontier](https://github.com/eliottcassidy2000/math/blob/51f1a88d261f4627890b4db74859928bbe1296e5/research/euler-chan-pak-prime-frontier-and-strong-component-cases.md) separates prime counts p from counts 7p. Every strong prime-count witness for p≥5 is rigid. For prime p≥5, p≠7, the first possible nonrigid strong witness on the 7p lane occurs at p=593: a ten-vertex tournament with 4151 paths and automorphism group C7.

## Reduction

The automorphism group acts freely on directed Hamiltonian paths, since a fixed path fixes every position and hence every vertex. Its order divides the path count. [Busch's bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) makes the order n of a strong tournament less than p for H=p≥5 and for H=7p with p≥11 (verify the endpoint and note p−3 log_5(7p) increases thereafter). There is no permutation of order p on fewer than p vertices. Thus for H=p the group is trivial; for H=7p with p≥11 it is either trivial or C7.

An order-seven permutation decomposes its moved vertices into seven-orbits. Each orbit is a cyclic tournament of one of two types: the allowed differences are any choice from the three opposite pairs in Z/7, and multiplication by units splits the eight choices into the orbits of {1,2,3} and {1,2,4}. Their Hamilton path counts are 175 and 189. Two moved orbits force at least 175² paths: with uniform starting and ending multiplicities on each orbit, summing over all inter-orbit arcs counts exactly the product of the two path counts, for paths formed by concatenation in either direction. Every distinct path in an induced subtournament can be extended to a distinct path in the full tournament by vertex insertion and restriction. Thus at H≤4151 only one moved orbit is possible.

Every fixed vertex attaches uniformly to that one orbit, so contract it to a marked vertex of a strong quotient. If the quotient has one vertex the expanded counts are 175 and 189, neither equal to 7p for prime p. It cannot have two vertices. Three vertices give a directed triangle and counts 2163 and 2205, with quotients by 7 equal to 309 and 315, neither prime. If the quotient has at least four vertices, it has a strong induced four-set through the marked vertex: take a triangle through it; if an outside vertex attaches in both directions, add it. Otherwise the vertices dominated by the triangle must have an arc to those dominating it, by strong connectivity. These two vertices, the marked vertex, and its predecessor in the triangle contain a directed four-cycle. Expanding the marked orbit there gives at least 4151 paths by the finite check below. For the remaining case H=35, the order bound gives n≤7. An order-seven orbit alone costs at least 175; an order-five orbit costs 15 alone, cannot produce a strong quotient of size two, and its triangle expansion costs 135. This also forces rigidity.

## Witness and finite replay

Use residues 0,…,6 with a forward arrow when the difference belongs to {1,2,3}. Add a→c→b→a, and require a to beat every residue and every residue to beat b and c. Then H=4151=7·593; rotation acts and no other prime can divide the automorphism order. The test below uses independent subset dynamic programming on all strong four-vertex quotients. It also reproduces the triangle counts.

```js
function H(a){
 const n=a.length,B=1<<n,D=new Uint32Array(n*B);
 for(let i=0;i<n;i++)D[n*(1<<i)+i]=1;
 for(let s=1;s<B;s++)for(let i=0;i<n;i++){
 const q=D[n*s+i];if(!q)continue;
 for(let m=a[i]&~s;m;m&=m-1){const b=m&-m,j=31-Math.clz32(b);D[n*(s|b)+j]+=q;}
 }
 return D.slice(D.length-n).reduce((u,v)=>u+v,0);
}
function expand(q,m,S){
 const a=Array(m+q.length-1).fill(0);
 const base=i=>i<m?0:i-m+1;
 for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)if(i!==j){
 if(i<m&&j<m?S.includes((j-i+m)%m):((q[base(i)]>>base(j))&1))a[i]|=1<<j;
 }
 return a;
}
function strong(a){
 const n=a.length;
 return a.every((_,j)=>{let s=1<<j;for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(s>>k&1)s|=a[k];return s===(1<<n)-1;});
}
for(const [m,S,wanted] of [[7,[1,2,3],"4151,5789"],[7,[1,2,4],"4221,5859"]]){
 const hits=new Set;
 for(let z=0;z<64;z++){
  const q=Array(4).fill(0);let t=0;
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++,t++)if(z>>t&1)q[i]|=1<<j;else q[j]|=1<<i;
  if(strong(q))hits.add(H(expand(q,m,S)));
 }
 if([...hits].sort((a,b)=>a-b).join()!==wanted)throw Error([...hits]);
}
const tri=[2,4,1];
if(H(expand(tri,5,[1,2]))!==135)throw Error("5 orbit");
if(H(expand(tri,7,[1,2,3]))!==2163||H(expand(tri,7,[1,2,4]))!==2205)throw Error("7 orbit");
const q=[12,5,8,2]; // 0=M, 1=a, 2=c, 3=b
if(!strong(q)||H(expand(q,7,[1,2,3]))!==4151)throw Error("witness");

```

This identifies the first **nonrigid** witness in the lane, not the first witness or a covering theorem. The numerical profile identity H(153,v)=7H(21,v) should not be confused with an order-seven action on either tournament.
