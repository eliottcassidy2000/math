# Recursive endpoint failure ports for regular lexicographic towers

The [endpoint-failure correction](https://github.com/eliottcassidy2000/each-problem/commit/49ae4a4e8c9b7fe1bd0881a937ee7334323829bc) asks for N0/H. A deletion path on T−v contributes to N0 when its first vertex points to v and v points to its last vertex. The [independent founder-matrix calculation](https://github.com/eliottcassidy2000/each-problem/commit/3decca4f053cfe388c897d69a84b7d9193b0d1ac) supplies the same one-level transfer. Here the four local cover tables themselves recurse, and noncommuting examples give exact ratios.

## Local data and matrix

For a fiber B let q(r) count ordered covers by r nonempty directed paths. For a marked vertex u let q_u^F(r) count these covers of B−u with the following optional flags F: S requires the first vertex of one designated path to point to u; E requires u to point to the last vertex of another designated path. If both flags are on, designate distinct path slots. The number is independent of which distinct slots are designated, since all orders of the paths are counted. If too few paths are present the marked count is zero.

In a lexicographic product with founder adjacency A, a full path has a unique decomposition into maximal contiguous runs of one fiber. A run word with first/last fibers i,j is counted by the corresponding matrix entry of

    M = X(I−AX)^−1, X = diag(x_i).

Take a coefficient for each vector of run multiplicities, and replace that monomial by the product of the applicable local q values, not the product of unmarked endpoint marginals. The same rule applies to a list of complete paths: form the product of their run polynomials first and then apply the local counts on a *single* set of vertices in each fiber. This enforces disjointness across the complete paths. For a deletion in fiber z, an external start/end is admitted by the corresponding founder arc into/out of z; a start/end in z charges the actual local S/E flag. An external flag never charges the local table.

## Closed recursion

Write G for the sum of all entries of M. In the deleted setting refine the source sum into G_S^out (starts outside z with arc into z) and G_S^in (starts in z); refine the sink analogously. For q(r) use G^r. For q_u^∅ also use G^r but reduce the deleted fiber by one. For the S table use G^(r−1) times the sum of the source choices, flagging the local table in the in summand; analogously for E. For the S,E table multiply G^(r−2) by one source and one sink sum and separately evaluate the four in/out choices. The two flagged complete paths are distinct by definition and hence so are their designated local runs. For N0 at the next rung, use instead **one** M entry, with two guards on its endpoints, not a product of separate walks. If both endpoints lie in z then their runs are distinct provided there are at least two nonempty fibers after deletion. This condition holds in the towers below. A singleton base has q(1)=1, q_u^∅(0)=1 and all other entries zero.

This proves all tables propagate using a finite founder-size transfer; no labeled deck at the new order need be enumerated. For fixed founder arity, truncating the geometric series at the number of surviving vertices and capping exponents by fiber size keeps polynomially many monomials in fiber size. The displayed scripts enumerate the very small cyclic founder words directly; a dynamic program on exponent vectors evaluates M in polynomial time for fixed arity. If vertices form several orbits, keep one table per marked type and weight the resulting N0 contributions by orbit size. If each founder is vertex-transitive, the homogeneous tower is also vertex-transitive, so a single marked table and the vertex count suffice.

## Witnesses

Use C_d for the cyclic interval tournament. The first three C3 tower rungs (n,H,N0) are:

    (3, 3, 0)
    (9, 3159, 1134)
    (27, 417382500592116023859, 187543805907074065794)

At order 9 the exact ratio is 14/39. Swapping the two founders at order 15 changes the ratio despite both towers having the same orders and regular scores:

    C3[C5]: H=193215375, N0=81344250, ratio 2678/6361.
    C5[C3]: H=197030475, N0=79114725, ratio 4341/10811.

These demonstrate order dependence, not a monotone limit. The first replay cross-checks H and every individual N0 card against labeled subset DP on five boards, including one inhomogeneous case. The second uses the recursive compressed tables, with BigInt, through 27.

```js
(() => {
const cyclic=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i!==j&&(j-i+n)%n<=(n-1)/2)));
function local(A,V,u){
 const out=Array.from({length:4},()=>Array(V.length+1).fill(0));
 if(!V.length){out[0][0]=1;return out;}
 function visit(p,R){if(R.length){for(const x of R)visit([...p,x],R.filter(y=>y!==x));return;}
 let need=0;for(let i=1;i<p.length;i++)if(!A[p[i-1]][p[i]])need|=1<<(i-1);
 for(let k=0;k<1<<(p.length-1);k++)if((k&need)===need){
 const t=1+k.toString(2).replaceAll("0","").length;
 out[0][t]++;
 if(u>=0&&A[p[0]][u])out[1][t]++;
 if(u>=0&&A[u][p.at(-1)])out[2][t]++;
 if(u>=0&&A[p[0]][u]&&A[u][p.at(-1)])out[3][t]++;
 }}
 visit([],V);return out;
}
function run(A,B){
 const F=B.map(H=>H.map((_,j)=>j)),V=F.flatMap((L,i)=>L.map(j=>[i,j]));
 const arc=(x,y)=>x[0]===y[0]?B[x[0]][x[1]][y[1]]:A[x[0]][y[0]];
 const Q=B.map((L,i)=>local(L,F[i],-1));
 function compressed(root){
 const m=root?.[0]??-1,u=root?.[1]??-1;
 const q=B.map((L,i)=>i===m?local(L,F[i].filter(v=>v!==u),u):Q[i]),cap=F.map((L,i)=>L.length-(i===m?1:0));
 const c=cap.map(()=>0);let total=0;
 function scan(first,last){
 if(c.every((z,j)=>!cap[j]||z>0)){
 const mf=m<0?0:(first===m?1:0)+(last===m?2:0);
 if(m<0||(first===m||A[first][m])&&(last===m||A[m][last])){
 let w=1;for(let j=0;j<c.length;j++)w*=q[j][j===m?mf:0][c[j]];total+=w;
 }}
 for(let j=0;j<c.length;j++)if(A[last][j]&&c[j]<cap[j]){c[j]++;scan(first,j);c[j]--;}
 }
 for(let j=0;j<c.length;j++)if(cap[j]){c[j]++;scan(j,j);c[j]--;}
 return total;
 }
 function direct(root){
 const W=V.filter(v=>v!==root),n=W.length,M=(1<<n)-1,f=new Float64Array((M+1)*n);
 for(let i=0;i<n;i++)if(!root||arc(W[i],root))f[(1<<i)*n+i]=1;
 for(let s=1;s<=M;s++)for(let i=0;i<n;i++)if(f[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&arc(W[i],W[j]))f[(s|(1<<j))*n+j]+=f[s*n+i];
 return W.reduce((sum,v,j)=>sum+(!root||arc(root,v)?f[M*n+j]:0),0);
 }
 const H=compressed(null);if(H!==direct(null))throw Error("H");
 let N=0;for(const root of V){const z=compressed(root);if(z!==direct(root))throw Error("N0");N+=z;}
 return [V.length,H,N];
}
let results=[];
for(const [d,b] of [[3,1],[3,3],[3,5],[5,3]])results.push(run(cyclic(d),Array.from({length:d},()=>cyclic(b))));
results.push(run(cyclic(3),[cyclic(1),[[0,1],[0,0]],cyclic(3)]));
return results;
})()
```

```js
(() => {
const unit=()=>new Map([[0,1n]]);
const q0={full:[0n,1n],del:[[1n],[0n],[0n],[0n]]};
function at(L,q,special){
 const b=q.full.length-1, caps=Array(L).fill(b);if(special)caps[0]--;
 const rad=b+1, place=caps.map((_,j)=>rad**j), digit=(key,j)=>Math.floor(key/place[j])%rad;
 const tor=(i,j)=>i!==j&&(j-i+L)%L<=(L-1)/2;
 const M=Array.from({length:L},()=>Array.from({length:L},()=>new Map()));
 const c=caps.map(()=>0);
 function go(i,j,key){M[i][j].set(key,(M[i][j].get(key)||0n)+1n);
 for(let k=0;k<L;k++)if(tor(j,k)&&c[k]<caps[k]){c[k]++;go(i,k,key+place[k]);c[k]--;}}
 for(let i=0;i<L;i++)if(caps[i]){c[i]++;go(i,i,place[i]);c[i]--;}
 const G=Array.from({length:7},()=>new Map()); // unmarked, S external, S local, E external, E local, both (positions grouped later)
 function add(R,S){for(const [k,v] of S)R.set(k,(R.get(k)||0n)+v);}
 function mul(R,S){const out=new Map();for(const [k,v] of R)for(const [l,w] of S)if(caps.every((cap,j)=>digit(k,j)+digit(l,j)<=cap))out.set(k+l,(out.get(k+l)||0n)+v*w);return out;}
 const Both=Array.from({length:4},()=>new Map());
 for(let i=0;i<L;i++)for(let j=0;j<L;j++){
 add(G[0],M[i][j]);
 if(i===0)add(G[2],M[i][j]);else if(tor(i,0))add(G[1],M[i][j]);
 if(j===0)add(G[4],M[i][j]);else if(tor(0,j))add(G[3],M[i][j]);
 if((!i||tor(i,0))&&(!j||tor(0,j)))add(Both[(i===0?1:0)+(j===0?2:0)],M[i][j]);
 }
 function weighted(poly,mask=0){let s=0n;for(const [k,v] of poly){let z=v;for(let j=0;j<L;j++)z*=(special&&j===0?q.del[mask]:q.full)[digit(k,j)]||0n;s+=z;}return s;}
 if(!special){const full=[];let P=unit();for(let r=0;r<=L*b;r++){full.push(weighted(P));P=mul(P,G[0]);}return full;}
 const del=[[],[],[],[]],N=weighted(Both[0])+weighted(Both[1],1)+weighted(Both[2],2)+weighted(Both[3],3);
 // distinct designated component slots for a mixed pair
 let P=unit(),last=null,last2=null;for(let r=0;r<L*b;r++){
 del[0].push(weighted(P));
 del[1].push(last?weighted(mul(last,G[1]))+weighted(mul(last,G[2]),1):0n);
 del[2].push(last?weighted(mul(last,G[3]))+weighted(mul(last,G[4]),2):0n);
 let val=0n;if(last2)for(let i=0;i<2;i++)for(let j=0;j<2;j++)val+=weighted(mul(mul(last2,G[1+i]),G[3+j]),i+2*j);
 del[3].push(val);last2=last;last=P;P=mul(P,G[0]);
 }
 return {del,N};
}
function build(ls){let q=q0,rows=[];for(const L of ls){const full=at(L,q,false),{del,N}=at(L,q,true);const n=full.length-1;rows.push([n,full[1].toString(),(BigInt(n)*N).toString()]);q={full,del};}return rows;}
return [build([3,3,3]),build([5,3]),build([3,5])];
})()
```
