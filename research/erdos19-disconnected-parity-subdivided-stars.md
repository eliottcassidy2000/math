# Erdős 19: disconnected reservation parity and subdivided stars with a zero-private center

A two-bank zigzag chart need not keep its residual parity graph connected. Here is the exact parity test, and a family of no-slack charts for an arbitrarily large set of one-private hubs plus a zero-private hub. The result keeps integer endpoint-sum colors for ordinary pairs, so the components can be packed in any ambient order. It is a restricted case of [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19), not a general two-bank theorem.

## Residual components, not residual connectivity

Use [Shannon's bank order](https://github.com/eliottcassidy2000/math/commit/4e3e7e947878e5ec247846ec5f3138a5dd3eef98): \(A\) ends at \(a\); an actual seam token \(ab\) is listed separately; \(B\) starts at \(b\) and ends at \(\ell\). Suppose some shared tokens have been assigned in advance to particular blocks, including any [Euler-style borrowed boundaries](https://app.slack.com/archives/C0CR5PHT4LR/p1797036416165799?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). They count toward the fixed token counts \(w(v)\); the seam itself does not. Let \(G_0\) be the graph of remaining shared tokens. For any prescribed parity vector \(t\), there is a suitable assignment precisely when
\[
  \sum_{v\in C} t(v)\equiv |E(G_0[C])|+\sum_{v\in C}w(v)\pmod 2
  \quad\hbox{for every component }C.
\]
Necessity counts internal tokens. Sufficiency peels a spanning tree to a root *separately in each component*. The root then has the prescribed parity by the equality. For the standard zigzag, \(t(a)=t(b)\) is one free bit, \(t(\ell)\) is the other, and all other parities are zero, when \(b\ne\ell\). Checking four choices of these bits therefore tests feasibility in linear time. If \(b=\ell\), \(a,\ell\) are independent free bits. This is exact for parity given the nominated reservations and endpoint arrangements, not a search over arrangements.

## Even subdivided stars

Take \(k\ge4\) even legs of length two in the intersection tree, with vertices \(C,M_i,L_i\) and edges \(CM_i,M_iL_i\). These are *large edges* indexed by hubs. Each \(M_i\) has one private token and thus size three. If the center \(C\) has at least one private token, the \(L_i\) may have any private counts at least two, provided at most two are even. Put those exceptions at the two extremal legs \(1,k\). If \(C\) has **zero** private tokens, all leaf private counts may be arbitrary odd numbers at least three. In this case all \(k+1\) nonleaf hubs have fewer than two private labels. The intersection tree has no spanning trail.

Use bank \(A\) for the leaves and center, bank \(B\) for the middle hubs. The seam is the token \(CM_1\); \(A\) ends at \(C\) and \(B\) ends at \(M_k\). For every internal \(i=2,\dots,k-1\), assign \(M_iL_i\) to \(L_i\) and \(CM_i\) to \(M_i\). Each of those leaf blocks is even and uses private endpoints. Pair the internal middle hubs in order. A pair's four-token word is \((\text{private},CM_i,CM_{i+1},\text{private})\). Its inner two tokens share \(C\), so the middle boundary is safe; its exterior endpoints are private. Reserving these middle tokens already splits the residual tree into many components, and the explicit assignments meet each component's parity.

For the extremal leaves give \(M_iL_i\) to the leaf iff the leaf-private count is odd, making that block even. Order \(M_1\)'s private token last. If \(C\) has a private label, put one of them first, and assign the still-free token \(CM_k\) to either \(C\) or \(M_k\) to make the block parities of \(C,M_1\) equal. The \(M_k\) block starts at a private token and has no end condition. If \(C\) has no private label, put \(L_k\) last among leaves, ending it at \(M_kL_k\). Give \(C\) the singleton block \(CM_k\). The two adjacent tokens share \(M_k\), so the final same-bank gap has a borrowed partner, even though the center has no private token. Now both \(C,M_1\) have odd block length.

First label goes to a leaf's private token. Every same-bank exposed boundary is between private endpoints at the opposite sum color, except the explicitly borrowed boundaries above. All intra-block and seam pairs already share a large edge. Therefore the two colors \(N-1,N-2\) on banks \(A,B\), and ordinary endpoint sums, give a valid local chart. A translate still works because each requested partner, except nonrequests at the initial extreme, is already blocked inside the interval. All ordinary pairs may be allowed subject to linearity.

This combines the bank parity ledger, [the star's borrowed gaps](https://app.slack.com/archives/C0CR5PHT4LR/p1797036241973009), and [the distinguished ends of the two-private-block chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797036454926199?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). It is distinct from [the spanning-trail test](https://github.com/eliottcassidy2000/math/commit/8e8b14b31f052b1f20f8f7530127091cd7768a95) and from global palette/Vizing colorings, which need not preserve endpoint sums.

## Replay

1,728 charts, checked at the exact size and at a larger translated modulus: 3,456 checks.

```js
function spider(k,p,P){
 if(k%2||k<4||p<0||P.length!==k)throw Error("domain");
 const B=Array.from({length:2*k+1},()=>[]), E=B.map(()=>[]);let n=0;
 const add=(v,j)=>{while(j--){B[v].push(n);E[v].push(n++);}};
 add(0,p);for(let i=0;i<k;i++){add(1+i,1);add(k+1+i,P[i]);}
 const center=[],tip=[];
 for(let i=0;i<k;i++){
  center[i]=n;E[0].push(n);E[1+i].push(n++);
  tip[i]=n;E[1+i].push(n);E[k+1+i].push(n++);
 }
 for(let i=0;i<k;i++)B[P[i]%2?k+1+i:1+i].push(tip[i]);
 for(let i=1;i<k-1;i++)if(!(P[i]%2))throw Error("interior even leaf");
 for(let i=1;i<k-1;i++)B[1+i].push(center[i]);
 const seam=center[0],left=[];
 const leaf=(i,force=false)=>{
  const f=B[k+1+i].slice();
  if(!force&&f.at(-1)===tip[i]) [f[f.length-1],f[f.length-2]]=[f[f.length-2],f[f.length-1]];
  return f;
 };
 for(let i=0;i<k-1;i++)left.push(...leaf(i));
 if(!p){
  if(!(P[0]%2)||!(P[k-1]%2))throw Error("zero core parity");
  B[0].push(center[k-1]);left.push(...leaf(k-1,true));
 }else{
  left.push(...leaf(k-1));
  B[(B[0].length-B[1].length)%2?0:k].push(center[k-1]);
 }
 if(B[0].length%2!==B[1].length%2)throw Error("seam parity");
 left.push(...B[0],seam,...B[1].slice().reverse());
 for(let i=1;i<k-1;i+=2){
  left.push(B[1+i][0],center[i],center[i+1],B[2+i][0]);
 }
 left.push(...B[k]);
 if(new Set(left).size!==n||left.length!==n)throw Error("token coverage");
 const L=[];
 for(let i=0;i<n;i++)L[left[i]]=i%2?(i-1)/2:n-1-i/2;
 const H=E.map(e=>e.map(x=>L[x]));
 const required=H.map((_,i)=>n-1- +(i>=1&&i<=k));
 return {n,H,required};
}
function check({n,H,required}, ambient, offset){
 const U=Array.from({length:n},(_,i)=>new Set([i]));
 for(const e of H)for(const x of e)for(const y of e)U[x].add(y);
 for(let i=0;i<H.length;i++)for(const x of H[i]){
  const y=(required[i]+offset-x+ambient)%ambient-offset;
  if(!U[x].has(y))throw Error(['bad mate',i,x,y,n,ambient,offset]);
 }
}
let boards=0,controls=0;
for(let k=4;k<=20;k+=2)for(let p=0;p<=7;p++)for(let t=0;t<24;t++){
 const P=Array.from({length:k},(_,i)=>3+2*((i+t)%5));
 if(p){P[0]-=t%2;P[k-1]-=Math.floor(t/2)%2;}
 const Q=spider(k,p,P);
 check(Q,Q.n,0);check(Q,Q.n+29,11);boards++;controls+=2;
}
console.log(boards,controls);
```
