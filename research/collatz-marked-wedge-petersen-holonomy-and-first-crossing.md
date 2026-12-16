# Marked Collatz descent: a signed wedge, and what pentagon checks actually certify

The archived [descent packets](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_size_descent_packets_20261209/README.md) and their [tournament carrier](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_size_descent_packets_20261209/CARRIER.md) separate a proof from the extra bits that carry it. The [synchronized tiles obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_two_tiles_wedge_synchronized_crossing_20261209.md) further shows why even a full fixed odd table cannot replace the real height comparison. Here are a precise signed-table option and a separate exact test of how to protect its affine consistency checks.

## A signed table row and a retained height bit

For the shortcut map T_ε(n), an even input goes to n/2, an odd input to (3n+ε)/2, ε=±1. In k steps with q odd inputs at zero-based positions i_0,…,i_(q−1), write
```
M=2^k, A=3^q, C=sum_(j<q) 3^(q−1−j) 2^i_j.
T_ε^k(n)=(An+εC)/M.
```
The legal residue is exactly r_ε=−εC/A mod M. Thus both signs use the same row A of the dyadic product table and opposite entries/columns; keeping one half-row and an orientation bit reconstructs the other. This is a signed variation on the wedge, not an identification of the two maps or a claim of a literal 1/8 orbit count on the dyadic table. The independent marked output test is **(M−A)n>εC** on the *same* integer lift n. For a contracting word the minus rail passes this comparison automatically; on the plus rail the additive carry can defeat bare coefficient contraction. When stitching packets, retain the exact output of the first as the input of the second, not merely its residue. Affine composition gives the stitched packet without ever choosing a new numerical representative. A tournament of increasing order can carry that mark and store certificates, but its order does not force the inequality.

There is an exact envelope to screen the plus rail. At the first coefficient crossing with q odd steps, k is the bit length of 3^q (except the all-even case, which is immediate). The j-th odd position satisfies i_j≤floor(log₂3^j), since the coefficient there is still at least one. Thus the largest possible C is
```
C_q = sum_(j<q) 3^(q−1−j) 2^floor(log₂3^j).
```
The staircase attains this bound: take those positions exactly and end at k; each pair of successive positions differs by at least one and the proper coefficients are still at least one. In particular only starts n≤floor(C_q/(2^k−3^q)) need an individual height check. Through q=16,384 the maximum such bound is **206,178,386**, attained at q=15,601. The dyadic trie replay below checks all potentially exceptional starts: once a prefix first contracts, one check at its smallest remaining lift serves every larger lift of it. For the remaining singleton leaves, direct exact iteration closes the check. This independently certifies descent at every first coefficient crossing through **25,969 shortcut steps**, for arbitrary n>1 *if* the crossing already occurs in that window. It does not force a crossing later or claim a record over the much deeper [De Jesús first-crossing preprint](https://hexagonmath.org/2611.00459v4).

## Directed faces can lie by omission; Petersen faces need not

On the archived return join A→b→c→A, choose A transitive and mark its first-to-last edge. With additive translation labels put weight one on that edge and zero on the other arcs. Every **directed triangle and pentagon** has sum zero; the marked edge can occur only in a cycle of length four, since an increasing path using this edge cannot extend at either end inside A. The four-cycle using b,c measures one. This holds for arbitrarily large strong tournaments. Counting or checking only directed faces of lengths 3 and 5 is therefore not enough to certify even affine consistency, much less descent.

A different check uses an undirected comparison host, with each edge read as an invertible affine transport and with its inverse used in reverse. Gauge a spanning tree to identity. The connection is flat exactly when all cotree transports are identity. On C3 or C5 there is just one cycle relation; a clean check suffices, but the single report cannot survive one wrong bit. On the cubic Petersen host there are six cotree transports and twelve actual pentagons. Of the 924 six-pentagon banks:
- 492 force flatness in *every* group;
- 2 leave exactly a cyclic group of order two;
- 420 leave a free generator, and 10 leave two.

The two torsion cases are flat for **positive rational affine maps**, since an increasing affine map of finite order is the identity. They can fail after modular reduction in a group with involutions. Thus 494 banks suffice cleanly in the positive affine model. With one wrong yes/no face report, the exact **fixed** budget is **10 pentagons** (six banks achieve it); one erasure needs 7; one lie plus one erasure needs all 12; two lies are impossible even with all 12. For a fixed bank, tolerating e lies and s erasures in zero-versus-nonzero holonomy is precisely flatness after deleting any 2e+s faces: otherwise a nonflat assignment differs from the all-flat verdict on too few bits. This is not the [Petersen physical edge-XOR budget](https://github.com/eliottcassidy2000/math/blob/25d426f99f22e3451ff5675dfc35d10dc71e8b82/research/physical-edge-one-lie-petersen-and-platonic-cut-budgets.md); here each report checks the group-valued product around a whole face. Flatness protects registration, but the marked height comparison still certifies descent.

## Exact finite replays

The edge list below is the 5-cycle, radial matching and inner 5-star in cyclic coordinates. The first four outer edges and all radial edges give the gauge tree. The relators are words in the remaining six edges. Each elimination solves for a letter that occurs once in its relator and substitutes the exact inverse word; free/cyclic reduction preserves the presentation. This is a group calculation, not an inference from a rational rank.

```js
const inv=w=>w.slice().reverse().map(x=>-x);
function reduce(w){let a=[];for(const x of w){if(a.at(-1)===-x)a.pop();else a.push(x);}while(a.length>1&&a[0]===-a.at(-1)){a.shift();a.pop();}return a}
function peel(W){
 let a=W.map(reduce),n=6;
 while(true){let flag=false;
  for(let i=0;i<a.length&&!flag;i++)for(let j=0;j<a[i].length;j++){
   const x=a[i][j],v=Math.abs(x);if(a[i].filter(k=>Math.abs(k)===v).length!==1)continue;
   const tail=[...a[i].slice(j+1),...a[i].slice(0,j)],rep=x>0?inv(tail):tail;
   a=a.filter((_,k)=>k!==i).map(w=>reduce(w.flatMap(t=>t===v?rep:t===-v?inv(rep):[t])));flag=true;n--;break;
  }
  if(!flag)return {n,a:a.filter(w=>w.length)};
 }
}
const E=[];
for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
const edge=(a,b)=>E.findIndex(([u,v])=>u===a&&v===b||u===b&&v===a);
let P=[];
for(let a=0;a<10;a++){
 function dfs(s){if(s.length===5){if(s[1]<s[4]&&edge(s[4],a)>=0)P.push(s);return;}
  for(let b=a+1;b<10;b++)if(!s.includes(b)&&edge(s.at(-1),b)>=0)dfs([...s,b]);}
 dfs([a]);
}
const co=[2,5,8,11,12,14];
const W=P.map(p=>p.flatMap((u,j)=>{const v=p[(j+1)%5],i=co.indexOf(edge(u,v));return i<0?[]:[(i+1)*(E[co[i]][0]===u?1:-1)];}));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const F=[],hist={};
for(let mask=0;mask<4096;mask++){
 const r=peel(W.filter((_,i)=>mask>>i&1));
 const torsion=r.n===1&&r.a.length&&r.a.every(w=>w.length===2&&w[0]===w[1]&&Math.abs(w[0])===Math.abs(r.a[0][0]));
 if(r.a.length&&!torsion)throw ["unresolved group",mask];
 F[mask]=r.n===0||Boolean(torsion);
 if(pc(mask)===6){const key=r.n+":"+Boolean(torsion);hist[key]=(hist[key]??0)+1;}
}
for(const [k,n] of [["0:false",492],["1:true",2],["1:false",420],["2:false",10]])if(hist[k]!==n)throw hist;
for(const [erasures,want,count] of [[0,6,494],[1,7,12],[2,10,6],[3,12,1],[4,99,0]]){
 let best=99,N=0;
 for(let mask=0;mask<4096;mask++){const n=pc(mask);if(n>best||n<6+erasures)continue;
  let ok=true;for(let s=mask;;s=(s-1)&mask){
   if(pc(s)===n-erasures&&!F[s]){ok=false;break;}if(!s)break;}
  if(ok){if(n<best){best=n;N=0;}N++;}
 }if(best!==want||N!==count)throw [erasures,best,N];
}
```

```js

let P3=1n,C=0n,H=1n,maxBound=0n,record=0;
for(let q=1;q<=16384;q++){
 C=3n*C+H;P3*=3n;H=1n<<BigInt(P3.toString(2).length-1);
 const t=C/(2n*H-P3);if(t>maxBound){maxBound=t;record=q;}
}
if(maxBound!==206178386n||record!==15601||P3.toString(2).length!==25969)throw "envelope";
let cap=Number(maxBound), retired=0, leaves=0, max=0, qmax=0;
function tail(n,Y,A,B,j,q){
 let x=BigInt(Y),a=BigInt(A),b=BigInt(B);
 for(;q<=16384;){
  if(x&1n){x=3n*x+1n;a*=3n;q++;if(q>16384)return;}
  x/=2n;b*=2n;j++;
  if(b>a){if(x>=BigInt(n))throw ["tail",n,q,j,String(x)];max=Math.max(j,max);qmax=Math.max(qmax,q);return;}
 }
}
function go(r,y,a,b,j,q){
 if(b>cap){leaves++; tail(r,y,a,b,j,q);return;}
 const B=2*b;
 for(let u=0;u<2;u++){
  const R=r+b*u,Y=y+a*u;
  if(R>cap)continue;
  const odd=Y%2,A=odd?3*a:a,Z=odd?(3*Y+1)/2:Y/2,Q=q+odd;
  if(B>A){if(Z>=R)throw ["tree",R,Q,j+1,Z];retired++;}
  else go(R,Z,A,B,j+1,Q);
 }
}
// n ≡ 3 mod 4; shortcut maps n to (3n+1)/2 on the first two steps.
go(3,8,9,4,2,2);
if([retired,leaves,max,qmax].join()!=="502522,2707007,376,237")throw "tree";

```

In the trie, before handing off to BigInt, the first segment is at most 28 shortcut steps and the cofactor is at most 3^28, so the intermediate representative heights and operations are within exact integer Number arithmetic (the affine bound is at most 2·3^28). Starting residues 1 mod 4 descend by step two for n>1, and even n descend immediately. The missing mathematical step is a mechanism forcing every marked positive address to cross the coefficient line, or supplying another independently verified lower target when this route stalls.
