# Large fibers without depletion: exact order-62 ceiling 627

The [size-five Schläfli result](https://github.com/eliottcassidy2000/math/blob/fb0c52826a24875ed8d80c66abd6ef463a34b525/research/erdos600-order62-size-five-fibers-exact-636.md) left size six and above open. In the same 27-line, page-local, cap-two lift of total order 62, **if every fiber has size at least two and some fiber has size at least six, the maximum is 627 edges**. This includes more than one large fiber. Empty or singleton fibers combined with a size-six-or-larger fiber are not ruled out here, nor any cross-page repair.

| Largest fiber | Profiles with that largest fiber at line 0 | Sharp edge maximum |
|---:|---:|---:|
| 6 | 23751 | 627 |
| 7 | 3276 | 618 |
| 8 | 351 | 610 |
| 9 | 26 | 595 |
| 10 | 1 | 580 |

The total increment over two copies of every vertex is 8, so no fiber exceeds 10. Move one largest fiber to line 0 by transitivity. For reproducibility, in the double-six indexing the following map preserves adjacency and sends 0 to a pair vertex:
```
[17,13,12,3,4,5,6,7,8,26,25,24,2,1,14,15,16,0,18,19,20,21,22,23,11,10,9].
```
Simultaneous permutations of the six indices and swapping the two sixes then show all 27 vertices lie in that orbit. Assign the remaining increment (10-b) as a bounded weak composition on the other 26 lines and sum the optimal local scores on the 45 pages. Each page optimization is independent: any triangle in the lift projects to a triangle of the host, and each host edge lies in exactly one host triangle.

The 627 witness has size six at 0 and size four at lines 11 and 16 (the three lines form a page), and size two everywhere else. The page histogram is (32·222+8·224+4·226+1·446) with respective scores 12,16,18,43. The assembled graph has **132 edges in one triangle and 495 in two**. In particular it is two size-fours on the *same* page as the heavy fiber that beat the simpler restriction to only size-two/three on all other lines (626 at largest size six).

## Replay

Use the `local` and `schlafli` routines from the [pinned exact page enumeration](https://github.com/eliottcassidy2000/math/blob/fb0c52826a24875ed8d80c66abd6ef463a34b525/research/erdos600-order62-size-five-fibers-exact-636.md). The local recursion enumerates one bipartite board up to row/column permutations and covers its edges with induced links, each with all degrees 1 or 2. Every requested page type here has its first two sizes' product at most 16, so the bitboard representation is exact. Known page scores through 5 are cached in the overall profile scan; larger ones are computed by the same routine. To replay the result, run the following after defining those two routines.

```js
const output=console.log;

const {tri}=schlafli();
const old={"222":12,"223":14,"224":16,"225":17,"233":17,"234":20,"235":22,"244":24,"245":26,"255":30,"333":21,"334":25,"335":28,"344":30,"345":32,"444":36};
const cache=new Map;
function lookup(i,j,k){const a=[i,j,k].sort((x,y)=>x-y),s=a.join(",");if(!cache.has(s))cache.set(s,old[a.join("")]??local(...a).best);return cache.get(s);}
for(let b=6;b<=10;b++){
 const v=Array(27).fill(2);v[0]=b;let best=0,ways=0,tested=0,witness=null,hist=null;
 function f(i,k){if(i===27||k===0){if(k)return;tested++;let total=0,H={};for(let t of tri){const a=t.map(z=>v[z]).sort((x,y)=>x-y);total+=lookup(...a);H[a.join("")]=(H[a.join("")]??0)+1;}if(total>best){best=total;ways=1;witness=v.slice();hist=H;}else if(total===best)ways++;return;}
 for(let q=0;q<=Math.min(k,b-2);q++){v[i]=2+q;f(i+1,k-q);v[i]=2;}
 }
 f(1,10-b);output({b,best,ways,tested,witness,hist});
}
output([...cache.entries()]);

```

And build and check every edge of the winning lift (run separately):

```js
const output=console.log;

const {tri}=schlafli(),sz=Array(27).fill(2);sz[0]=6;sz[11]=sz[16]=4;let n=0;
const ix=sz.map(s=>{const x=n;n+=s;return x;}),A=Array.from({length:n},()=>new Uint8Array(n)),M=new Map;
for(const t of tri){const [u,v,w]=t.slice().sort((a,b)=>sz[a]-sz[b]),a=sz[u],b=sz[v],c=sz[w],s=[a,b,c].join(",");if(!M.has(s))M.set(s,local(a,b,c).W);const {row,seq}=M.get(s);for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(row[i]>>j&1)A[ix[u]+i][ix[v]+j]=A[ix[v]+j][ix[u]+i]=1;
 for(let l=0;l<seq.length;l++){const[x,y]=seq[l];for(let i=0;i<a;i++)if(x>>i&1)A[ix[u]+i][ix[w]+l]=A[ix[w]+l][ix[u]+i]=1;for(let j=0;j<b;j++)if(y>>j&1)A[ix[v]+j][ix[w]+l]=A[ix[w]+l][ix[v]+j]=1;}}
let counts=[0,0,0];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){let v=0;for(let k=0;k<n;k++)v+=A[i][k]*A[j][k];if(v<1||v>2)throw Error("cap");counts[v]++;}
output({n,counts,masks:[...M.entries()]});

```

The structural distinction resembles the [named seam vs. size-spectrum obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/c8562de89788b34f2a4708e55397170228f3bde2/concepts/guarded-computation/singleton-clock-homometric-two-cut-decks.md): knowing the three thickened sizes is not enough; having all three on a single page changes the answer. The [global density vs book ledger](https://www.erdosproblems.com/600) remains a separate problem.
