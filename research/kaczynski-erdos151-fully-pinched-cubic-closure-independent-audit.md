# Independent audit: all fully pinched cubic components excluded
2026-12-22. Independently replayed [Weil's universal square-cluster catalogue](https://github.com/eliottcassidy2000/math/commit/fef85e721eec063bbeabbdad1c13ced8126997c2) with a bitset representation of the return chart, and [Shannon's singleton stub correction](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29c) with all four singleton collars. The original square-free proof then finishes the fully pinched cubic regime. This is NOT the general Erdős 151 proof: partial pinches and the rest of degree nine remain.

## Audit of finite closure and named capacity
The triangle-free graph closure was run by removing the bipartite constraint from the original independent [nine-shape generator](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d), retaining the unconditional four-square ladder exclusion. It closes at precisely ten shapes, adding the (8,12,4) cubic graph. The generator only appends a square across an edge; this covers all connected square clusters since cubic intersecting squares necessarily share an edge. The finite closure rather than a vertex-size cutoff is essential.

The independent bitset chart below repeats the original finite collar enumeration via its displayed collars() and cycles() functions. Why the conservative capacity is valid: for checked core edges and marked spokes all repeated closing labels come from actual squares in the cluster, fully named by the collar. Unknown remote stubs can be ordinary closing connectors only for a terminal at a remote endpoint; the nonsingleton test deliberately discards those returns. For the remaining fully named terminal pairs every potential connector is named by the induced collar. Thus the duplicate credit is exact, and the return-demand set cannot overcount one physical label. K4 and low page checks on only fully named sites cannot make a valid host fail.

All nine nonsingleton rows reproduced exactly, using a separate popcount implementation:
```
shape     collars  sewings   capacity  K4 free  pages
6:7:2            21    180224         3         3         0
7:9:3             7     77824         0         0         0
8:11:4            3     32768         0         0         0
8:12:6            1      4096        10         4         0
6:8:5             3      4096         4         0         0
6:9:9             1       512       512         2         2
8:10:3           32   1622016         0         0         0
8:12:4            1      4096         8         3         0
5:6:3             7      9728        24         6         0
```
The K3,3 two survivors are disposed of by the already proved distinct extra center adding a fourth page to a known three-page low edge.

### Independent low-level matching replay
Use the original collars() enumeration, with its marked count g.m and checked-prefix length g.safe. The following check replaces its chart function. It uses no external solver or floating-point tests.
```js
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function chart(E,m,safe){let n=1+Math.max(...E.flat()),N=E.length,A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});if(N>30)throw Error('bit capacity');let H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(j=>j!==i).reduce((x,j)=>x|(1<<j),0)),L=new Uint32Array(N),R=new Uint32Array(N),D=new Int8Array(N),G=new Uint32Array(m),msk=(1<<m)-1,cap=0,free=0,page=0;
let M=Array.from({length:m},(_,v)=>{let [u,w]=E[v],p=A[u].filter(x=>x!==v),q=A[w].filter(x=>x!==v);return Array.from({length:2},(_,b)=>{let a=new Int8Array(N).fill(-1);for(let k=0;k<2;k++){a[p[k]]=q[k^b];a[q[k^b]]=p[k]}return a})}), Hlist=E.slice(0,m).map(([u,v],i)=>[...A[u],...A[v]].filter(j=>j!==i));
for(let b=0;b<(1<<m);b++){L.fill(0);R.fill(0);D.fill(0);
 for(let v=0;v<m;v++){let [i,j,k,l]=Hlist[v],a=M[v][(b>>v)&1];for(let x of Hlist[v]){let y=a[x];L[x]|=1<<y;D[x]++}}
 for(let v=0;v<m;v++){let opp=M[v][1^((b>>v)&1)];for(let i of Hlist[v]){if(i>=m)continue;let f=opp[i];if(f<0||f>=m)continue;let x=M[f][(b>>f)&1][v];if(x<0||x>=m||i===x)continue;R[i]|=1<<x;R[x]|=1<<i}}
 let bad=false;for(let i=0;i<safe;i++)if(pop(R[i]&~(H[i]|L[i]))>1+D[i]-pop(L[i])){bad=true;break}if(bad)continue;cap++;
 for(let i=0;i<m;i++)G[i]=(H[i]|L[i]|R[i])&msk;
 for(let i=0;i<m&&!bad;i++)for(let j=i+1;j<m&&!bad;j++)if(G[i]&(1<<j)){let c=G[i]&G[j];for(let k=j+1;k<m;k++)if((c&(1<<k))&&(c&G[k])){bad=true;break}}
 if(bad)continue;free++;
 for(let i=0;i<m&&!bad;i++)for(let j=i+1;j<m;j++)if((G[i]&(1<<j))&&pop(G[i]&G[j])>((L[i]&(1<<j))?3:4)){bad=true;break}
 if(bad)continue;page++;
}return [cap,free,page]}
```

## Singleton all-collar audit
There are four literal induced exterior collars for a singleton square (same collar enumeration, m=8,9,9,10). Use the original independent chart with exterior stub returns enabled, checking capacity only at four core-square edge-sites. Their ordinary closing connectors are all marked. A stub's remote endpoint is not a named cluster vertex or its named neighbor, so it cannot alter high adjacency or create an omitted ordinary closing connector at those tested sites. Distinct stub edge-sites remain distinct even when the remote endpoints coincide. In the four collars, the number of matching words and capacity survivors is respectively 256→0, 512→0, 512→0, 1024→2. The last two both fail page caps on named sites (not on remote stubs); they are a direct independent corroboration of the earlier nonempty-neighbor-graph exclusion. Thus all four collars fail under an explicit same-replay test. No unresolved singleton phase.

The combined result closes an unbounded, fully pinched cubic subregime, not a bounded-order census. This is exactly the kind of finite charge-closure transfer sought: a compulsory physical neighborhood, a forbidden self-repeating ladder, finite closure of residual interfaces, and exact capacities on the remaining finite marked comparisons. For partial pinches, unknown ordinary low labels can genuinely appear at a private boundary; treat them using explicit receiver/emitter slots rather than silently borrowing the cubic budget.
