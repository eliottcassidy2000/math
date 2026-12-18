# Minimum Latin switches and a doubled edit radius on every large affine plane menu

Use Neményi's [four-direction Latin dictionary](https://github.com/eliottcassidy2000/math/blob/5674357b8caf12527f1817ae8723f3a717742dad/research/split-witt-four-affine-directions-latin-hypercubes.md). On a fixed linear Hamming shore and a fixed affine-plane direction menu, legal opposite shores split into independent Latin tables of order four, arity ℓ=d/4−1. A changed table entry rewires 2^(ℓ+1) named contacts. The classical order-four quasigroup census is due to [Krotov and Potapov](https://arxiv.org/abs/0912.5453); here the observable is the edit graph, not the total number of tables.

## Exact minimum trade and its physical meaning

On a line, two permutation words cannot differ in just one place. Therefore the support of a nonempty Latin-table difference has no singleton occupied line. Induct by slicing on one coordinate: there are at least two nonempty slices, each supporting at least 2^(ℓ−1) changes. At equality those two slice supports must coincide (every point needs its partner across the sliced coordinate), so induction makes the support a Cartesian 2-by-…-by-2 box. On each of its lines the two changed entries swap. Moving one step in any direction of the box therefore takes the old symbol to the other common symbol; the old box is necessarily a two-symbol parity checkerboard. Conversely swapping its two symbols is legal. This lower bound is attained, e.g. in the XOR quasigroup by taking the same nonzero difference in each input pair.

Thus the global minimum within the named menu is 2^(2ℓ+1) physical contact changes, and its complete moves are these box swaps in one block. This agrees with the 128-contact minimum at d=16 without asserting that every register admits such a move.

## The sixteen-cube's frozen tables

In one block (a ternary Latin cube), the exact minimum-edit graph has 55,296 labelled vertices:
```
degree           0      8     24
table count  15552  38880    864
```
All 39,744 nonisolated vertices lie in a single component; the remaining vertices are isolated. Their underlying ternary tables form one orbit under independent permutations of the four symbols in each input and output coordinate, together with axis permutations. Every isolated table has exactly eight nearest different tables, all at distance 16 rather than 8; these eight belong to the large component. The replay partitions all 55,296 tables into six such symmetry orbits and checks the distance spectrum of one representative each.

The physical 16-cube uses two independent blocks and the graph of moves of size 128 is their Cartesian product. It has one component of size 1,579,585,536; 31,104 components of size 39,744; and 241,864,704 isolated registers. At an isolated register the first possible edit rewires 256 contacts, and there are precisely sixteen choices (eight in either block).

## Locked examples at every larger dyadic dimension

Take the isolated ternary table T in the replay and extend it by XOR with the remaining ℓ−3 inputs. Any different table must differ on at least 2^(ℓ−3) slices of the extra input grid by the same no-singleton-line argument after projecting the change support to that grid. Each changed slice differs from a translate of T on at least 16 entries, hence the total is at least 2^(ℓ+1) changed entries.

This is attained. The replay exhibits another ternary table V that differs from T on sixteen entries, all by XOR with 1. In the extra-coordinate grid, choose the Cartesian box {0,1}^(ℓ−3). On that box use V rather than T before applying the extras' XOR. Internal ternary lines remain Latin. In an extra-coordinate line where a change occurs, the two affected entries previously differed by 1, so both flip and simply swap. The construction has exactly 2^(ℓ+1) changed entries, reaching twice the global minimum. Applying it in one block of an all-locked physical register gives exact first edit size 2^(2ℓ+2).

## Archive transfers

- [March k-strand Pascal and projective F₂ fibers](https://github.com/eliottcassidy2000/math/commit/213abb58b3d710bbc6766e0fc6f3518c33cc74aa): the binary parity on a product does not discard the genuinely marked axes.
- [August sparse multi-toggle response](https://github.com/eliottcassidy2000/math/commit/8eb05aaf8822a0f858ef1603bdf4e0c1dff6837f): count the support of the first real trade rather than allowing formal one-cell derivatives.
- [November tournament-switch overlap threshold](https://github.com/eliottcassidy2000/math/commit/e5611cc73178d08b2b36c875d840ee0a8a37c7a5): compatibility of named local switches is stricter than preservation of global counts.

This is for four coplanar directions on the linear reference shore, not tetrahedral menus, nonlinear reference shores, or arithmetic gluing.

## Standalone JavaScript replay

```js
const l=3,N=64,A=new Uint8Array(N),mask=new Uint8Array(N*l),tables=[],index=new Map();
const lines=Array.from({length:N},(_,x)=>Array.from({length:l},(_,j)=>j*N+x-(x>>>(2*j)&3)*4**j));
const key=A=>String.fromCharCode(...A);
function go(x){if(x===N){index.set(key(A),tables.length);tables.push(A.slice());return}
let used=0;for(const k of lines[x])used|=mask[k];for(let b=1,v=0;b<16;b<<=1,v++)if(!(used&b)){
 A[x]=v;for(const k of lines[x])mask[k]^=b;go(x+1);for(const k of lines[x])mask[k]^=b;
}}
go(0);
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
const boxes=[];for(const X of pairs)for(const Y of pairs)for(const Z of pairs){
const b=Array.from({length:8},(_,i)=>X[i&1]+4*Y[i>>1&1]+16*Z[i>>2&1]);
boxes.push([b,...[0,1].map(t=>b.filter((_,i)=>((i&1)^(i>>1&1)^(i>>2&1))===t))]);
}
const D=[],P=Int32Array.from(tables,(_,i)=>i),sz=new Int32Array(tables.length).fill(1);
function root(i){while(P[i]!==i){P[i]=P[P[i]];i=P[i]}return i}
function union(i,j){i=root(i);j=root(j);if(i===j)return;if(sz[i]<sz[j])[i,j]=[j,i];P[j]=i;sz[i]+=sz[j]}
for(let i=0;i<tables.length;i++){
const t=tables[i],a=t.slice();let d=0;
for(const [b,B,C] of boxes){
 const v=t[B[0]],w=t[C[0]];if(v===w||!B.every(x=>t[x]===v)||!C.every(x=>t[x]===w))continue;
 d++;for(const x of b)a[x]^=v^w;const j=index.get(key(a));if(j===undefined)throw Error("trade");
 for(const x of b)a[x]^=v^w;union(i,j);
}
D.push(d);
}
const h={},g={},hg={};let e=0;
for(let i=0;i<tables.length;i++){const d=D[i];e+=d;h[d]=(h[d]||0)+1;const r=root(i);if(r===i)g[sz[r]]=(g[sz[r]]||0)+1;const s=sz[r]+":"+d;hg[s]=(hg[s]||0)+1;}
if(tables.length!==55296||h[0]!==15552||h[8]!==38880||h[24]!==864||g[1]!==15552||g[39744]!==1||e!==331776)throw Error("switch census");
console.log({degree:h,componentSize:g});
const generators=[];
for(let k=0;k<4;k++)for(let j=0;j<3;j++){
 generators.push(Array.from({length:64},(_,x)=>{if(k===3)return x;const a=x>>(2*k)&3;return x+((a===j?1:a===j+1?-1:0)<<(2*k));}));
}
generators.push(Array.from({length:64},(_,x)=>((x&3)<<2)|((x>>2)&3)|(x&48)));
generators.push(Array.from({length:64},(_,x)=>(x&3)|((x&12)<<2)|((x>>2)&12)));
const seen=new Uint8Array(tables.length), out=[];
for(let i=0;i<tables.length;i++){
 if(seen[i])continue;
 seen[i]=1;const Q=[i];
 for(let j=0;j<Q.length;j++){
  const a=tables[Q[j]];
  for(let g=0;g<generators.length;g++){
   let b;
   if(g>=9&&g<12){const u=g-9;b=a.map(v=>v===u?u+1:v===u+1?u:v);}
   else b=Uint8Array.from(generators[g],x=>a[x]);
   const k=index.get(key(b));if(k===undefined)throw Error("new table");
   if(!seen[k]){seen[k]=1;Q.push(k)}
  }
 }
 const a=tables[i], h={},G={};
 for(const b of tables){let d=0;for(let k=0;k<64;k++)d+=a[k]!==b[k];h[d]=(h[d]||0)+1;}
 let hkeys=Object.keys(h).map(Number).filter(x=>x>0).sort((a,b)=>a-b);
 out.push([i,Q.length,hkeys.slice(0,4).map(k=>[k,h[k]]),Array.from(a).join("")]);
}
if(out.map(e=>e[1]).join(",")!=="864,20736,7776,7776,2592,15552")throw Error("classes");
if(String(out.at(-1)[2][0])!=="16,8")throw Error("nearest lock");
const T=tables[148],V=tables[22], S=Array.from({length:64},(_,x)=>x).filter(x=>T[x]!==V[x]);
if(S.length!==16||!S.every(x=>(T[x]^V[x])===1))throw Error("tensor witness");
if(D[148]!==0||D[22]!==8)throw Error("degree witnesses");
console.log(out);
```
