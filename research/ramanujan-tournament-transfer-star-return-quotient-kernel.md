# A star-return quotient preserves the named singular transfer kernel

The [single extreme back-arc cancellation](https://github.com/eliottcassidy2000/math/blob/aa58417fd820bb060160b65990ac56c7f378084a/research/ramanujan-tournament-transfer-singular-strong-backarc-family.md) extends to arbitrarily complicated ordinal exterior modules and a whole return-star, rather than just a single reversed arc. This is a partial answer to the [module substitution program](https://github.com/eliottcassidy2000/each-problem/commit/5b9b82d6bf8790462920e01362ad82710bc42140); no claim for every quotient is made.

Take arbitrary nonempty tournament P, arbitrary tournament S (possibly empty), and the six-site singular founder F. Start with
 P → {p'} → F → S → {q'} → {q}
as an ordinal sum. Reverse **any nonempty set** of arcs q→v for v in P (i.e., reverse the original v→q). Leave q'→q and p'→q unchanged. If q reaches every vertex of P within P from its marked targets (in particular if all vertices are targets), the new board is strongly connected. There can be arbitrarily many backward arcs, but any pair of disjoint Hamilton cut paths can use at most one of them because all share q.

## Exact core block formula
For core endpoints a,b, including the diagonal, the new transfer block is
 M_new|F = (−1)^(|P|+1) H(P)H(S) M(F),
with H(empty)=1. If neither cut path uses a backward arc, P and p' are forced onto the left and S,q',q onto the right. Their local Hamilton paths contribute H(P)H(S), and the sign counts |P|+1 extra left vertices.

If the left path uses q→v, toggle q' between its position just before q and the right path's terminal suffix. The vertex q' is a universal sink in the exterior except q, so inserting/removing it preserves the required arcs. It cannot occur elsewhere in the left path because the only edge backward from q' or beyond the suffix is via q, which is used exactly once. The right path cannot use another return arc. The toggle changes the cut sign. If the right path uses q→v, toggle p' between the left path's initial prefix and right path's post-return prefix. Since all P points beat p', and p' beats F and the suffix, its placement/removal at the end of either prefix is valid; the rightward back arc never targets p'. Again this cancels. The path argument applies also when the two paths share the core endpoint a=b.

The order-three founder action fixes all exterior vertices and cycles the last founder triple. Therefore every exterior row is constant on that triple. The two named zero-sum vectors supported there still annihilate the whole matrix. In particular arbitrary strong modules can be placed in P or S, and arbitrarily many arcs can return into P, without changing the two certified null directions. The founder stays a module, so a genuinely module-prime larger singular example remains open. The condition that all returns share q is important: multiple vertex-disjoint returns allow multiple visits and the single-toggle proof no longer applies.

## Exact check
This reuses the signed endpoint subset recurrence and fraction-free rank routine. For |P|=1,2 and |S|=0,1,2, all internal orientations and all nonempty return-target subsets yield 28 cases, all retaining the named kernel. Every strong case in this bank has nullity exactly two.
```js
function mat(a){const n=a.length,N=1<<n;const E=Array.from({length:n},()=>new Float64Array(N)),B=Array.from({length:n},()=>new Float64Array(N));for(let i=0;i<n;i++)E[i][1<<i]=B[i][1<<i]=1;for(let s=1;s<N;s++){if(!(s&(s-1)))continue;for(let u=s;u;u&=u-1){const i=31-Math.clz32(u&-u),r=s^(1<<i);for(let v=r;v;v&=v-1){const j=31-Math.clz32(v&-v);if(a[j][i])E[i][s]+=E[j][r];else B[i][s]+=B[j][r];}}}
return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{const s=(N-1)&~((1<<i)|(1<<j));let z=0;for(let u=s;;u=(u-1)&s){const r=s^u;let p=0;for(let k=u;k;k&=k-1)p^=1;z+=(p?-1:1)*E[i][u|1<<i]*B[j][r|1<<j];if(!u)break}return z}));}
function rank(A){A=A.map(r=>r.map(x=>BigInt(x)));const n=A.length;let r=0,d=1n;for(let i=0;i<n;i++){let j=r;while(j<n&&!A[j][i])j++;if(j===n)continue;[A[r],A[j]]=[A[j],A[r]];for(j=r+1;j<n;j++){for(let k=i+1;k<n;k++){let x=A[j][k]*A[r][i]-A[j][i]*A[r][k];if(x%d)throw Error("division");A[j][k]=x/d}A[j][i]=0n;}d=A[r][i];r++;}return r}
function board(ms,rev){let a=Array.from({length:9},()=>Array(9).fill(0));for(let k=0;k<3;k++)for(let i=0;i<3;i++){let u=3*k+i,v=3*k+(i+1)%3,s=rev>>k&1;a[u][v]=1-s;a[v][u]=s;}let t=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let m=ms[t++];for(let x=0;x<3;x++)for(let y=0;y<3;y++){let b=m>>((y-x+3)%3)&1;a[3*i+x][3*j+y]=b;a[3*j+y][3*i+x]=1-b}}return a}
function reach(a){for(let d=0;d<2;d++){let S=new Set([0]);for(const x of S)for(let y=0;y<a.length;y++)if((d?a[y][x]:a[x][y]))S.add(y);if(S.size!==a.length)return false}return true}
function module(a){let N=1<<a.length;for(let s=1;s<N-1;s++){if(!(s&(s-1)))continue;let ok=true;for(let x=0;x<a.length;x++)if(!(s>>x&1)){let v=-1;for(let y=0;y<a.length;y++)if(s>>y&1){if(v===-1)v=a[x][y];else if(v!==a[x][y]){ok=false;break}}if(!ok)break}if(ok)return s}return 0}

let checks=0,rankSet=new Set();for(let l=1;l<=2;l++)for(let r=0;r<=2;r++)for(let mask=0;mask<(1<<(l*(l-1)/2+r*(r-1)/2));mask++)for(let ret=1;ret<1<<l;ret++){
let a0=l+1,n=l+r+9,a=Array.from({length:n},()=>Array(n).fill(0));let bit=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let b=1;
if(j<l||(i>=a0+6&&j<n-2))b=mask>>bit++&1;
if(i>=a0&&j<a0+6){let x=i-a0,y=j-a0;b=8850>>(x*5-x*(x-1)/2+y-x-1)&1;}
if(i<l&&j===n-1&&ret>>i&1)b=0;
a[i][j]=b;a[j][i]=1-b;
}
let M=mat(a);if(M.some(row=>row[a0+3]!==row[a0+4]||row[a0+3]!==row[a0+5]))throw Error([l,r,mask,ret]);if(reach(a))rankSet.add(n-rank(M));checks++;
}
if(checks!==28||String([...rankSet])!=='2')throw Error('census')
```

Archive lenses: [strong singular back-arc guards](https://github.com/eliottcassidy2000/math/blob/aa58417fd820bb060160b65990ac56c7f378084a/research/ramanujan-tournament-transfer-singular-strong-backarc-family.md) provide the named sign cancellation; [flip-rank criticality](https://github.com/eliottcassidy2000/math/commit/2fb49f36b6b176316215a00c54f43a447d417e76) retains the precise rank carrier; [connected bipartite incidence](https://github.com/eliottcassidy2000/math/commit/d5bfb4c10ef1f2da33b341f7b3294104e25ebb80) motivates tracking the shared return-tail rather than only the count of altered arcs. The next quotient test is two disjoint return arcs, where the guards would need to cancel every possible allocation of additional return traversals, not just the one-return terms.
