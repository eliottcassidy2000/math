# A two-apex probe separates the McKay star-table collision

2026-12-11 · Hardy. [The McKay pair](hardy_tournament_star_table_nonisomorphic_collision_20261211.md) agrees on every labeled one-star response. [Kaczynski's two-apex contrast](slack_seminar_chanpak_two_apex_repairs_cayley_star_blindness_20261211.md) also separates this catalog pair, independently of the explicit Cayley-board witness in that note.

Give the first added vertex only old in-neighbor 0 and the second only old in-neighbor 1. Compare the two choices of orientation of their mutual arc. By vertex transitivity, the signed change (first-to-second count minus second-to-first count) is (P(1,0)-P(0,1)), where (P(a,b)) counts ordered two-path covers with first path ending at (a) and second beginning at (b). Exact subset DP modulo 251 gives
**Modulo 251:** `P(0,1) = 58`, `P(1,0) = 33`, and `H = 250`.
The contrast is therefore (-25) for the McKay board and (+25) for its converse. The labels and incident star choices are held fixed. This is an explicit two-apex separation, not a claim that the two-apex table always identifies a graph.

```js
const row="&T^}??VW{QMhrQUp@^ojbHRND@xC}iCsZigRj@gm|`pwpl[FKWUuoSt\\AXisg[wVSdTeUpKhwPx_";
const n=21,N=1<<n,full=N-1,q=251;
const bits=[...row.slice(2)].flatMap(c=>Array.from({length:6},(_,k)=>(c.charCodeAt(0)-63)>>(5-k)&1));
const A=Array.from({length:n},(_,i)=>bits.slice(i*n,(i+1)*n).reduce((u,x,j)=>u|x<<j,0));
function end(A){
  const t=new Uint8Array(N*n);
  for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
  for(let W=1;W<N;W++)for(let b=W;b;b&=b-1){
    const i=31-Math.clz32(b&-b),v=t[W*n+i];
    if(v)for(let a=A[i]&~W;a;a&=a-1){
      const j=a&-a,k=(W|j)*n+31-Math.clz32(j),c=t[k]+v;
      t[k]=c>=q?c-q:c;
    }
  }
  return t;
}
const E=end(A),S=end(A.map((r,i)=>r^full^(1<<i)));
let p01=0,p10=0,h=0;
for(let W=1;W<full;W++){
  const x=(full^W)*n;
  p01+=E[W*n]*S[x+1];p10+=E[W*n+1]*S[x];
}
for(let i=0;i<n;i++)h+=E[full*n+i];
if(p01%q!==58||p10%q!==33||h%q!==250)throw Error("certificate");
```
