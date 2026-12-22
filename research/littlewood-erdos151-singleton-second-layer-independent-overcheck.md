# Singleton square: second-neighbor overcheck of all three first-collar rim phases

2026-12-22. The [short exterior-stub proof](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a) suffices to exclude the last singleton square. This independent larger check corroborates it without any page saturation filter on the first collar.

Rim vertices 0..3 have independent distinct outside neighbors 4..7 (all other first collars failed). Each outside neighbor has exactly two edges to a second-layer endpoint. Group each distinct second-layer vertex by the nonempty subset of {0,1,2,3} of its outside neighbors (at most three). Repetitions of subsets are allowed. Every coordinate has sum two. There are 124 multisets, hence 507,904 sewings of the remaining 12 marked bits for EACH original surviving rim phase 5,10,15. This gives 1,523,712 trials. All fail the novel-neighbor cap: 1,352,864 at rim edge 01 and 170,848 at rim edge 12. The chart keeps all 16 known terminal sites plus distinct remote stubs for the low lists, but needs no edges between second-layer vertices. For capacity at original eight sites, all potential low connectors to their endpoints are known and all duplicate low marks arise inside the existing square (spokes belong to no square). When tested endpoints are named, remote stub aliasing cannot change the comparison. Any edge between second-layer vertices could identify two stubs, but could not duplicate a low arm at an original site without a square there; the only possible square through each original site is already inside the original square.

This finite overcheck is not needed for the proof of the [fully pinched exclusion](https://github.com/eliottcassidy2000/math/commit/6e2504608dee27937529fa3909d94b2eee458e50), and the general #151 target remains open.

```js
function test(){
const B=[];function rec(a,lo,w){if(a.every(x=>x===0)){B.push(w);return}for(let b=lo;b<15;b++){let c=a.map((x,i)=>x-((b>>i)&1));if(c.every(x=>x>=0))rec(c,b,[...w,b])}}rec([2,2,2,2],1,[]);
const pc=x=>{x=x>>>0;x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24};
let stats={5:0,10:0,15:0},reject=Array(8).fill(0),hist={},witness=[];
for(let w of B){let E=[[0,1],[1,2],[2,3],[3,0],[0,4],[1,5],[2,6],[3,7]];
w.forEach((b,i)=>{for(let k=0;k<4;k++)if((b>>k)&1)E.push([4+k,8+i])});let m=16,n=8+w.length,ext=n;
let A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
for(let v=8;v<n;v++)while(A[v].length<3){A[v].push(E.length);E.push([v,ext++]);}
let N=E.length,hi=Array(m).fill(0),hs=Array.from({length:m},()=>[]),M=[],O=[];
for(let e=0;e<m;e++){let[u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);let C=[0,1].map(z=>{let MM=Array(N).fill(-1),OO=Array(N).fill(-1);for(let k=0;k<2;k++){let a=p[k],b=q[k^z],c=q[k^1^z];MM[a]=b;MM[b]=a;OO[a]=c;OO[c]=a}return [MM,OO]});M[e]=[C[0][0],C[1][0]];O[e]=[C[0][1],C[1][1]];for(let a of [...p,...q])if(a<m){hi[e]|=1<<a;hs[e].push(a)}}
for(let core of [5,10,15])for(let b=0;b<4096;b++){let bits=core+16*b,L=Array(8).fill(0),R=Array(8).fill(0),D=Array(8).fill(0);for(let i=0;i<8;i++){for(let c of hs[i]){let x=M[c][(bits>>c)&1][i];L[i]|=1<<x}D[i]=4-pc(L[i]);}
for(let i=0;i<m;i++)for(let c of hs[i]){let f=O[c][(bits>>c)&1][i];if(f>=m)continue;let x=M[f][(bits>>f)&1][c];if(x>=m||x===i)continue;if(i<8&&!(hi[i]&(1<<x))&&!(L[i]&(1<<x)))R[i]|=1<<x;if(x<8&&!(hi[x]&(1<<i))&&!(L[x]&(1<<i)))R[x]|=1<<i;}
let bad=R.findIndex((z,i)=>pc(z)>1+D[i]);if(bad>=0){reject[bad]++;continue}stats[core]++;if(witness.length<10)witness.push({w,bits,L,R,D});
}}return {banks:B.length,stats,reject,witness};}
console.log(test());
```
