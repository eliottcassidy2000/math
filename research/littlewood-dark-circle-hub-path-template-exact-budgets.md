# Eleven marks need twenty fixed reads: a hub-path template certificate

Extend the [nine-mark structural reduction](./tournament-clock-nine-mark-unrestricted-fixed-bank-sixteen.md) and the [ten-mark exact bound](./riemann-dark-circle-ten-mark-exact-fixed-bank.md). **Eleven labeled sites require twenty fixed circle-distance reads in the worst case.** A 19-read bank cannot be universal, and the 20-edge wheel works. Instead of enumerating labeled graphs, this replay lists cubic path templates with a small set of higher-degree hubs.

## Complete template search

A universal graph is 3-vertex-connected, and every edge between degree-three vertices has exactly one common neighbor by the [grid obstruction](./littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md). A cubic vertex cannot have three cubic neighbors: the graph on those three neighbors would then have degree one at each vertex. Thus the cubic-induced components are paths, singletons or cycles. A cubic triangle is a two-row obstruction unless all three exterior neighbors coincide, in which case that one neighbor is a separator. In any longer cubic cycle the single hub adjacent to each vertex must be the same throughout; this is a wheel if no other vertices exist and a separator otherwise.

A nontrivial cubic path has a shared hub touching every vertex: edge by edge, the common hub agrees at each interior vertex, which has only one hub neighbor. Each endpoint has one extra hub neighbor. Those two neighbors must be distinct, or two hubs would separate the path; the same 3-connectivity rule makes an isolated cubic vertex attach to three distinct hubs. With at most two hubs the only possible universal graph is therefore the wheel. For at least three hubs, a path with k≥1 cubic vertices contributes k−1 internal edges and k+2 hub edges, totaling 2k+1. Its template is determined by its length, its shared hub and the unordered pair of endpoint hubs (reverse the path freely); for a singleton only the hub triple matters.

For a bank of m edges on n vertices, there are at most 2m−3n hubs by the degree sum. For each allowable hub count, the replay generates multisets of the cubic components above and chooses the leftover edges among the hubs. It keeps only actual hub degrees at least four. Every potentially universal graph occurs up to relabeling. It then finds a **two-row** ambiguity: enumerate bipartitions into rows, use connected components of the crossing graph as columns, and require at most two vertices on either row in each column. There is always such a witness in the following cases.

| n, m | Hub counts | Templates tested in that order | Without a two-row obstruction |
| --- | --- | --- | ---: |
| 10,17 | 3,4 | 3; 480 | 0 |
| 11,19 | 3,4,5 | 6; 2,652; 39,160 | 0 |

Templates need not be pairwise nonisomorphic. Counts smaller than m need not be tested because adding reads cannot destroy universality. The wheel upper bound uses a clean anchor star and comparisons around a cycle of the other marks; after deleting the possible antipode these comparisons remain connected.

```js
function solve(n,m){
 const full=(1<<n)-1;let R=[];
 function cut(a){for(let L=1;L<1<<(n-1);L++){let V=full,cc=0,ok=true;while(V&&ok){cc++;let q=V&-V;V^=q;let l=0,r=0;while(q){let b=q&-q,i=31-Math.clz32(b);q^=b;let w;if(b&L){if(++l>2){ok=false;break;}w=a[i]&V&~L;}else{if(++r>2){ok=false;break;}w=a[i]&V&L;}V^=w;q|=w;}}if(ok&&cc>1)return true;}return false;}
 for(let h=3;h<=2*m-3*n;h++){
 const A=Array(n).fill(0),D=Array(h).fill(0),U=[],E=[],L=n-h;
 for(let a=0;a<h;a++)for(let b=a+1;b<h;b++){E.push([a,b]);for(let c=b+1;c<h;c++)U.push([1,a,b,c]);}
 for(let k=2;k<=L;k++)for(let a=0;a<h;a++)for(let b=0;b<h;b++)for(let c=b+1;c<h;c++)if(a!==b&&a!==c)U.push([k,a,b,c]);
 let total=0,remaining=0;
 function toggle([a,b]){A[a]^=1<<b;A[b]^=1<<a;let j=A[a]>>b&1?1:-1;if(a<h)D[a]+=j;if(b<h)D[b]+=j;}
 function hub(i,k){if(k===0){if(D.some(x=>x<4))return;total++;if(!cut(A))remaining++;return;}for(let j=i;j<=E.length-k;j++){toggle(E[j]);hub(j+1,k-1);toggle(E[j]);}}
 function ps(v,start,k){if(v===n){hub(0,k);return;}if(!k)return;for(let j=start;j<U.length;j++){const [l,c,a,b]=U[j];if(v+l>n)break;let es=[[v,a],[v+l-1,b]];for(let i=0;i<l;i++){es.push([v+i,c]);if(i)es.push([v+i-1,v+i]);}es.forEach(toggle);ps(v+l,j,k-1);es.forEach(toggle);}}
 ps(h,0,m-2*L);R.push([h,total,remaining]);}
 return R;
}
for(const [n,m,want] of [
 [10,17,[[3,3,0],[4,480,0]]],
 [11,19,[[3,6,0],[4,2652,0],[5,39160,0]]]
]){
 const result=solve(n,m);
 if(JSON.stringify(result)!==JSON.stringify(want))throw Error("mismatch");
 console.log(n,m,result);
}
```

## Twelve marks: the exact budget is 22

To test 21 reads, choose a longest cubic path and give its center hub label 0 and its other endpoint hubs labels 1 and 2. At least one such relabeling exists for every relevant template, including a singleton if all paths are singletons. List that path first, and constrain every other path length by it. Prune a hub above the maximum possible degree `2m−3n−h+4`; also prune when the total degree deficit below four exceeds the sum of the remaining hub endpoint slots. With `v` vertices already installed and `k` remaining path-plus-hub-edge objects, the slot count is exactly `n−v+2k`. These checks can only reject an incomplete template that cannot reach the requisite degree profile.

At 12 marks and 21 reads, the hub counts 3,4,5,6 give **4; 1,179; 25,081; 120,606** normalized templates, or **146,870** in all. Every one admits a two-row ambiguity. The wheel therefore attains the sharp 22-read bound.

```js
function solve(n,m){
 const full=(1<<n)-1;let R=[];const pc=[0];for(let i=1;i<=full;i++)pc[i]=1+pc[i&(i-1)];const cuts=Array.from({length:(1<<(n-1))-1},(_,i)=>i+1).sort((a,b)=>Math.min(pc[a],n-pc[a])-Math.min(pc[b],n-pc[b]));
 function cut(a){for(const L of cuts){let V=full,cc=0,ok=true;while(V&&ok){cc++;let q=V&-V;V^=q;let l=0,r=0;while(q){let b=q&-q,i=31-Math.clz32(b);q^=b;let w;if(b&L){if(++l>2){ok=false;break;}w=a[i]&V&~L;}else{if(++r>2){ok=false;break;}w=a[i]&V&L;}V^=w;q|=w;}}if(ok&&cc>1)return true;}return false;}
 for(let h=3;h<=2*m-3*n;h++){
 const A=Array(n).fill(0),D=Array(h).fill(0),U=[],E=[],L=n-h;
 for(let a=0;a<h;a++)for(let b=a+1;b<h;b++){E.push([a,b]);for(let c=b+1;c<h;c++)U.push([1,a,b,c]);}
 for(let k=2;k<=L;k++)for(let a=0;a<h;a++)for(let b=0;b<h;b++)for(let c=b+1;c<h;c++)if(a!==b&&a!==c)U.push([k,a,b,c]);
 let total=0,remaining=0;const dmax=2*m-3*n-h+4;const exceeds=()=>D.some(x=>x>dmax),deficit=()=>D.reduce((v,x)=>v+Math.max(0,4-x),0);let longest=0;
 function toggle([a,b]){A[a]^=1<<b;A[b]^=1<<a;let j=A[a]>>b&1?1:-1;if(a<h)D[a]+=j;if(b<h)D[b]+=j;}
 function hub(i,k){if(exceeds()||deficit()>2*k)return;if(k===0){if(D.some(x=>x<4))return;total++;if(!cut(A))remaining++;return;}for(let j=i;j<=E.length-k;j++){toggle(E[j]);hub(j+1,k-1);toggle(E[j]);}}
 function ps(v,start,k){if(exceeds()||deficit()>n-v+2*k)return;if(v===n){hub(0,k);return;}if(!k)return;for(let j=start;j<U.length;j++){const [l,c,a,b]=U[j];if(v+l>n||l>longest)break;let es=[[v,a],[v+l-1,b]];for(let i=0;i<l;i++){es.push([v+i,c]);if(i)es.push([v+i-1,v+i]);}es.forEach(toggle);ps(v+l,j,k-1);es.forEach(toggle);}}
 for(longest=1;longest<=L;longest++){let es=[[h,1],[h+longest-1,2]];for(let i=0;i<longest;i++){es.push([h+i,0]);if(i)es.push([h+i-1,h+i]);}es.forEach(toggle);ps(h+longest,0,m-2*L-1);es.forEach(toggle);}
R.push([h,total,remaining]);}
 return R;
}
const R=solve(12,21);
if(JSON.stringify(R)!==JSON.stringify([[3,4,0],[4,1179,0],[5,25081,0],[6,120606,0]]))throw Error('mismatch');
console.log(R);
```
