# Carries break a general repunit-square rigidity law

Let R_k be the k-digit repunit and let k be prime to 3. If x and R_k²x both have late 6/7-only tapes, subtract 2/3 from their fractions at a common late shift (R_k²≡1 mod 3). The binary tapes are related by the triangular stencil 1,2,...,k,...,2,1 and ordinary decimal carries. This tests Hadamard's proposed extension of the carry-free integer energy (44bc59a).

At k=5 two return walks based at state 124 have binary input words 10010 and 1001010001100010. Repeating them 16 and 5 times respectively produces two distinct 80-bit blocks (they first differ at zero-based index 8). Arbitrary concatenations are valid along both tapes by telescoping the carry relation. Non-eventually-periodic block choices give irrational x. Thus k=4 rigidity does not extend even to the next repunit square.

At k=8, in contrast, the carry graph has exactly 128 cyclic states, none permitting a live exit. They correspond to the 128 binary period-dividing-seven words. To verify that all 128 are present, let z have a seven-periodic binary decimal of weight w. The sum of seven shifts is w/9 modulo 1. Thus R_8 z ≡ z+w/9 and R_8² z ≡ z+(R_8+1)w/9 ≡ z modulo 1. These words distinguish the cyclic states by their bit registers. Consequently eventual period dividing seven is both necessary and sufficient for the joint tail test at k=8.

Replay: a state stores 2k−2 bits and its left carry. The right carry is read from the desired output digit; both carries are bounded by floor(k²/9) using the geometric tail bound. The graph checks each arc exactly.

```js
function graph(k){
const w=Array.from({length:2*k-1},(_,j)=>k-Math.abs(j-k+1)), V=1<<(w.length-1), B=1+Math.floor(k*k/9), G=new Map();
for(let v=0;v<V;v++){
 let s=0;for(let j=0;j<w.length-1;j++)if(v>>j&1)s+=w[j];
 for(let l=0;l<B;l++)for(let b=0;b<2;b++)for(let d=0;d<=1;d++){
  const r=10*l+d-s-b;if(r<0||r>=B)continue;
  const i=v*B+l,j=((v>>1)|(b<<(w.length-2)))*B+r;
  if(!G.has(i))G.set(i,[]);G.get(i).push(j);
 }
}
let L=new Set(G.keys());
for(;;){const N=new Set([...L].filter(i=>G.get(i).some(j=>L.has(j))));if(N.size===L.size)break;L=N;}
function walk(i,j){
 const seen=new Set([i]),q=[i],par=new Map;
 for(let z=0;z<q.length;z++)for(let p of G.get(q[z])??[]){
  if(p===j){let a=[p],s=q[z];while(s!==i){a.push(s);s=par.get(s);}a.push(i);return a.reverse();}
  if(L.has(p)&&!seen.has(p)){seen.add(p);q.push(p);par.set(p,q[z]);}
 }
}
const R=new Map();
for(const i of L){const rr=G.get(i).filter(j=>L.has(j)&&walk(j,i));if(rr.length)R.set(i,rr);}
let branch=[...R].filter(([i,row])=>row.length>1);
let loops=branch.slice(0,1).map(([i,r])=>r.map(j=>[i,...walk(j,i).slice(0,-1)].map(s=>Math.floor(s/B)&1).join("")));
return {k,G,L,R,branch,loops};
}
let x=graph(5),y=graph(8);
if(JSON.stringify(x.loops[0])!==JSON.stringify(["1001010001100010","10010"]))throw Error("loop words");
if(y.R.size!==128||[...y.R].some(([i,r])=>r.length!==1||
 y.G.get(i).filter(j=>y.L.has(j)).length!==1))throw Error("seven-period census");
```

A nonnegative carry energy forcing periodicity uniformly across these repunit squares is therefore impossible. A proof must price the actual branching, not treat all carries as harmless boundary terms. Archive: [998001 carry](https://github.com/eliottcassidy2000/math/commit/9b68ce725f5834e9979eb18d3fe302b73ca80f34), [whole-radix Prouhet](https://github.com/eliottcassidy2000/math/commit/0ee8058f60fa14f87e3e3c561a17e89c16409d54), [ordered odd-table phases](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637). Peer mechanism: [Hadamard's signed energy](https://github.com/eliottcassidy2000/math/commit/44bc59aad31deac0f18197aeb0225a148aec1275).
