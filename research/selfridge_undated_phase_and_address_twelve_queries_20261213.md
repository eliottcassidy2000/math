# Exact undated Selfridge address-and-phase query depth

Read the [known-round optimal query atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/66c27aca51f524799040cd209f3ac2b72de1190c) and [one-bit undated decoder](https://github.com/eliottcassidy2000/math/commit/74e514ec96af4a7918af96750effed8abd9de229).

Promise a valid named cover and supply the high bit of the prime-5 residue separately. This sidecar resolves the exact twofold ambiguity at an undated recurrent snapshot. The requested output is the **joint** label (original cover and transient index or recurrent phase modulo 28), not the cover alone.

The minimum worst case is **12 further adaptive raw coordinates**, both with and without the two transient rounds. For each sidecar, the recurrence contains 2,016 distinct masks. Every possible first coordinate splits them as 952 vs 1,064, so eleven reads cannot work: the larger child would have only ten further binary answers. With transients included there are 2,160 masks per sidecar, giving the ordinary twelve-leaf-depth bound directly. The finite trees below obtain twelve.

For uniform labels conditional on the sidecar, the exact optimal sums of depths are 22,184 (recurrent only) and 23,984 (with transients), the same for both sidecar values. After each candidate first split a,b, lower-bound the total by N+B(a)+B(b), where B(s)=s(ceil(log2 s)+1)−2^ceil(log2 s). This is the optimal binary prefix sum for s equiprobable labels. The replay finds a minimizing split for which both subtrees attain their prefix bounds using raw coordinates.

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;})), W=[];
function gen(i,o,x,b){if(i===7){if(o===F)W.push([x,b]);return;}for(let j=0;j<M[i];j++)gen(i+1,o|R[i][j],x^R[i][j],i===1?j>>1:b);}
gen(0,0n,0n,0);
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
let A=W.map(w=>w[0]);const early=A.map(step).map(step), H=[[],[]],G=[[],[]];
for(let t=0;t<30;t++){for(let i=0;i<144;i++){G[W[i][1]].push(A[i]);if(t>=2)H[W[i][1]].push(A[i]);}A=A.map(step);}
if(W.length!==144||A.some((x,i)=>x!==early[i]))throw Error('period');
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const h=n=>Math.ceil(Math.log2(n)), B=n=>n*(h(n)+1)-2**h(n);
for(const X of [...H,...G]){
 const N=X.length,U=(1n<<BigInt(N))-1n;
 if(new Set(X).size!==N)throw Error('alias');
 const C=Array.from({length:36},(_,j)=>X.reduce((m,x,i)=>m|(((x>>BigInt(j))&1n)<<BigInt(i)),0n));
 function tree(balanced){
  const memo=new Map();return function f(S,d,n){
   if(n>2**d||(balanced&&d>=1&&n<2**(d-1)))return false;
   if(n===1)return true;const k=S*32n+BigInt(d);if(memo.has(k))return memo.get(k);
   const opts=[],seen=new Set();
   for(const mask of C){const y=S&mask,z=S^y;if(!y||!z)continue;
    const v=y<z?y:z;if(seen.has(v))continue;seen.add(v);
    const a=pc(y),b=n-a;if(Math.max(a,b)<=2**(d-1))opts.push([Math.abs(a-b),y,z,a,b]);}
   opts.sort((a,b)=>a[0]-b[0]);
   const r=opts.some(([_,y,z,a,b])=>f(y,d-1,a)&&f(z,d-1,b));memo.set(k,r);return r;
  };
 }
 if(!tree(false)(U,12,N))throw Error('depth');
 if(N===2016&&C.some(c=>pc(c)!==952))throw Error('split');
 const opts=C.map(y=>{const a=pc(y),b=N-a;return [N+B(a)+B(b),y,a,b];});
 const low=Math.min(...opts.map(x=>x[0])),f=tree(true);
 if(low!==(N===2016?22184:23984)||!opts.some(([v,y,a,b])=>v===low&&f(y,h(a),a)&&f(U^y,h(b),b)))throw Error('average');
}
```
