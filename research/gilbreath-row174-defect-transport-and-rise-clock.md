# The row-174 latency plateaus count rises, not elapsed rows

The [open-prefix latency table](https://github.com/eliottcassidy2000/math/blob/4ba302b29e9edfa4d7dce7d16730e177a149b5c0/research/euler-eight-million-seam-depth-latency-frontier.md) gives exact deadline shifts when the target depth is relaxed. The same numbers have a local explanation that no longer refolds each possible stopping prefix. After row174 has been identified, treat the two actual swap worlds as sparse nonnegative defects moving on the **same XOR background**.

## Exact defect update over a binary row

Write the actual binary row as b_i∈{0,1}. Every alternative has the same parity and is nonnegative, so it is uniquely b_i+2u_i with u_i≥0 integral. The next actual row is b_i XOR b_(i+1). If the two u values agree, the next defect is zero. Otherwise call H the parent with larger defect and L the other one. The next defect is exactly
\[
u' = u_H-u_L - {\bf1}\{b_H=0,\ b_L=1\}.
\]
Indeed the difference between the two defect terms is at least two, so the larger defect also determines the orientation of the absolute difference even after adding the two binary background values. Subtract the new background bit and divide by two. This yields a nonnegative integer; in particular defects cannot be born when both parents have none, and the maximum defect cannot increase.

On any positive ancestral path choose the larger-defect parent repeatedly. Its final height equals the initial defect minus the sum of the sibling defects and the binary rise charges along that path. The rise charge is one **exactly** when the background bit on the chosen parent was zero and its successor bit is one. This is a budget identity on the same marked path, not a comparison of separate parity counts.

## Leftmost defects: a sharp clock with no sibling charge

Index a diagonal by its last raw input (equivalently by the prefix length T at which its raw cone first exists). Let T be the earliest prefix with a nonzero defect in the current row. All earlier diagonals have zero defect, and this remains true in every later row because the parents of an earlier diagonal are that same diagonal and its predecessor. Along T itself the sibling defect is therefore zero. It loses exactly one unit at each **0→1 rise** in the actual diagonal bits and no units at other steps. If it has height h when it becomes leftmost, it dies at the h-th rise. If it dies, later diagonals can become leftmost, and may already carry their own height from earlier interactions.

Here is the exact accounting for the two observed seams. The start row is the first row where that T is leftmost; the death row is the first row where that diagonal is zero after its plateau.

| Seam | Prefix T | Start row | Start defect | Rows at which the leading defect pays | Death row |
|---|---:|---:|---:|---|---:|
| first | 5418153 | 174 | 2 | 177, 186 | 186 |
| first | 5418161 | 186 | 1 | 187 | 187 |
| first | 5418163 | 187 | 1 | 191 | 191 |
| second | 6957875 | 174 | 1 | 175 | 175 |
| second | 6957888 | 175 | 1 | 176 | 176 |

A charge is indexed by the row *after* the loss. For example the first diagonal has background 0 from rows 178 through 185, so it spends no height during that entire flat stretch. This is why giving it eleven extra descent steps does not buy any early-arrival slack, while the next rise moves the first deadline by eight ranks. Each finite tableau can be read from its verified row-174 defect seeds, [four cells on each pure swap](https://github.com/eliottcassidy2000/math/blob/1f3ef71e153647e20ebe9a01cb79a8b83ffb5f88/research/euler-eight-million-two-interval-bits-sharp-row174.md); the two supports are too far apart to interact at the displayed depths.

## Replay and a reusable compiler rule

For the two selected pure swaps the code below independently builds the true and altered strips through row 198 and emits the sparse defects. To use the transport identity instead of re-folding, start from the two row-174 seeds: for each active defect position mark its position and its left neighbor as the only possibly active outputs. Evaluate the displayed formula at these marked sites, drop zeros, and get background bits from the ordinary XOR row. This only visits the neighboring support of the defects. It cannot certify an unverified seed, and it does not assume the same finite clock repeats at other prime ranks.


```js
const audit = ()=>{
const q=[3,5,7,11,13,61,151],lim=124000000,P=new Int32Array(6959501),S=new Uint8Array((lim>>1)+1);let j=0;
for(let p=3;p<lim&&j<P.length;p+=2)if(!S[p>>1]){P[j++]=p;if(p*p<lim)for(let v=p*p;v<lim;v+=2*p)S[v>>1]=1;}
if(j!==P.length)throw Error("sieve");
const bound=x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1);
function graph(a,b){
 let L=[[0]],raw=[],gaps=[];
 for(let k=a;k<b;k++){let h=(P[k+1]-P[k])/2,l=bound(h),u=h<3?l:l+2;raw.push(h);gaps.push(l===u?[l]:[l,u]);
  let nxt=new Set;for(const v of L.at(-1))for(const z of gaps.at(-1)){let w=v+(z-h)/2,p=P[k+1]+4*w;if(q.every(x=>x===p||p%x))nxt.add(w);}L.push([...nxt].sort((a,b)=>a-b));}
 return {L,raw,gaps};
}
function evalDepth(A,raw,gaps,D){
const n=raw.length;A=A.map(z=>z.slice());for(let i=n-1;i>=0;i--)A[i]=A[i].filter(v=>gaps[i].some(t=>A[i+1].includes(v+(t-raw[i])/2)));
const L=[],x=raw.slice();for(let j=0,i=1;i<=n;i++)if(i===n||A[i].length===1){let paths=[];function walk(k,v,w){if(k===i){paths.push(w);return;}for(const t of gaps[k]){const h=v+(t-raw[k])/2;if(A[k+1].includes(h))walk(k+1,h,w.concat(t));}}walk(j,A[j][0],[]);L.push({j,i,paths});j=i;}
const dd=[],map=new Map(),memo=new Map();
function mk(v,c){if(c.every(x=>x===c[0]))return c[0];let s=v+":"+c.join();if(!map.has(s)){map.set(s,256+dd.length);dd.push([v,c,Math.max(...c.map(h=>h<256?h:dd[h-256][2]))]);}return map.get(s);}
function op(x,y){if(x===y)return 0;if(x>y)[x,y]=[y,x];if(y<256)return y-x;const key=x*4294967296+y;if(memo.has(key))return memo.get(key);const X=dd[x-256],Y=dd[y-256],v=Math.min(X?.[0]??Infinity,Y?.[0]??Infinity);const z=mk(v,L[v].paths.map((_,p)=>op(X?.[0]===v?X[1][p]:x,Y?.[0]===v?Y[1][p]:y)));memo.set(key,z);return z;}
for(let v=0;v<L.length;v++){let z=L[v];for(let i=z.j;i<z.i;i++)x[i]=mk(v,z.paths.map(w=>w[i-z.j]));}
for(let t=1;t<=D;t++){memo.clear();for(let j=0;j<n-t;j++)x[j]=op(x[j],x[j+1]);}
let hot=[];for(let j=0;j<n-D;j++){const h=x[j]<256?x[j]:dd[x[j]-256][2];if(h>1)hot.push([j,h]);}
return hot;
}
const out=[];
for(const [B,L,R] of [[5417988,5417945,5418205],[6957867,6957670,6957935]]){
 const a=Array.from({length:R-L},(_,i)=>(P[L+i+1]-P[L+i])/2),b=a.slice(),rows=[];b[B-1-L]-=2;b[B-L]+=2;if(a[B-1-L]!==5||a[B-L]!==3)throw Error("swap");
 for(let t=0;t<=198;t++){
   if(t>=174){let f=[];for(let j=0;j<a.length-t;j++)if(a[j]!==b[j])f.push([j+L,a[j],b[j],(b[j]-a[j])/2]);rows.push([t,f]);}
   for(let j=0;j+1<a.length-t;j++){a[j]=Math.abs(a[j]-a[j+1]);b[j]=Math.abs(b[j]-b[j+1]);}
 }
 out.push({B,rows});
}return out;
};
const z=audit(), rows=z.map(a=>a.rows.filter(([,r])=>r.length));
const p=rows.map(a=>[...new Map(a.map(([d,r])=>[r[0][0]+d+1,1])).keys()]);
if(JSON.stringify(p)!=='[[5418153,5418161,5418163],[6957875,6957888]]'||rows[0].at(-1)[0]!==190||rows[1].at(-1)[0]!==175)throw Error('plateaus');
```

Archive parallels: [the Collatz affine descent interface](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/collatz_blueprint_20260921_synthesis.md) keeps time and height budgets on the same branch; [the guard counterarguments](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/collatz_guards_20260921_synthesis.md) warn against inferring a bound from the number of steps alone; [the mixed Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) distinguishes a true first hit from the availability of a local parity pattern. This transport lemma supplies no global Collatz or Gilbreath proof.
