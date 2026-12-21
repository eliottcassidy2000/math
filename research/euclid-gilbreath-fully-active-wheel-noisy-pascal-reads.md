# Noisy Pascal reads of the fully active thirteen-site wheel

The [fully active wheel calculation](https://github.com/eliottcassidy2000/math/blob/4ee96cd5e9886d308f810d3be8ab81f0cfb11b5f/research/euclid-gilbreath-two-active-primes-cross-wheel-cutoff.md) leaves four possible binary rows at depth 3:
```
A 0011010101
B 0011010100
C 0010101100
D 1010101100
```
Use each physical read at most once. Subsequent rows are literal adjacent XOR because all four inputs to the later evolution are already binary. This is a finite wheel language, not an assertion that all four prime charts have witnesses.

The exact budgets for zero through four arbitrary wrong reports, allowing all physical sites from depth 3 through the indicated cut, are below. A dash means impossible even if all sites are read. Each entry gives adaptive/fixed.
```
cut   0 lies   1 lie    2 lies   3 lies   4 lies
3      2/3      —        —        —        —
4      2/3      —        —        —        —
5      2/3      5/9      —        —        —
6      2/3      5/7      —        —        —
7      2/3      5/7      8/11     —        —
8      2/3      5/7      8/11     —        —
9      2/3      5/7      8/11     11/17    —
10     2/3      5/7      8/11     11/17    —
11     2/3      5/7      8/11     11/17    14/23
12     2/2      5/6      8/10     11/16    14/22
```
At depth 12 the apex supplies the new balanced split AD|BC, independent of the old split AB|CD. In particular it removes a fixed read at every positive noise level examined. The fixed no-noise budget falls from 3 to 2; the adaptive budgets are unchanged.

## Exact finite recursion

A read can be represented by its four-bit answer mask, identifying it with its complement (a predictable relabeling of the reported bit). Keep one multiplicity for each mask 1,…,7, omitting constants. Two different physical cells of the same mask still give two distinct reads. For a fixed bank use minimum Hamming distance at least 2t+1: the six inequalities are just sums over separating masks. Enumerate the seven mask multiplicities, clipped at 2t+1 per mask for the fixed minimum. A clipped cap is also valid for adaptive evaluation because a mask cannot have both bits remain relevant after 2t+1 reads of that mask. Alternatively keep its full physical multiplicity; this is the recursion below.

Let r denote the remaining lie allowance of the four candidates, with −1 meaning removed. For a chosen read m and observed bit b, replace each r_j by max(−1,r_j−[m_j≠b]). Reduce the capacity of m by one. An admissible policy needs both successors to succeed with one fewer read, and can stop as soon as one or zero candidates remain. This proves the finite dynamic program in both directions by induction on the read budget.

```js
const rows=["0011010101","0011010100","0010101100","1010101100"];
function exact(cut,t){
  let R=rows.map(s=>[...s].map(Number)),cap=Array(8).fill(0);
  for(let depth=3;depth<=cut;depth++){
    for(let i=0;i<R[0].length;i++){
      const m=R.reduce((x,r,j)=>x+(r[i]<<j),0);
      if(m&&m!==15)cap[Math.min(m,m^15)]++;
    }
    R=R.map(r=>r.slice(1).map((v,i)=>v^r[i]));
  }
  const D=2*t+1, pairs=[];
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
    pairs.push(Array.from({length:8},(_,m)=>((m>>i)^(m>>j))&1));
  const choose=cap.map(x=>Math.min(D,x));
  const ok=a=>pairs.every(p=>p.reduce((s,v,m)=>s+v*a[m],0)>=D);
  if(!ok(choose))return null;
  let fixed=Infinity;
  (function G(m,s){
    if(s>=fixed||!ok(choose))return;
    if(m===8){fixed=s;return;}
    const old=choose[m];
    for(let v=0;v<=old;v++){choose[m]=v;G(m+1,s+v);}
    choose[m]=old;
  })(1,0);
  const memo=new Map();
  function F(k,r){
    if(r.filter(v=>v>=0).length<=1)return true;
    if(k===0)return false;
    const key=[k,...cap,...r].join();
    if(memo.has(key))return memo.get(key);
    for(let m=1;m<8;m++)if(cap[m]){
      cap[m]--;
      const branch=b=>F(k-1,r.map((v,j)=>Math.max(-1,v-(((m>>j)&1)^b))));
      const live=branch(0)&&branch(1);
      cap[m]++;
      if(live){memo.set(key,true);return true;}
    }
    memo.set(key,false);return false;
  }
  let a=0;while(a<fixed&&!F(a,[t,t,t,t]))a++;
  return [a,fixed];
}
for(let cut=3;cut<=12;cut++)console.log(cut,[0,1,2,3,4].map(t=>exact(cut,t)));
```
The fixed pair test also rules out an adaptive policy when the whole bank has distance below 2t+1: preselect a report tape that is within t errors of both candidates on all positions, and feed its entries on demand.
