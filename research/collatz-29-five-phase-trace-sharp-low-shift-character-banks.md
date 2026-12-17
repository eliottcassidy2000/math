# Sharp fault-tolerant character banks for the five-phase trace

Keep the **five exponent phases**, not only the three next-digit labels. On the four named 29-step Collatz rays the [degree-39 trace](https://github.com/eliottcassidy2000/math/blob/4aef11b07aacbfd501bdae7dea0262516723f953/research/collatz-twenty-odd-8191-unsigned-five-phase-sharp-degree39.md) takes the five values (7682,1300,5343,3794,5472), possibly in reversed order according to the named ray. The character queries here are on the **compressed trace** T, namely χ(T−a) mod 8191. They are not Legendre queries of the raw seed. Two clean trace queries can recover the three next-digit classes, as in the [parallel check](https://github.com/eliottcassidy2000/math/blob/dd96da3805ae1e85a96d9fc3a450e605970dbe6b/research/collatz-twenty-odd-8191-unsigned-trace-next-five-adic-digit.md); recovering five phases is stronger.

At the minimum possible number of distinct binary queries, the largest nonnegative shift also has a sharp minimum:

| Required distance | Minimum queries | Least shift cap at that query budget | Optimal bank |
|---:|---:|---:|:---|
| 1 (clean) | 3 | 6 | 1,4,6 |
| 2 (one erasure) | 4 | 12 | 2,7,8,12 |
| 3 (one wrong bit) | 6 | 13 | 1,4,6,8,12,13 |
| 4 (one wrong plus one erased) | 7 | 28 | 2,4,10,12,13,18,28 |
| 5 (two wrong bits) | 9 | 28 | 2,4,6,8,10,12,13,18,28 |

The elementary coding bounds are sharp. One column separates at most six of ten pairs among five words, giving length ≥ceil(10d/6). For d=3 and 5, append a parity bit to make the minimum distance even, then apply the same bound to rule out lengths five and eight respectively. The exact enumeration verifies the least cap for the listed length by pruning only if some pair cannot reach its required distance even with all remaining queries. Every lower-cap query is physically binary (none of the small addresses equals any trace value).

This is the same Paley arc dictionary as the [14-odd cooling read](https://github.com/eliottcassidy2000/math/blob/36dfdbc731a691c5ce02c682fbd39016ef037e82/research/collatz-fourteen-odd-8191-paley-character-sharp-fault-tolerant-banks.md), but on a different five-point projected orbit. Taking all three next-digit values still does not resolve the two phases lying over a repeated digit. No descent conclusion follows, and multiple trace queries do not protect against corrupting the starting seed before the trace is formed.

```js
const P=8191,V=[7682,1300,5343,3794,5472],S=new Int8Array(P).fill(-1);
S[0]=0;for(let x=1;x<P;x++)S[x*x%P]=1;
const bits=(a)=>V.map(v=>S[(v-a+P)%P]);
const masks=Array.from({length:29},(_,a)=>{
 let m=0,i=0,B=bits(a);if(B.includes(0))throw Error('zero shift');
 for(let j=0;j<5;j++)for(let k=j+1;k<5;k++,i++)if(B[j]!==B[k])m|=1<<i;return m;
});
function some(H,k,d){const C=new Int8Array(10);
 function dfs(a,rem){
  if(C.some(s=>s+rem<d))return false;
  if(!rem)return true;
  for(let j=a;j<=H+1-rem;j++){const m=masks[j];for(let l=0;l<10;l++)C[l]+=(m>>l)&1;
   const ok=dfs(j+1,rem-1);for(let l=0;l<10;l++)C[l]-=(m>>l)&1;if(ok)return true;
  }return false;
 }
 return dfs(0,k);
}
for(const [d,J] of [[1,[1,4,6]],[2,[2,7,8,12]],[3,[1,4,6,8,12,13]],
 [4,[2,4,10,12,13,18,28]],[5,[2,4,6,8,10,12,13,18,28]]]){
 for(let l=0;l<10;l++)if(J.reduce((s,j)=>s+((masks[j]>>l)&1),0)<d)throw Error('bank');
 if(some(J.at(-1)-1,J.length,d))throw Error('cap');
}
```
