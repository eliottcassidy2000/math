# Two deletions from a largest gap-20 board can delay binary entry from 16 to 29

[Hardy](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) found sharp cutoff 16 for the 31 largest gap-20 completions. [The size-198 census](https://github.com/eliottcassidy2000/math/commit/a760487a0d599973215e1a1070699a618a2b4c13) gives cutoff 29 instead. The entire latter extremal family arises by taking **two deletions from the largest boards**. It is not produced by the size-198 boards outside that deletion neighborhood.

Use the common 208-site envelope in one orientation, and require the surviving set to contain at least one of the six marked base words. Depth zero is the raw half-gap row. The exact split is:

| Family | Count | Sharp binary-entry depth | Count at that depth |
|---|---:|---:|---:|
| 199 sites, one deletion from a largest board | 2,335 | 19 | 2 |
| 198 sites, two deletions from a largest board | 86,710 | 29 | 42 |
| 198 sites, contained in no largest board | 13,708 | 24 | 6 |

Thus distance down from a size maximum measures something different from early binary entry. This is a worst-case statement, not a contradiction to [the depth-13 exchange routes](https://github.com/eliottcassidy2000/math/commit/37a21cb173c3efec12bffde0f1750b626172fb54), which choose the intermediate boards carefully.

## All 42 extremal boards in a product

Use omission masks on the envelope, in half-offset coordinates. Take one of the following seven largest boards:
- The six masks consisting of `{18,140,288,402,414,567,617}` and one of `{8,297,353,527,557,729}`.
- The mask `{39,222,288,402,414,527,588,617}`.

On any of these, delete one site from **{393,395}** and one from **{422,425,435}**. The 7×2×3 outputs are distinct and constitute the entire depth-29 family. Every last nonbinary entry is a 2 in row 28. Choosing 425 gives four such entries, with endpoint intervals [362,479], [369,480], [375,483], [378,492]. Choosing either 422 or 435 gives only one, at [362,479] or [375,483], respectively. These are half-offset intervals of 29-gap windows, not row indices.

## Why the enumeration is complete

At each of the six active primes, omit one full class that was missing from the base, as in the linked envelope construction. The union uses at least eight sites. For a size-198 extension all omissions therefore come from a union of size 8, 9 or 10, padded by two, one or zero eligible deletions respectively. The size-eight union alone defines a largest board. Because the chosen base lies in the child, it also lies in any containing largest board, so this classification recognizes even a child reachable from several different bases or largest boards. Deduplicate by the complete omission mask before iterating the unsigned difference rows. The code checks the complete counts and the Cartesian description against full-row outputs. No prime occurrence, general cap-20 bound or monotonicity claim is made.

## Archive connections

- [Two-contact restoration](https://github.com/eliottcassidy2000/math/commit/60edc7213c0e75e769bb3dd7a5b6523eb9e2b613) suggested testing the actual positions of two edits. The observed defect depends on the second deletion: 425 creates four final 2s, the alternatives only one.
- [Metagraph Jaccard twins](https://github.com/eliottcassidy2000/math/commit/507fc0d664d57a916c163a44df01b8f84c0bbdd8) suggested preserving the whole inclusion neighborhood before taking summary counts. This separates the 86,710 children from the other 13,708 same-size boards.
- [Programmable prime-tuple apices](https://github.com/eliottcassidy2000/math/commit/5f3c96d735c6aad8beb16cf4e9f8619b112151bd) suggested keeping the carrier marked and testing the actual integer apex. The row window count here is independent of any assertion about simultaneous prime values.

## Replay

Take [Hardy's constants and helpers](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) up to, but not including, `let U,all;`. Append:
```js
const U=Array.from({length:738},(_,i)=>i).filter(i=>force.every(([p,r])=>i%p!==r));

const bits=U.map((_,i)=>1n<<BigInt(i)), near=[new Set(),new Set()], pool=new Set();
for(const S of B){
 const C=U.flatMap((x,i)=>S.includes(x)?[]:[i]);
 const G=Q.filter(p=>p>2&&p<=U.length).map(p=>holes(S,p).map(r=>C.filter(i=>U[i]%p===r))).filter(A=>A.every(z=>z.length)).map(A=>A.map(pack));
 const q=C.map(i=>bits[i]), seen=new Set();
 function go(i,m){
  if(seen.has(m)&&i===G.length)return;
  const n=pop(m);if(n>10)return;
  if(i<G.length){for(const t of G[i])go(i+1,m|t);return;}
  seen.add(m);
  if(n===10)pool.add(m);
  if(n===9)for(const x of q)if(!(m&x))pool.add(m|x);
  if(n===8){
   for(let i=0;i<q.length;i++)if(!(m&q[i])){
    near[0].add(m|q[i]);
    for(let j=0;j<i;j++)if(!(m&q[j])){near[1].add(m|q[i]|q[j]);pool.add(m|q[i]|q[j]);}
   }
  }
 }
 go(0,0n);
}
const stats=Array.from({length:3},()=>({hist:{},d:0,ex:[],marks:{}}));
function run(Ds,f){
 const g=new Int16Array(U.length),W=new Int16Array(U.length);
 for(const m of Ds){
  let n=0;for(let i=0;i<U.length;i++)if(!(m&bits[i]))W[n++]=U[i];
  for(let i=0;i<n-1;i++)g[i]=W[i+1]-W[i];
  let d=0,l=n-1;
  const st=stats[f(m)];
  for(;;){let high=false;for(let i=0;i<l;i++)if(g[i]>1){high=true;break;}
   if(!high)break;
   if(d+1>=st.d){
    if(d+1>st.d){st.d=d+1;st.ex=[];st.marks={};}
    st.ex.push(m);
    for(let i=0;i<l;i++)if(g[i]>1){const k=[g[i],W[i],W[i+d+1]].join();st.marks[k]=(st.marks[k]||0)+1;}
   }
   for(let i=0;i<l-1;i++)g[i]=Math.abs(g[i+1]-g[i]);d++;l--;
  }
  st.hist[d]=(st.hist[d]||0)+1;
 }
}
run(near[0],()=>0);run(pool,m=>near[1].has(m)?1:2);
const result=stats.map(({hist,d,ex,marks})=>({n:Object.values(hist).reduce((a,b)=>a+b,0),d,hist,k:ex.length,marks,
 example:U.filter((_,i)=>ex[0]&bits[i]),
 common:U.filter((_,i)=>ex.every(m=>!!(m&bits[i])))}));

const core7=[18,140,288,402,414,567,617];
const parents=[...[8,297,353,527,557,729].map(t=>[...core7,t]),[39,222,288,402,414,527,588,617]];
const make=s=>pack(s.map(t=>U.indexOf(t)));
const worst=new Set(parents.flatMap(s=>[393,395].flatMap(a=>[422,425,435].map(b=>make([...s,a,b])))));
if(String(result.map(x=>x.n))!=="2335,86710,13708"||String(result.map(x=>x.d))!=="19,29,24"||
 String(result.map(x=>x.k))!=="2,42,6"||worst.size!==42||stats[1].ex.some(m=>!worst.has(m)))throw Error("retreat census");
const focus={};
for(const m of worst){
 const z=U.filter((_,i)=>!(m&bits[i])),a=z.slice(1).map((v,i)=>v-z[i]);
 for(let d=0;d<28;d++)for(let i=0;i<a.length-d-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
 const b=a.slice(0,a.length-28).filter(n=>n>1);if(b.some(n=>n!==2))throw Error("last height");
 focus[b.length]=(focus[b.length]||0)+1;
}
if(JSON.stringify(focus)!=='{"1":28,"4":14}')throw Error("local multiplicity");
console.log(result,focus);```
