# Two first hot cells cannot sit one or two columns apart

Use half-gaps of odd primes as row zero. Let (D x_i=|x_{i+1}-x_i|), and call the first **positive** depth with height at least 2 the first hot depth at a column. Row zero need not be binary. This is a moving-window problem, not the prime-2 wall in [Odlyzko's absolute-difference problem](https://doi.org/10.1090/S0025-5718-1993-1182247-7).

## A two-step integer exclusion

For any real input (x), the reverse triangle inequality gives
`(D²x)_i ≤ |x_i−x_(i+2)|`.
Consequently, for any threshold (H≥0) and first hot depth (r≥3) above (H) on a nonnegative tape, the column one to its right must already be hot at (r-1), and the column two to its right must already be hot at (r-2). For the first claim use `|a−b|≤H` for (a,b∈[0,H]), and for the second apply the displayed inequality at row (r-2). Neither displacement can preserve the first hot depth. This is the integer counterpart of the [dyadic Pascal support collapse](./littlewood-gilbreath-depth-run-to-spatial-block-rank.md): mod 2 the two-step identity is XOR of the endpoints; over the integers those same endpoints give an upper bound, not generally an equality.

## Shortest test at the first eligible displacement

Take (H=1, r=3), compare columns 0 and 3. There are seven input half-gaps. The smallest half-gap cap admitting an admissible prime tuple is 5; the smallest span is 42. Exactly two words attain span 42 among admissible tuples:

- `3,2,1,5,4,5,1`, with offsets `0,6,10,12,22,30,40,42`;
- `3,4,5,1,2,1,5`, with offsets `0,6,14,24,26,30,32,42`.

Both give the same three difference rows:
```
1 1 4 1 1 4
0 3 3 0 3
3 0 3 3
```
In particular the two tracked histories both read `1,0,3`. Their asymptotic prime-tuple admissibility is exact: only 2, 3, 5, 7 need testing because eight marks cannot fill any other prime modulus. Any omitted offsets can be made composite: allocate a fresh prime larger than 42 to each such offset (j) and impose (p≡-j) at that prime. No marked offset then vanishes modulo any guard prime. CRT gives a single progression whose eight linear forms remain admissible; infinitely many actual realizations of this guarded 42-span word would follow from Dickson's conjecture, and are not asserted here.

There is a verified actual consecutive-prime realization of the *same three rows*, with cap 5 and span 46:
```
13338943 13338953 13338961 13338971 13338973 13338977 13338979 13338989
half-gaps: 5 4 5 1 2 1 5
```
The replay also counts exactly one actual span-46 example and none below span 46 among starts whose eighth prime is below 20 million. This finite scan is not a global minimum claim for actual primes.

## Reproducible checks (JavaScript)

```js
const D = a => a.slice(1).map((v,i) => Math.abs(v-a[i]));
function hit(a) {
  for (let t=1;t<=3;t++) {
    a=D(a);
    if (t<3 ? a[0]>1 || a[3]>1 : a[0]<2 || a[3]<2) return false;
  }
  return true;
}
function ok(a) {
  if (!hit(a)) return false;
  const B=[0];
  a.forEach(x=>B.push(B.at(-1)+2*x));
  return [2,3,5,7].every(q=>new Set(B.map(x=>x%q)).size<q);
}
function scan(cap,maxsum) {
  const ans=[];
  function f(w,s) {
    if(w.length===7) { if(ok(w)) ans.push([2*s,w]); return; }
    for(let x=1;x<=cap && s+x+6-w.length<=maxsum;x++) f([...w,x],s+x);
  }
  f([],0);
  return ans;
}
const minima=scan(21,21);
if (scan(4,28).length || minima.length!==2 ||
    minima.some(([s])=>s!==42)) throw Error("admissible minimum");

const M=20000000, c=new Uint8Array(M), p=[];
for(let i=2;i*i<M;i++) if(!c[i])
  for(let j=i*i;j<M;j+=i) c[j]=1;
for(let i=3;i<M;i+=2) if(!c[i]) p.push(i);
const actual=[];
for(let i=0;i+7<p.length;i++) {
  if(p[i+7]-p[i]>46) continue;
  const w=Array.from({length:7},(_,j)=>(p[i+j+1]-p[i+j])/2);
  if(hit(w)) actual.push([p[i],p[i+7]-p[i]]);
}
if(JSON.stringify(actual)!=="[[13338943,46]]") throw Error("prime replay");
```
