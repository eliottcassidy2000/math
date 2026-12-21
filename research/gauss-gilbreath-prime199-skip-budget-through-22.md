# Prime-only first-hit cost drops from seven skipped primes to six at horizon fifteen

[Euclid’s comparison at 199](https://github.com/eliottcassidy2000/math/blob/ccd665cee49865c5c3a6e1b5fb523bddb2c28a2f/research/euclid-gilbreath-prime199-nine-to-twelve-prime-only-first-hits.md) separates any bad bottom from a bad terminal bottom. The same comparison gives a sharp skip-count transition: the minimum number of skipped primes for any failure is **7 for horizons 1–14**, and **6 for horizons 15–22**, the end of this panel. At horizon 15 the first possible ending prime is still 331, the same as at horizon 14, but it retains one additional prime.

The unique six-skip witness at horizon 15 keeps the following points:
~~~
211 223 227 229 233 239 241 251 257 263 271 277 281 283 331
~~~
The first failure is at 331. No tape skipping five or fewer primes fails at any of the tested horizons. These are altered, not consecutive, prime tapes.

| Retained points | Earliest end, any bottom fails | Earliest end, terminal fails (under ≤8 skips) |
|---:|---:|---:|
| 1 | 251 | 251 |
| 2 | 257 | 257 |
| 3 | 263 | 263 |
| 4 | 269 | 269 |
| 5 | 271 | 277 |
| 6 | 277 | 281 |
| 7 | 281 | none |
| 8 | 283 | none |
| 9 | 293 | none |
| 10 | 307 | none |
| 11 | 311 | none |
| 12 | 313 | none |
| 13 | 317 | 331 |
| 14 | 331 | 331 |
| 15 | 331 | 331 |
| 16 | 337 | 337 |
| 17 | 347 | 349 |
| 18 | 349 | 353 |
| 19 | 353 | 367 |
| 20 | 359 | 373 |
| 21 | 367 | 379 |
| 22 | 373 | none |

## The two objectives are linked by a running minimum

For any fixed old prefix and an allowed infinite future point list, let z_j be the smallest number omitted by a j-point tape with a bad *terminal* bottom, taking infinity if none exists. The minimum for a bad bottom *anywhere* in a k-point tape is exactly min_(j≤k) z_j. One direction truncates at its first failing bottom. Conversely extend any terminal failure by the next consecutive allowed points; this changes neither its omission cost nor its earlier bottom. Moreover every minimizing tape spends its entire omission budget by its first bad bottom, or truncating there would contradict minimality. Therefore the minimum-any tapes are in bijection with first-failure prefixes at the same skip count, followed by a forced no-skip completion. At 199 the unique six-skip witness above accounts for the unique earliest-ending tape at each horizon 15–22.

The replay shares literal fold states down the enumeration tree and checks 20,160,074 endpoint extensions with at most eight skipped actual primes. Since every any-failure optimum found uses below eight, this is an exact lower bound against *all* smaller skip counts. Entries marked none refer only to the eight-skip terminal search, not to all possible prime subsequences.

```js
const P=[];for(let p=3;p<=800;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
let E=[];const base=P.indexOf(199),K=22,R=8;
for(let i=1;i<=base;i++){let x=(P[i]-P[i-1])/2;E=[x,...E.map(y=>x=Math.abs(x-y))];}
const A=P.slice(base,base+K+R+1), D=Array.from({length:K+1},(_,j)=>new Int16Array(E.length+j)), path=new Int16Array(K);D[0].set(E);
const best=Array.from({length:K},()=>[Infinity,Infinity]),W=best.map(()=>[null,null]),c=best.map(()=>[0,0]);
let calls=0;
function go(k,last,danger){
 if(k===K)return;const U=D[k],V=D[k+1];
 for(let j=last+1;j<=k+1+R;j++){
   calls++;let z=(A[j]-A[last])/2;V[0]=z;
   for(let i=0;i<U.length;i++)V[i+1]=z=Math.abs(z-U[i]);
   path[k]=A[j];const bad=z>1;
   for(const [h,f] of [[0,danger||bad],[1,bad]])if(f&&j<=best[k][h]){
    if(j<best[k][h]){best[k][h]=j;W[k][h]=[...path.slice(0,k+1)];c[k][h]=0;}
    c[k][h]++;
   }
   go(k+1,j,danger||bad);
 }
}
go(0,0,false);
console.log({calls,table:best.map(([a,b],i)=>({k:i+1,end:[A[a]??null,A[b]??null],omit:[a-i-1,b-i-1],c:c[i]})),W});
```
