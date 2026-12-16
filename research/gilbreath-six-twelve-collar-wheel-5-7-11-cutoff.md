# Three small primes cut off the 6/12 Gilbreath collar

This sharpens [the inverse-Pascal collar and its mod-five deadline](./gilbreath-positive-collar-full-wall-code-and-five-wheel.md). The gap 4 is followed by a word on {6,12}. Treat the proposed coordinates as endpoints, not necessarily consecutive primes.

**Exact bounds.** With only 5 and 7 excluded there are at most 19 gaps after the 4, and the maximizing word is unique. With 5,7,11 excluded there are at most 13, with exactly five maximizing words. All five are admissible prime tuples (each prime has a missing residue). Thus no tail in this alphabet survives the 5·7 wheel forever, even though the 5-wheel alone admits an infinite periodic one. This applies as a necessary condition to prime endpoints greater than 11, not to arbitrary gap alphabets.

## Two-prime barrier without computation

Normalize positions by the inverse of 6 modulo 35. After the initial gap 4, steps are +1 or +2. Lift to integers; positions divisible by 5 or 7 are forbidden. Two adjacent forbidden positions (14,15) and (20,21), and their translates by 35, are barriers. The largest intervening component is [22,48], with exactly 20 allowed points, and every consecutive allowed point is at most two apart. The other component has fewer points. Traversing all twenty is therefore forced at the optimum. Its initial residue 22 is allowed after the first 4: before it the normalized address is 22−4·6^(-1)=−2 mod 35, also allowed.

## Three-prime exact check

Use digits 1,2 for steps 6,12. A DFS stores the union of residues of the already proposed endpoints modulo each inspected prime. It rejects exactly when a union fills a residue field. Prefixes cannot regain admissibility, so no pruning is conjectural. With primes 5,7,11 the counts at subsequent lengths 11,12,13,14 are 43,24,5,0. Adding 13 reduces the first two counts to 42,23 without changing 13,14. Here are the five length-13 words, their unique allowed classes of the starting integer modulo (5,7,11), and their post-reset height-3 codes:

| word | start residues | wall code (depth 3 onward) |
|---|---|---|
| 1121221112111 | (3,2,3) | 010101001001 |
| 1121222121112 | (3,2,2) | 010100010001 |
| 1212212211122 | (4,1,2) | 101000100010 |
| 1221112111221 | (2,5,8) | 100010001010 |
| 2211122122121 | (3,4,2) | 100100000010 |

These tuples have 15 endpoints. Thus primes >15 cannot rule them out by full residue coverage; 2 and 3 never exclude them (all endpoints even offsets; mod 3 the offsets are 0 or 1). Distinct admissible endpoint patterns give distinct wall traces at this extremum. This is specific to the five listed words, not a claim that the general wall code is injective.

A sieve of primes through 20,000,000 gives maximum 7 actual consecutive gaps after the 4, with one witness starting at 16,949,059 and ending at 16,949,129. The word is 1212221. This reports the finite census only; wheels don't supply actual prime endpoints.

```js
const Q=[5,7,11,13,17,19], full=Q.map(q=>(1<<q)-1), counts=Array(21).fill(0), witness=[];
function dfs(x,m,w){
 counts[w.length]++;witness[w.length]??=w;
 for(const k of [1,2]){
  const y=x+6*k, z=m.map((v,i)=>v|(1<<(y%Q[i])));
  if(z.every((v,i)=>v!==full[i]))dfs(y,z,w+k);
 }
}
dfs(4,Q.map(q=>1|(1<<(4%q))),"");
if(counts.slice(0,15).join()!=="1,2,4,7,12,14,16,25,30,34,44,42,23,5,0")throw Error(counts);
if(witness[13]!=="1121221112111")throw Error(witness);

const L=20000000,C=new Uint8Array(L+1);
for(let p=2;p*p<=L;p++)if(!C[p])for(let x=p*p;x<=L;x+=p)C[x]=1;
let last=0,start=0,w="",active=false,best=[],known=false;
for(let p=2;p<=L;p++)if(!C[p]){
  const d=p-last;
  if(d===4){active=true;start=last;w="";}
  else if(active&&(d===6||d===12)){
    w+=d/6;
    if(w.length>(best[2]?.length??0))best=[start,p,w];
    if(start===16949059&&p===16949129&&w==="1212221")known=true;
  }else active=false;
  last=p;
}
if(best[2].length!==7||!known)throw Error(best);
```
