# Coarse Gilbreath at 2,097,152 gaps: the joint optimal panel corner

The data are the initial prime 3, four-wide half-gap bands starting at 3 (with 1 and 2 named separately), and all half-gap parities. No individual magnitudes or endpoint prime are supplied. Require every compatible tape to share the entire binary row 161 and preserve the leading wall. Testing a prime rejects a candidate position divisible by that prime except when it equals the testing prime itself.

The exact minimum number of tests is seven, even without a size limit on the tests. The least possible largest test prime is 151, even without restricting their number. This strengthens the [inherited-panel augmentation](https://github.com/eliottcassidy2000/math/blob/41ee84c61b1c735b1a6f524f37be207eae037630/research/shannon-gilbreath-two-million-sharp161-three-prime-augmentation.md), where the existing ten tests were held fixed.

## Lower bound replay

For each witness below, add delta to half-gap i and subtract it from half-gap j. The endpoint is unchanged. Precisely the candidate positions from i+1 through j are shifted by 2 delta, so unioning their complete prime factors gives all possible tests that could reject that witness. The seven lists are disjoint; one list has no prime below 151. A seven-test panel capped at 151 must therefore be {3,5,11,13,61,151} with precisely one of {7,23,41,47}. The table is encoded in this independent lower-bound replay, which reconstructs all seven cones and factors from a fresh sieve:

```js
const data=[
[1094422,1094423,2,[3,1894663],1094274,0,2],
[1094423,1094424,-2,[151,112927],1094274,0,2],
[1319942,1319943,2,[11,1893757],1319814,0,8],
[1319944,1319945,2,[61,341501],1319814,0,6],
[1319953,1319954,-2,[5,833269],1319814,0,2],
[733594,733595,2,[13,311,2749],733581,0,2],
[1094424,1094426,2,[7,23,41,47,8849,105913],1094274,0,2]];
const N=34136078,B=new Uint8Array(N),P=[]; for(let n=2;n*n<N;n++)if(!B[n])for(let j=n*n;j<N;j+=n)B[j]=1;
for(let p=3;p<N;p+=2)if(!B[p])P.push(p);
if(P.length!==2097153)throw Error(P.length);
const b=x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
const gap=i=>(P[i+1]-P[i])/2;
const fold=a=>{while(a.length>1){for(let i=0;i+1<a.length;i++)a[i]=Math.abs(a[i]-a[i+1]);a.pop();}return a[0];};
const fac=v=>{const a=[];for(let p=2;p*p<=v;p++)if(v%p===0){a.push(p);do{v/=p;}while(v%p===0);}if(v>1)a.push(v);return a;};
const seen=new Set;
for(const [i,j,d,f,c,h,k] of data){
 const type=[gap(i),gap(j),gap(i)+d,gap(j)-d];
 if(type[2]<1||type[3]<1||b(type[0])!==b(type[2])||b(type[1])!==b(type[3]))throw Error('band');
 const actual=Array.from({length:162},(_,z)=>gap(c+z)), alter=actual.slice();alter[i-c]+=d;alter[j-c]-=d;
 const z=[...new Set(Array.from({length:j-i},(_,s)=>fac(P[i+s+1]+2*d)).flat())].sort((a,b)=>a-b);
 if(String(z)!==String(f)||z.some(p=>seen.has(p))||fold(actual)!==h||fold(alter)!==k)throw Error('witness '+i);
 z.forEach(p=>seen.add(p));
}
console.log({independentWitnesses:data.length,distinctRejectingPrimes:seen.size,necessaryCeiling:Math.max(...data.map(x=>x[3][0]))});
```

## Unrestricted upper replays

Use the C++ decision diagram in the [million-gap certificate](https://github.com/eliottcassidy2000/math/blob/86f7bcc1ce68b6477cbfc89f81552ef1fb1811dd/research/gilbreath-million-prefix-sharp-row146-five-primes-optimal.md), replacing its early-exit line with:
```cpp
if(t==D)return (m<=1 && c[0]+c[1]+c[2]==0)?0:2;
```
Run `./seed 2097152 161 3 5 11 13 61 151 X`. Forward path reachability uses only the bands, their parities, the start and the testing primes. Backward viability retains all endpoints consistent with those observations. A singleton layer factors the paths into independent variables, but the diagram takes the same value of each named variable on both sides of each difference. Thus the fold certifies simultaneously all completions, not just short edits. It checks every leading entry; odd parity there forces exactly 1 if its bound is at most 1. Binary row 161 then keeps all later rows binary (and the leading parity odd).

**All four candidates pass; these are exactly the panels attaining both minima.** In each run the inferred terminal prime was 34,136,077; row 161 had maximum 1 and zero nonconstant cells. Each run still had possible nonbinary cells at row 160.

| Last test X | Ambiguous blocks | Nonterminal applications |
|---:|---:|---:|
| 7 | 167,097 | 38,067,713 |
| 23 | 188,998 | 49,318,033 |
| 41 | 193,591 | 52,144,203 |
| 47 | 194,373 | 52,627,358 |

Of the joint optima, X=7 leaves the fewest ambiguous blocks and the fewest nonconstant raw cells (401,351 versus 480,154, 497,300, and 500,102 respectively). This does not identify the entire raw tape; it certifies the desired output while preserving those unresolved input choices.

These are finite exact bounds, not an infinite renewal or prime adjacency theorem.
