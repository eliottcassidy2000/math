# Near-extremal gap-ten runs: the sharp fold-39 constant-run census

Let the initial word consist of the differences of a list of increasing odd sites, divided by two. Fold 0 is this half-gap word and fold 39 applies the adjacent absolute-difference operation 39 times. For prime-admissible words with all full gaps at most 10 the following is exact. Multiplicity counts normalized input words, keeping both orientations, not output occurrences.

| Number of sites | Admissible words | Latest binary fold | Longest zero run (words attaining) | Longest one run (words attaining) |
|---:|---:|---:|---:|---:|
| 72 | 13,696 | 20 | 10 (84) | 11 (66) |
| 73 | 1,844 | 18 | 10 (10) | 11 (6) |
| 74 | 154 | 18 | 8 (4) | 7 (10) |
| 75 | 6 | 15 | 3 (4) | 5 (2) |

In particular, any such *actual* 72–75-prime block has no eleven consecutive fold-39 zeroes and no twelve consecutive fold-39 ones inside its support. Divisibility by any fixed prime in the normalized row is the zero test here, since the row is binary. Taking differences of full rather than half gaps multiplies all values by two at positive depth, so the zero test still describes divisibility by every odd prime. **These are sharp bounds for admissible tapes, not sharp examples on primes.** The calculation does not give a bound for shorter windows not contained in a run of this length, windows with larger gaps, or the leading prime-2 entry.

## Completeness and distinction from the earlier bounds

The starting point is the [75-site ceiling and six shapes](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md), then the [74-site and 75-site height exclusions](https://github.com/eliottcassidy2000/math/blob/134b7f7524f863e1b2dbeb69135f9229303e9925/research/gilbreath-gap-ten-extremal-starts-excluded-to-10e28.md). The known 73-site result already gets binary cooling by fold 18; here the new observable is the maximum length of an equal-value string on fold 39, and the table includes the full 72-site layer. See the [capped deletion atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-prime-deletion-rectangle-and-marked-slide.md) for the distinction between path geometry and prime realization. In the [Chase–Hunter–Tao deterministic criterion](https://arxiv.org/html/2607.08712v1#S1.SS4), controlling long zero blocks involves all relevant depths and no fixed tiny gap cap. The present calculation supplies neither.

For each wheel component, take every missing residue class at each newly introduced prime and re-cut at gaps over 10. A selected subset obeying that gap cap cannot cross a cut in the larger set; neither further sieving nor deletion can bridge it. The scan begins at 23 because 1→23 is a cut in the 19# clock. Translating to normalize only permutes the phases at the next prime. After prime 73 the components are wheel-admissible for every prime: a larger prime has more classes than the at most 75 sites. A final subset respecting the cap can be obtained by successive cap-preserving deletions: remove points outside its endpoints first, then the unwanted points between each pair of its retained neighbors. Since any future gap lies in one interval of length ≤10, every intermediate deletion in that interval is safe. Conversely every path counted by the replay has the cap and is admissible. Actual exceptions involving small primes through 73 lie in the initial 2–113 run with just 30 sites and cannot reach this census.

The final measurement runs the ordinary integer fold to the first binary row, then XOR exactly thereafter. For independent verification, fold-39 parity directly on any integer word is the 16-tap sum at offsets `0,1,2,3,4,5,6,7,32,33,34,35,36,37,38,39` **(16 taps)**, because `39=32+4+2+1`. Thus the sign choices in the original differences are not implicitly treated as random. Binary cooling is the extra fact that turns this parity check into an exact zero/value check.

## Integer replay

```js
function census(N=72){
const M=9699690,mark=new Uint8Array(M),P=[2,3,5,7,11,13,17,19];
for(const p of P)for(let j=0;j<M;j+=p)mark[j]=1;
let A=new Map(),v=[];
const add=(B,a)=>{if(a.length>=N){let z=a.map(x=>x-a[0]);B.set(z.join(),z);}};
for(let i=23;i<=M+1;i+=2)if(!mark[i%M]){if(v.length&&i-v.at(-1)>10){add(A,v);v=[];}v.push(i);}add(A,v);
for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
 let B=new Map();for(const a of A.values())for(let r=0;r<p;r++){
 let z=[];for(let x of a)if(x%p!==r){if(z.length&&x-z.at(-1)>10){add(B,z);z=[];} z.push(x);}add(B,z);
 } A=B;
}
const S=new Map();for(let n=N;n<=75;n++)S.set(n,new Map());
function go(v){const z=v.map(x=>x-v[0]),T=S.get(z.length),k=z.join();if(T.has(k))return;T.set(k,z);if(z.length===N)return;
 for(let i=0;i<z.length;i++)if(!i||i===z.length-1||z[i+1]-z[i-1]<=10)go(z.filter((_,j)=>i!==j));}
for(const a of A.values())go(a);
const out={};
for(const [n,T] of S){
 let max=[0,0],count=[0,0],cool=0,ex=[];
 for(const a of T.values()){
  let w=a.slice(1).map((x,i)=>(x-a[i])/2),d=0;
  while(w.some(x=>x>1)){w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));d++;}cool=Math.max(cool,d);
  while(d<39){w=w.slice(1).map((x,i)=>x^w[i]);d++;}
  const s=w.join("");
  for(let c=0;c<=1;c++){const L=Math.max(0,...[...s.matchAll(new RegExp(c+"+","g"))].map(x=>x[0].length));
   if(L>max[c]){max[c]=L;count[c]=0;ex[c]=s;}if(L===max[c])count[c]++;
  }
 }
 out[n]={size:T.size,cool,max,count,ex};
}
return out;
}
const out=census();
const expected={"72":[13696,20,[10,11],[84,66]],"73":[1844,18,[10,11],[10,6]],"74":[154,18,[8,7],[4,10]],"75":[6,15,[3,5],[4,2]]};
for(const [k,{size,cool,max,count}] of Object.entries(out))
 if(JSON.stringify([size,cool,max,count])!==JSON.stringify(expected[k]))throw Error("census "+k);
```
