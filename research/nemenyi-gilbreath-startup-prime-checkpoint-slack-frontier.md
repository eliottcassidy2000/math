# Absolute prime checkpoints under extra span at startup

For the [eight-append startup panel](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md), require each of the eight selected future endpoints to be prime, but not necessarily consecutive. At each of the 45 starting prefixes through 199, allow the eighth selected endpoint to extend by 2L beyond the actual eighth prime. A **checkpoint** at a named prime means that a hypothetical tape cannot skip that prime if it lies strictly between the start and the last selected endpoint. Use the same checkpoint set for every prefix and require **all eight** new leading values to be binary.

The minimum checkpoint counts for L=0,...,10 are
```
L             0  1  2  3  4  5  6   7   8   9  10
min checks    0  4  4  8  8  8  9  10  11  13  13
optimal sets  1  1  1 16 16  4  2  12  72 520 260
```
Allowing just one extra half-gap unit costs exactly the four checkpoints **5, 7, 11, 23**. Each is individually forced by a distinct bad tape starting at 3 and ending at 31 that skips only that prime. In particular, although skipping 23 gives a sharp counterexample in the [prime-only slack experiment](https://github.com/eliottcassidy2000/math/blob/52f0a358f5b1d3dcff13fbeaade40e6ae82ae8fe/research/lagrange-gilbreath-eight-append-sharp-wheel-span-slack.md), protecting 23 alone is not enough.

| Sole skipped prime | Selected endpoints | Eight new leading values |
|---|---|---|
| 5 | 7,11,13,17,19,23,29,31 | 2,0,1,1,1,1,1,0 |
| 7 | 5,11,13,17,19,23,29,31 | 1,2,0,1,0,1,0,0 |
| 11 | 5,7,13,17,19,23,29,31 | 1,0,2,1,0,1,0,0 |
| 23 | 5,7,11,13,17,19,29,31 | 1,0,1,1,1,1,2,2 |

At L=3 the four additional choices must pick one prime from each of {17,19}, {29,31}, {47,53}, {59,67}; all 16 resulting sets work. At L=6 there are only two optimal extensions of {5,7,11,23}: add 19,31,59,89 and either 47 or 53. This contrasts with the [fixed residue schedule](./nemenyi-gilbreath-eight-gap-minimum-timed-wheel.md): absolute checkpoints retain a missed prime regardless of its rank, whereas a timed residue check excludes a composite at one rank.

## Proof and replay

Enumerate eight-element subsets of each eligible prime interval, folding the same old edge forward in order. Every bad tape yields the support of primes omitted strictly before its actual last selected endpoint. A checkpoint set succeeds exactly if it hits every support. The replay deduplicates these supports, contracts singleton supports, then branches on the smallest remaining support. Each valid set hits that support somewhere, so the search covers every possible solution. It prunes only if its selected count exceeds a known solution. All checkpoints outside this finite union are inert. This is an exact finite adjacency relaxation, not an infinite bound on Gilbreath or on prime gaps.

```js
const s=new Uint8Array(1000),P=[];
for(let p=2;p*p<s.length;p++)if(!s[p])for(let q=p*p;q<s.length;q+=p)s[q]=1;
for(let p=3;p<s.length;p+=2)if(!s[p])P.push(p);
const rows=[];let E=[];
function fold(d,y){let a=[y];for(let x of d){y=Math.abs(y-x);a.push(y)}return a}
for(let n=0;n<=44;n++){
 if(n)E=fold(E,(P[n]-P[n-1])/2);
 rows.push([n,P[n],P[n+8],E]);
}
function check(L){
 let D=new Map(),total=0,bad=0;
 for(const [n,p,last,E] of rows){
  const V=P.slice(n+1).filter(q=>q<=last+2*L);
  function go(k,j,x,d,chosen,failed){
   if(k===8){
    total++;
    if(failed){bad++;const skip=V.filter(t=>t<x&&!chosen.includes(t));
      D.set(skip.join(),skip);}
    return;
   }
   for(let i=j;i<=V.length-(8-k);i++){
    const T=fold(d,(V[i]-x)/2);
    go(k+1,i+1,V[i],T,chosen.concat(V[i]),failed||T.at(-1)>1);
   }
  }
  go(0,0,p,E,[],false);
 }
 const M=[...D.values()],F=M.filter(a=>a.length===1).flat().sort((a,b)=>a-b);
 const residual=M.filter(x=>!x.some(t=>F.includes(t)));
 let min=99,sol=new Set();
 function cover(G,T){
  if(T.length>min)return;
  if(!G.length){
   if(T.length<min){min=T.length;sol.clear();}
   sol.add(T.slice().sort((a,b)=>a-b).join());return;
  }
  G=G.slice().sort((a,b)=>a.length-b.length);
  if(!G[0].length)throw Error("bad consecutive prefix");
  for(const t of G[0])cover(G.filter(a=>!a.includes(t)),T.concat(t));
 }
 cover(residual,[]);
 return [total,bad,D.size,F.length+min,sol.size];
}
const expected=[
 [45,0,0,0,1],[149,5,4,4,1],[245,8,4,4,1],[745,38,22,8,16],
 [1281,78,40,8,16],[2109,178,106,8,4],[4345,465,208,9,2],
 [6255,961,620,10,12],[9159,1551,802,11,72],[15315,2946,1739,13,520],
 [21705,4468,2665,13,260]
];
for(let L=0;L<=10;L++){const got=check(L);if(got.join()!==expected[L].join())throw Error('frontier row '+L);}

```
