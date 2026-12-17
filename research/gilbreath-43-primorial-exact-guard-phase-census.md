# Equal guard budget, unequal number of optimal CRT phases

The [thirteen-site guard optimum](https://github.com/eliottcassidy2000/math/commit/b3c10c3439286112f1ad627224f547d2869ead92) gives the same least modulus 43# to all four 6/12 shapes. They nevertheless split into two classes by the exact number of guarded starting residues on that modulus:
```
outer template and its reflection:  2205
middle template and its reflection: 5386
```
These counts include the forced odd-start class. Their ratio is exactly 5386/2205, about 2.44. The product is already minimal, so this distinguishes phase abundance while holding the guaranteed arithmetic cost fixed. It is not a ratio of actual prime realization counts.

For each odd prime up to 43, exclude residues hitting a marked endpoint, and record the resulting coverage mask of skipped even sites with its multiplicity. The exact recurrence counts phase tuples covering every remaining hole. Retain zero-payoff choices too: a CRT class is determined by the residue at every prime, not only those having a particular assignment of ownership for the holes. The CRT gives a bijection between those tuples and individual residue classes. Reflection x↦96−x takes the start to −start−96 modulo each prime, so preserves the count. The pruning below only uses the union of remaining coverage possibilities and the sum of their maximum sizes. It tests actual masks to count the classes, not a marginal product.

```js
function run(T){
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43],holes=Array.from({length:47},(_,i)=>2+2*i).filter(x=>!T.includes(x)),full=(1n<<BigInt(holes.length))-1n;
const pop=m=>{let n=0;for(;m;m&=m-1n)n++;return n};
const G=P.map(p=>{const M=new Map();for(let r=0;r<p;r++)if(T.every(x=>(x+r)%p)){let b=0n;holes.forEach((x,i)=>{if((x+r)%p===0)b|=1n<<BigInt(i)});M.set(b,(M.get(b)??0)+1);}return {p,M,max:Math.max(...[...M.keys()].map(pop))};}).sort((a,b)=>b.max-a.max||a.p-b.p);
const S=[...G.map(()=>new Map()),new Map()], U=Array(G.length+1).fill(0n),K=Array(G.length+1).fill(0);
for(let i=G.length-1;i>=0;i--){U[i]=U[i+1];for(const a of G[i].M.keys())U[i]|=a;K[i]=K[i+1]+G[i].max;}
function count(i,m){if(i===G.length)return m?0n:1n;if((m&U[i])!==m||pop(m)>K[i])return 0n;if(S[i].has(m))return S[i].get(m);let v=0n;for(const [a,k] of G[i].M)v+=BigInt(k)*count(i+1,m&~a);S[i].set(m,v);return v;}
const result=count(0,full);return [String(result),S.reduce((s,a)=>s+a.size,0)];
}
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96]];
if(T.map(x=>run(x)[0]).join()!=="2205,5386"||
 T.map(x=>run(x.map(y=>96-y))[0]).join()!=="2205,5386")throw Error("phase count");
```
