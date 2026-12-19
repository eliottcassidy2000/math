# The first five nonrigid strong witnesses on the sevenfold prime lane

Extending [Euler's second threshold](https://github.com/eliottcassidy2000/math/blob/c772de48fe9f76feef918c58c41d554314dd0900/research/euler-chan-pak-second-nonrigid-sevenfold-prime.md), the complete list below p=2781 of primes p≥5 with a nonrigid strong tournament having 7p Hamilton paths is
```
p                 593   827   2113   2297   2531
isomorphism types   2     2      2      4      2
```
All have automorphism group C7. A second deduction holds at *any* count: a single rotating seven-orbit of Paley type, uniformly attached to outside vertices, forces the count to be divisible by **21**, not just 7.

## Compress the rotating module into a block counter

Fix the ordered list of vertices outside the orbit. An expanded Hamilton path alternates singleton outsiders and maximal nonempty blocks of orbit vertices. For k orbit blocks, the exact internal weight W_k counts permutations of the seven vertices with k−1 separators; every internal arc not separated must point forward. If a permutation has b backward arcs, its contribution is binom(6−b,k−1−b), interpreted as zero unless 0≤b≤k−1. The two W vectors for k=1,…,7 are
```
{1,2,3}: 175, 1638, 6678, 15120, 20160, 15120, 5040
{1,2,4}: 189, 1638, 6678, 15120, 20160, 15120, 5040
```
No other local information about the orbit is needed. At an interior outsider gap i,j, one may use i→j directly or traverse one block if i→module→j; both choices can be legal, and the initial and final gaps have their respective one-sided test. A subset DP of the outsiders tracks their last vertex and the number of inserted blocks and multiplies by W_k only at the end. This counts exactly, because the decomposition into blocks is unique. In particular the Paley vector is divisible entry-by-entry by 21, proving the divisibility obstruction. The difference of the two module reads is exactly 14 times the count of arrangements with a *single* block, equivalently 14 times the number of Hamilton paths in the quotient.

## Bound the quotient size and count the isomorphism types

The prime-frontier reduction already rules out every automorphism group but 1 and C7. Two moved orbits cost at least 175² Hamilton paths, which is larger than 7·2781. Thus the unique moved orbit is a module, and the quotient is strong. A strong four-set through its mark exists whenever the quotient has order≥4.

If a strong marked set S is proper, either a mixed outsider extends it by one, or a pair gives the uniform strong extension S→a→b→S, as in Euler's proof. The subset count gives the absolute minimum 2781 (after division by seven) for a strong marked seven-set. For the uniform extension from sets of sizes 4, 5, 6 the respective minima are 13201, 31827, 78225. Thus under the cutoff successively extend 4→5→6: if the quotient is larger than six, the next extension contradicts one of those minima. Quotients of order 1 or 3 give no prime in the listed range, and order 2 is not strong.

Generate rooted quotient isomorphism classes by adjoining one vertex with all possible incidence patterns and taking the lexicographically smallest arc word over permutations fixing the mark; include nonstrong parents so deletion is unrestricted. The unique moved orbit is intrinsic under isomorphisms, so rooted quotient isomorphism is necessary and sufficient when the cyclic module type is fixed. The replay checks all rooted types through seven (4,12,48,296,3040 types at orders 3 through 7), both module types, and the stated cutoffs. The count is finite and exact, not a coverage theorem for the rigid prime lane.

```js
(function(){
function moduleWeights(S){
 const W=Array(8).fill(0);
 function visit(used,last,breaks){if(used===127){for(let k=breaks+1;k<=7;k++){let q=1;for(let i=1;i<=k-1-breaks;i++)q=q*(7-k+i)/i;W[k]+=Math.round(q);}return;}
 for(let i=0;i<7;i++)if(!(used>>i&1))visit(used|1<<i,i,breaks+(last>=0&&!S.includes((i-last+7)%7)?1:0));}
 visit(0,-1,0);return W;
}
function count(q,W){const n=q.length-1,B=1<<n,dp=new Float64Array(B*n*8);
 for(let i=0;i<n;i++){const j=((1<<i)*n+i)*8;dp[j]=1;if(q[0]>>(i+1)&1)dp[j+1]=1;}
 for(let s=1;s<B;s++)for(let i=0;i<n;i++)if(s>>i&1){
 const z=(s*n+i)*8,row=q[i+1], enters=row&1;
 for(let j=0;j<n;j++)if(!(s>>j&1)){const off=(((s|1<<j)*n+j)*8), direct=row>>(j+1)&1, via=enters&&(q[0]>>(j+1)&1);
 for(let k=0;k<=Math.min(n,7);k++){const x=dp[z+k];if(!x)continue;if(direct)dp[off+k]+=x;if(via&&k<7)dp[off+k+1]+=x;}
 }}
 let ans=0;for(let i=0;i<n;i++){const z=((B-1)*n+i)*8;for(let k=0;k<8;k++)ans+=dp[z+k]*(W[k]+((q[i+1]&1)&&k<7?W[k+1]:0));}return ans;
}
function strong(q){const all=(1<<q.length)-1;let f=1,b=1;for(let t=0;t<q.length;t++)for(let i=0;i<q.length;i++){if(f>>i&1)f|=q[i];if(q[i]&b)b|=1<<i;}return f===all&&b===all;}
function rooted(q){const n=q.length;let best=Infinity;const tmp=[0];function rec(mask,v){if(tmp.length===n){if(v<best)best=v;return;}for(let j=1;j<n;j++)if(!(mask>>j&1)){let x=v;for(const i of tmp)x=2*x+(q[i]>>j&1);tmp.push(j);rec(mask|1<<j,x);tmp.pop();}}rec(1,0);return best;}
function expand(a,z){const n=a.length,b=[...a,0];for(let j=0;j<n;j++)if(z>>j&1)b[j]|=1<<n;else b[n]|=1<<j;return b;}
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
const W=[[1,2,3],[1,2,4]].map(moduleWeights),res={};let old=[[0]];
for(let n=2;n<=7;n++){const next=new Map();for(const q of old)for(let z=0;z<1<<(n-1);z++){const b=expand(q,z),p=rooted(b);if(!next.has(p))next.set(p,b);}old=[...next.values()];if(n<3)continue;let min=Infinity, minUniform=Infinity;const good=new Map();
 for(const [k,q] of next)if(strong(q)){
 for(let ty=0;ty<2;ty++){const w=W[ty],h=count(q,w);if(h%7)throw Error('orbit');const r=h/7;min=Math.min(min,r);const a=[...q,1<<(n+1),(1<<n)-1];for(let i=0;i<n;i++)a[i]|=1<<n;minUniform=Math.min(minUniform,count(a,w)/7);
 if(prime(r)){if(!good.has(r))good.set(r,[]);good.get(r).push([k,ty]);}}}
 res[n]={types:next.size,min,minUniform,primes:[...good].sort((a,b)=>a[0]-b[0]).slice(0,30)};
}
const cutoff=2781;
const small=new Map();for(const n of [3,4,5,6])for(const [p,bank] of res[n].primes)if(p<cutoff)small.set(p,bank.length+(small.get(p)||0));
const actual=[...small].sort((a,b)=>a[0]-b[0]);
if(JSON.stringify(actual)!=="[[593,2],[827,2],[2113,2],[2297,4],[2531,2]]")throw Error("frontier");
if(res[7].min!==cutoff||res[4].minUniform!==13201||res[5].minUniform!==31827||res[6].minUniform!==78225)throw Error("cutoff");
return {W,actual};
})();
```
