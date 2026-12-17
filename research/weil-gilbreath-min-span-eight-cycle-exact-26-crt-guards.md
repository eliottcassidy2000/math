# Both minimum-span induced eight-cycles require 26 extra CRT guards

The [induced eight-cycle frontier](https://github.com/eliottcassidy2000/math/blob/28e0b33a32833afe72892070229f6f660747f678/research/weil-gilbreath-induced-eight-cycle-gap-span-pareto-front.md) has two placements at minimum half-span 173:
```
(0,6,12,18,101,125,155,173)
(0,12,24,30,119,125,167,173).
```
For each placement and for each available choice of the free holes at 3, 5, and 7, a CRT preblocking plan needs exactly **26 additional guard primes**. This is one less than the independently proved [27 at the minimum-gap placement](https://github.com/eliottcassidy2000/math/blob/8208b3cd52cc409abc3623c9045b78bb965f69f9/research/gilbreath-sharp-eight-cycle-exact-27-crt-guards.md), whose half-span is 181. The two placements here have the same eight prime guard labels, but have different free-hole branches.

A hole r mod p means prescribing the start to be −2r mod p, so every unmarked half-slot congruent to r is forced composite at sufficiently large starts. It is legal only if none of the eight marked sites lies in that hole. Reflection is a bijection of guard plans, so the budgets are unchanged under reversal.

| Second site | Free holes at (3,5,7) | Residual sites | Budget-25 search nodes | Matching leaves | Matching states |
|---:|---|---:|---:|---:|---:|
| 6 | (1,4,2) | 73 | 73,970 | 6,292 | 17,626 |
| 12 | (1,1,1) | 72 | 252,977 | 22,565 | 86,527 |
| 12 | (1,1,4) | 72 | 88,004 | 6,714 | 32,448 |

The replay enumerates every legal small-prime branch. All three budget-25 searches fail; independent direct substitution checks each supplied budget-26 bank.

## Why the matching comparison is exact

Use the extraction method of the cap-122 proof. In any hypothetical bank, sweep its selected primes in increasing order, extracting a hole only when it hits at least three sites not yet covered by extracted holes. There are finitely many candidates: a prime larger than the entire half-span cannot hit two sites, let alone three. All selected but postponed guards hit at most two sites of the final residual.

The search enumerates extracted holes and skips; any actual policy of extraction occurs among its branches. An extracted hole of marginal size z contributes z−2 to the gain over a two-per-guard budget. Summing each remaining prime's maximum positive gain against the *current* residual can only overestimate later gain, so pruning when that optimistic sum is too small is safe. Once extraction ends, let n be the residual size and k the remaining budget. Assign each site to one guard of a putative solution. At least n−k guards must have two assigned sites, forming edges of a matching with distinct prime colors. Conversely such a matching, plus private fresh primes for uncovered singletons, produces a cover of size at most k. The matching uses only unused primes and may designate a pair from a higher hit, which is safe because extra covered sites do not affect feasibility. The exact matching recursion branches at a least-choice site, trying all possible matches and the option of leaving it unmatched.

Thus the minimum-span frontier wins both the span objective and this discrete CRT-budget comparison, at the price of a larger maximum adjacent gap. These are preblocking certificates; they do not supply starting primes or assert any consecutive occurrence. This distinguishes named [junction costs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md), [a common finite cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/delayed-congruence-envelope-collapse.md), and [separate congruence precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md).

## Exact replay and upper certificates

```js

function solver(S){
 const H=S.at(-1), P=[];for(let p=2;p<=H;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
 const holes=p=>Array.from({length:p},(_,i)=>i).filter(r=>!S.some(x=>x%p===r));
 const tab=Uint8Array.from({length:65536},(_,i)=>i.toString(2).replace(/0/g,"").length);
 const pop=x=>{let n=0;for(;x;x>>=16n)n+=tab[Number(x&65535n)];return n};
 const small=[3,5,7].reduce((a,p)=>a.flatMap(v=>holes(p).map(h=>[...v,h])),[[]]);
 const cases=small.map(a=>{
  const U=Array.from({length:H+1},(_,i)=>i).filter(x=>!S.includes(x)&&a.every((h,i)=>x%[3,5,7][i]!==h));
  const bits=U.map((_,i)=>1n<<BigInt(i)),all=(1n<<BigInt(U.length))-1n;
  const R=P.filter(p=>p>7).map(p=>[p,holes(p).map(r=>{let m=0n;for(let i=0;i<U.length;i++)if(U[i]%p===r)m|=bits[i];return [r,m,pop(m)]}).filter(x=>x[2]>=2)]);
  const T=R.map(([p,v],i)=>[p,v.filter(x=>x[2]>2),i]).filter(x=>x[1].length);
  return {a,U,bits,all,R,T};
 });
 function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
 function exact(o,K){
  const {a,U,bits,all,R,T}=o,goal=U.length-2*K;let leaves=0,states=0,branches=0,A=[];
  let B=Array.from({length:R.length},(_,i)=>1n<<BigInt(i)), match=[];
  function tail(m,k,used){
   ++leaves;const need=pop(m)-k;if(need<=0){match=[];return true;}
   const X=U.map(()=>[]);
   for(let i=0;i<R.length;i++)if(!(used&B[i]))for(let [r,b] of R[i][1]){
     const x=m&b;if(pop(x)<2)continue;let V=[];for(let j=0;j<U.length;j++)if(x&bits[j])V.push(j);
     for(let j=0;j<V.length;j++)for(let l=j+1;l<V.length;l++){X[V[j]].push([V[l],i,r]);X[V[l]].push([V[j],i,r]);}
   }
   match=[];function dfs(m,z,v){
    ++states;if(!z)return true;if(pop(m)<2*z)return false;
    let d=Infinity,j=-1,N=[];
    for(let i=0;i<U.length;i++)if(m&bits[i]){let A=X[i].filter(([k,q])=>(m&bits[k])&&!(v&B[q]));if(A.length<d){d=A.length;j=i;N=A;if(!d)break;}}
    m^=bits[j];for(const [k,q,r] of N){match.push([R[q][0],r,j,k]);if(dfs(m^bits[k],z-1,v|B[q]))return true;match.pop();}
    return dfs(m,z,v);
   }return dfs(m,need,used);
  }
  let sol=null;
  function go(i,m,c,f,v){
   ++branches;if(c>K)return false;let b=f;
   for(let j=i;j<T.length;j++){let mx=0;for(const [r,rMask] of T[j][1])mx=Math.max(mx,pop(rMask&m)-2);b+=mx;}
   if(b<goal)return false;
   if(i===T.length){
    if(!tail(m,K-c,v))return false;
    sol=[...A,...match.map(([p,r])=>[p,r])];let h=H+1;
    for(let j=0;j<U.length;j++)if(!sol.some(([p,r])=>U[j]%p===r)){while(!prime(h))h++;sol.push([h++,U[j]]);}
    return true;
   }
   const [p,Q,j]=T[i];
   for(const [r,b] of Q){let n=pop(b&m);if(n<=2)continue;A.push([p,r]);if(go(i+1,m&~b,c+1,f+n-2,v|B[j]))return true;A.pop();}
   return go(i+1,m,c,f,v);
  }
  const yes=go(0,all,0,0,0n);return {a,n:U.length,K,yes,sol,branches,leaves,states};
 }
 return {cases,exact};
}
const rows=[{"S":[0,6,12,18,101,125,155,173],"upper":[[[1,4,2],[[11,3],[13,1],[17,5],[19,1],[23,2],[29,17],[31,2],[37,13],[41,1],[47,26],[83,60],[61,1],[97,35],[67,41],[59,19],[53,4],[89,63],[71,45],[107,15],[43,21],[127,11],[73,8],[109,38],[103,68],[79,32],[179,98]]]],"lower":[[[1,4,2],73,73970,6292,17626]]},{"S":[0,12,24,30,119,125,167,173],"upper":[[[1,1,1],[[11,3],[13,6],[17,2],[19,1],[23,14],[29,6],[31,13],[37,17],[41,27],[73,59],[43,31],[103,5],[71,1],[47,42],[67,23],[79,65],[109,38],[61,18],[59,48],[89,9],[97,62],[53,52],[131,33],[107,63],[179,95],[181,114]]],[[1,1,4],[[11,3],[13,3],[17,2],[19,8],[23,2],[29,5],[31,15],[37,17],[43,35],[101,33],[71,1],[79,4],[73,59],[53,4],[89,9],[107,45],[67,62],[41,23],[59,31],[61,38],[47,20],[109,44],[97,50],[179,75],[181,89],[191,93]]]],"lower":[[[1,1,1],72,252977,22565,86527],[[1,1,4],72,88004,6714,32448]]}];
for(const {S,upper,lower} of rows){
 const q=solver(S), all=q.cases.map(o=>q.exact(o,25));
 const stats=all.map(x=>[x.a,x.n,x.branches,x.leaves,x.states]);
 if(all.some(x=>x.yes)||JSON.stringify(stats)!==JSON.stringify(lower))throw Error('lower');
 for(const [a,bank] of upper){
  const Q=[[3,a[0]],[5,a[1]],[7,a[2]],...bank],H=S.at(-1);
  if(bank.length!==26||new Set(Q.map(([p])=>p)).size!==29)throw Error('size');
  for(const [p,r] of Q){for(let d=2;d*d<=p;d++)if(p%d===0)throw Error('prime');
    if(S.some(x=>x%p===r))throw Error('mark');}
  for(let j=0;j<=H;j++)if(!S.includes(j)&&Q.every(([p,r])=>j%p!==r))throw Error('cover');
 }
 console.log(S,stats);
}

```
