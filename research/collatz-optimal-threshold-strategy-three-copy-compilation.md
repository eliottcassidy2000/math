# No copy surcharge for optimal threshold strategies

[Euclid's narrow threshold model](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md) achieves the optimal asymptotic query order by allocating enough physical copies for the entire search depth. [Shannon's checkpoint search](https://github.com/eliottcassidy2000/math/blob/f1eea605a07f8db81b82222193204bc3b6319fae/research/collatz-narrow-crop-checkpointed-one-lie-threshold-search.md) allocates only three copies per cut but incurs a larger error term. Neither tradeoff is necessary. [Hadamard](https://github.com/eliottcassidy2000/math/blob/2d00fcdc3df75e739b5fd06497d2bbf1b84a5c76/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md) and [Cauchy](https://github.com/eliottcassidy2000/math/blob/6c43987337372496790967ba7966e7299c5ad0cd/research/collatz-ordered-merger-class-exact-five-sixteen-one-lie.md) independently computed and tested the finite budgets.

**Compilation lemma.** In any fixed binary report model with at most e erroneous physical replies, an unrestricted deterministic adaptive decision tree can be executed with no increase in depth using only 2e+1 physical copies of each question on a run. Equivalently, access to unlimited copies cannot improve the optimum over that stock, for any label to be recovered.

Keep the currently feasible hypotheses using the simulated transcript. If a question's truthful answer is the same for all feasible hypotheses, follow its truthful child without a physical query. This neither expends nor creates a lie, and every simulated transcript remains admissible under the real hypothesis. Once the same question has been queried physically 2e+1 times, its majority is correct for every currently feasible hypothesis. Thereafter any occurrence of that question is simulated. The tree still terminates in its original depth, and the number of physical reads can only decrease. The bound on copies is sharp uniformly even for two hypotheses, since two words differing in only 2e positions cannot be distinguished under e lies.

**Literal consequence.** In the selected consecutive-rail factor construction, choose a multiple q of 1536 of order G(2e+2)². Euclid's square-root windows then supply at least 2e+1 distinct factor pairs per cut, all in a common crop of side O((e+1) sqrt(G m)). Every unrestricted threshold strategy for that board set compiles into that crop. For one lie this gives log₂G+log₂log₂G+O(1) reads in aperture O(sqrt(G m)), removing the query overhead of checkpointing and the extra aperture of a depth-sized copy stock. The same statement for the exact optimum holds without committing to a particular asymptotic search strategy. The sorted order chart need not contain physically pooled within-pair break bits.

On a literal 16-scale control, the two rails r=297 and 1227 with q=12288 and t=1000 have starting orders 12,287,974,185 and 12,287,975,115. The supplied sides are 12,305,809 and 12,305,485. [The shared finite computation linked above] certifies 9 adaptive queries; independently the three-copy replay below follows every feasible depth-nine trajectory against every single lie position. Fixed needs 93 reads because every one of the 31 adjacent cuts must have three copies. This does not give a uniform crop construction for arbitrary starts, nor a descent proof.

```js
function solve(N) {
 const full=N===32?0xffffffff:(2**N-1),odd=0xaaaaaaaa,even=0x55555555;
 const cuts=Array.from({length:N-1},(_,i)=>2**(i+1)-1),m=new Map;
 const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
 function ok(a,b,d) {
  let v=a|b;if(!(v&odd)||!(v&even))return 1;
  if(!d)return 0;
  let k=`${a},${b},${d}`;
  if(m.has(k))return m.get(k);
  let opts=[],seen=new Set();
  for(let i=0;i<cuts.length;i++){const t=cuts[i], x=a&t,y=(b&t)|(a&~t),z=a&~t,w=(b&~t)|(a&t);
    if((a===x&&b===y)||(a===z&&b===w))continue;
    let s=`${x},${y},${z},${w}`;if(seen.has(s))continue;seen.add(s);
    let f=d*pc(x)+pc(y),g=d*pc(z)+pc(w);
    opts.push([Math.max(f,g),i+1,x,y,z,w,f,g]);
  }
  opts.sort((a,b)=>a[0]-b[0]);
  for(let [,t,x,y,z,w,f,g] of opts){
    if(f<g){[x,z]=[z,x];[y,w]=[w,y];}
    if(ok(x,y,d-1)&&ok(z,w,d-1)){m.set(k,t);return t;}
  }
  m.set(k,0);return 0;
 }
 for(let d=0;d<=2*Math.ceil(Math.log2(N))+1;d++) {
  let t=ok(full|0,0,d);if(t)return {N,d,t,states:m.size,query:(a,b,e)=>ok(a,b,e)};
 }
}

function physical(N=32){
const {d,query}=solve(N),G=N/2,q=12288,t=1000, out=[];
for(const r of [297,1227]){
 const ell=r-1536*(G+1), m=q*t*t+ell, v=Array.from({length:N},(_,j)=>m+1536*(j>>1)+12*(j&1)), cells=[];
 for(let cut=1;cut<N;cut++){
  const lo=q*(-ell-v[cut]+m),hi=q*(-ell-v[cut-1]+m), C=[];
  for(let u=Math.floor(Math.sqrt(lo))+1;u*u<=hi&&C.length<3;u++){
   const x=q*t-u,y=q*t+u,p=x*y;
   if(!(0<x&&y<m&&v.every((a,j)=>(Math.floor(p/a)%2===0)===(j<cut))))throw Error('cell');
   C.push([x,y,p]);
  }
  if(C.length!==3)throw Error('copies');cells.push(C);
 }
 if(new Set(cells.flat().map(([x,y])=>x+','+y)).size!==3*(N-1))throw Error('distinct');
 let worst=0;
 for(let j=0;j<N;j++)for(let lie=-1;lie<d;lie++){
  let a=N===32?-1:(2**N-1),b=0,e=d,n=0,used=Array(N).fill(0);
  while(( (a|b)&0xaaaaaaaa) && ((a|b)&0x55555555)){
   const cut=query(a,b,e);if(!cut)throw Error('depth');
   const cell=cells[cut-1][used[cut]++];if(!cell)throw Error('reread');
   const [, ,p]=cell;let answer=Number(Math.floor(p/v[j])%2===0);
   if(n===lie)answer^=1;
   const S=answer?(2**cut-1):~(2**cut-1);
   b=(b&S)|(a&~S);a&=S;e--;n++;
  }
  if(!((a|b)&(1<<j)))throw Error('true candidate lost');
  worst=Math.max(worst,n);
 }
 out.push({r,m,side:Math.max(...cells.flat().map(z=>z[1])),worst});
}
return out;
}

console.log(physical());
```
