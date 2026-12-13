# A mixed noisy parity triangle beats either fixed choice of read bank

Let x and y be independent color bits. The gap reads z=x XOR y directly. Price x at a, y at b, and z at c; an adversary can falsify up to e replies, and repeat reads are allowed. This is the smallest cyclic marked endpoint-read graph. [Riemann independently settled the independent-coordinate pricing rule](https://github.com/eliottcassidy2000/math/blob/cf4e0ee172822c66df1375e61a7ba85a28f062d9/research/gilbreath-weighted-adaptive-parity-repeated-reads.md) while this note was developed. Here the new point is that the optimum cannot in general be found by choosing one of the two banks in advance.

**A branching bank.** With e≥1 and a≥2b, read x until either e+1 copies of one answer or an exactly balanced e/e report. In the balanced case all e lies have been spent and x is still unknown; read z once at price c. In the other case, the certified x has a minority of ℓ≤e−1 answers; finish y by a majority of 2(e−ℓ)+1 replies. Its total cost there is (e+1+ℓ)a+(2e−2ℓ+1)b, at most 2ea+3b. The adaptive cost is thus at most **2ea+max(c,3b)**. The independent color bank alone costs 2ea+a+b when a≥2b; the direct bank costs (2e+1)c. Whenever a≥2b, a<c<a+b, and c≥3b, switching banks strictly beats both, at every positive e. Actual consecutive primes are not assumed in this finite observation model.

**Exact instance.** At (a,b,c)=(5,2,6), one lie costs **16** with the mixed graph, compared with 17 for colors alone and 18 for gaps alone. To see the lower bound with budget 15, follow zero replies until both single-bit flips would require at least two lies. If q_C is the number of gap queries by then, consider three cases:
- q_C=0: at least two queries of each color have already cost 14; switch the last critical answer, and either possible single-bit ambiguity requires another read costing at least 2.
- q_C=2: by budget 15 no x has been read; switch the second gap reply and ambiguity between zero and the x-flipped tape requires another query distinguishing them (at least 5).
- q_C=1: at least one of each color has already cost 13. If the critical answer crosses the x cut, switch it and another x-cut read costs at least 5. Otherwise, either at least 15 was already spent, or exactly one of each read was made, with y queried last. Give reply 1 on y so the transcript is x=0, y=1, z=0. The remaining budget only buys one y read, and reply 1 to it leaves (x,y)=(0,1) and (1,1) both possible, with opposite targets. (If the critical query is z in the three-read case, it crosses x and falls under the preceding alternative.)
There cannot be three gap queries with budget 15. The same exact state recursion below gives 26 and 36 for two and three lies, without claiming an all-e lower bound.

```javascript
function triangle(w,e){const values=[[0,0,0],[0,1,1],[1,0,1],[1,1,0]],memo=new Map;function q(a){const k=a.join(",");if(memo.has(k))return memo.get(k);let exist=0;for(const b of values){let d=0;for(let j=0;j<3;j++)d+=a[2*j+1-b[j]];if(d<=e)exist|=1<<b[2];}if(exist!==3)return 0;let best=Infinity;for(let j=0;j<3;j++){if(Math.max(a[2*j],a[2*j+1])>e)continue;const b=a.slice(),c=a.slice();b[2*j]++;c[2*j+1]++;best=Math.min(best,w[j]+Math.max(q(b),q(c)));}memo.set(k,best);return best}return q([0,0,0,0,0,0]);}
for(let e=1;e<=3;e++)if(triangle([5,2,6],e)!==10*e+6)throw new Error(e);
```

## Forest baseline, independently derived

With independent bits and prices w₁≥⋯≥wₙ, let W=Σwᵢ and D=maxᵢ(wᵢ−Σⱼ₍ⱼ₎>ᵢwⱼ), where the subtracted sum is over later bits. The adaptive optimum is (e+1)W+eD; the fixed optimum is (2e+1)W. For a forest of endpoint-pair queries it applies to the unique T-join, since forest edge differences of arbitrary vertex labels are independent. The gap/colour mixed triangle above shows what fails when a marked alternative path is allowed.

**Upper bound.** Finish the bits in decreasing price order. If the leftover allowance is E, stop the current bit as soon as either answer appears E+1 times. The winning answer is correct, so the observed minority size ℓᵢ is exactly the number of lies spent and can be deducted. The ith block costs (E+1+ℓᵢ)wᵢ. Expanding E=e−Σ_(j<i)ℓⱼ gives total (e+1)W+Σℓᵢ(wᵢ−Σ_(j>i)wⱼ), at most the claimed value.

**Lower bound with fully arbitrary interleaving.** On the zero transcript the algorithm must get at least e+1 replies from every bit: otherwise flipping that bit is still consistent. Order the bits by when each first reaches e+1 replies. For any chosen bit i, switch the reply on its (e+1)st query from 0 to 1 and answer 1 to every further read of it, answering 0 elsewhere. The all-zero input and the input with only i flipped remain simultaneously possible until at least e more reads of i. Also, every later bit must be read at least once: before any such bit is read, flipping it on top of the i-flipped tape would still explain every observed reply using the same e lies already spent on i. Earlier finished bits already cost e+1 full replies each. Hence for any i this branch costs at least (e+1)W+e(wᵢ−Σ_(j>i)wⱼ), where the ordering is the original all-zero ordering. Of all orders, decreasing price minimizes that maximum. Indeed if two adjacent prices a≥b have suffix mass S, order (b,a) has maximum a−S; order (a,b) has maximum max(a−b−S,b−S)≤a−S. Other terms stay fixed.

For fixed reads two tapes differing in one bit must have their truthful transcripts at Hamming distance at least 2e+1. Each bit must therefore be read that many times; majority meets the bound.

**Example and lost mark.** For prices 5 and 2 and one lie, the optimum is 17 adaptive versus 21 fixed. Taking two full scans then budgeting an additional read at the maximum price would give 19, too high. Early detection at the expensive bit spends a lie and removes a later paid read. For equal costs, D is the price of one read, recovering the unit formula. The forest reduction uses independent edge marks, not just the total cost of one optimum bank. On cyclic banks, an alternate path can certify an expensive edge, so this proof does not settle the general weighted mixed-read problem or its application to a prime-gap filter. See the [mixed gap/endpoint bank](https://github.com/eliottcassidy2000/math/commit/e05a8b12ea93c000cbfa0c3f37c9e351204d40fd) for that geometric distinction.

**Independent finite replay.** Enumerate the costed decision tree up to its consistent-input sufficient statistics (two reply counts at every bit). Ignore reads of already determined bits: a truthful answer on such a coordinate is predictable, and a worst-case lower bound may always insist on that answer. The following checks 128 price/error cases (up to four bits, three lies).

```javascript
function opt(w,e){const n=w.length,B=2*e+2, memo=new Map;const solve=(a)=>{const key=a.join(',');if(memo.has(key))return memo.get(key);let best0=1e6,best1=1e6;for(let x=0;x<(1<<n);x++){let c=0;for(let i=0;i<n;i++)c+=a[2*i+(1-((x>>i)&1))];let p=x.toString(2).split('1').length%2;if(p)best1=Math.min(best1,c);else best0=Math.min(best0,c);}if(best0>e||best1>e)return 0;let ans=1e6;for(let i=0;i<n;i++)if(Math.max(a[2*i],a[2*i+1])<=e){const l=a.slice(),r=a.slice();l[2*i]++;r[2*i+1]++;ans=Math.min(ans,w[i]+Math.max(solve(l),solve(r)));}memo.set(key,ans);return ans;};return solve(w.flatMap(()=>[0,0]))}
for(let n=1;n<=4;n++)for(let e=0;e<=3;e++)for(let z=0;z<8;z++){
  const w=Array.from({length:n},(_,i)=>1+(13*z+11*i+3*i*z+i*i)%17).sort((a,b)=>b-a);
  const W=w.reduce((a,b)=>a+b,0);
  const D=Math.max(...w.map((a,i)=>a-w.slice(i+1).reduce((x,y)=>x+y,0)));
  if(opt(w,e)!==(e+1)*W+e*D)throw new Error([w,e]);
}
```
