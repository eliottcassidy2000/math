# Exactly 13 distinct adaptive two-arc contacts for one lie

**Finite-exact.** For the [two-arc Petersen contact code](https://github.com/eliottcassidy2000/math/blob/0401e2af4074e7b82c18d2ae841c621597a50f19/research/heraclitus_five_mark_boundary_petersen_transfer_and_tournament_contact_code.md), an adaptive strategy recovers the entire five-label tournament up to converse from 13 distinct contact queries with at most one arbitrary false reply. No strategy of depth 12 can do so. A [fixed bank needs all 15](https://github.com/eliottcassidy2000/math/blob/49f29cb07d5f149072c9b72b319537240d5356bf/research/heraclitus_petersen_contact_exact_fault_budgets_cyclic_banks.md). This is not [the one-target four-arc seam result](https://github.com/eliottcassidy2000/math/blob/8f34b05ee3b25f6fe49a691b4c42f5cd8878a19d/research/petersen_one_adaptive_seam_exact_ten_reads_20261215.md): both the observable and requested answer differ.

## A small exact game rather than a 512-word state

Let Q be the previously queried edges of the Petersen graph and y its vector of returned bits. The clean Q-words form the cut space L_Q (project the full cut code onto Q), of dimension rank r=10−c(Q), where c counts connected components including isolated vertices. Take any canonical representative s=red_Q(y) modulo L_Q by ordered binary row elimination. If e_i is the unit read at queried edge i, the exact number of possible complete words given at most one lie is
`2^(9−r) [ [s=0] + #{i∈Q : red_Q(e_i)=s} ]`.
Indeed each possible error position defines a distinct proposed clean Q-word; it is feasible exactly when the indicated syndrome matches, and each such word has the same number of extensions. In particular, no-error consistency can coexist with one-lie alternatives along bridges.

The pair (Q,s) suffices for the game of full reconstruction. Changing y by a cut word restricted to Q simply relabels all 512 complete words by a fixed cut, preserving their disagreement counts; the two raw answers at any next edge are either unchanged or swapped. Thus canonicalization does not discard adaptive information. For an unqueried edge j the two successor syndromes are the reductions of s and s+e_j in L_(Q+j). A state wins by depth b iff some next j has **both** possible successor states winning by depth b−1. At most one candidate is a winning terminal state (zero candidates means an impossible reply transcript); with zero budget and more candidates it loses. Prune also when candidate count exceeds 2^b, since each candidate has at least one permissible transcript and terminal leaves have to distinguish them. These steps prove the exhaustive recurrence by induction.

The replay returns false at depths 9,10,11,12 and true at 13. It then independently checks the resulting strategy against the explicit list of 512 words, with no lie or a lie at any of the 13 read positions: 7,168 tests, maximum depth 13. The number of newly expanded memoized states cumulatively through depth 12 was 20,382. No repeated query is permitted. No claim is made for concurrent cyclic-equivariance constraints on the strategy.

## Runnable replay

```js
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!V[i].some(x=>V[j].includes(x)))E.push([i,j]);
const D=(1<<E.length)-1,G=new Uint32Array(9);
E.forEach(([i,j],k)=>{if(i<9)G[i]|=1<<k;if(j<9)G[j]|=1<<k;});
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
const supports=Array(1<<15);
function prep(Q){
 if(supports[Q])return supports[Q];
 const basis=new Uint32Array(15);let rank=0;
 for(const g of G){let x=g&Q;while(x){let b=31-Math.clz32(x);
  if(basis[b])x^=basis[b];else{basis[b]=x;rank++;break;}}}
 function reduce(x){for(let i=14;i>=0;i--)if(((x>>i)&1)&&basis[i])x^=basis[i];return x;}
 const c=new Map([[0,1]]);for(let v=Q;v;v&=v-1){let x=reduce(v&-v);c.set(x,(c.get(x)||0)+1);}
 return supports[Q]={reduce,rank,c};
}
function solve(e,ban=0){
 const memo=new Map(),strategy=new Map();let seen=0;
 function run(Q,s,n){
  const p=prep(Q),c=(p.c.get(s)||0)*(1<<(9-p.rank));if(c<=1)return true;
  if(!n||c>(1<<n))return false;
  const key=Q*2**19+s*16+n;if(memo.has(key))return memo.get(key);
  seen++;
  for(let r=D&~(Q|ban);r;r&=r-1){const b=r&-r,R=Q|b,q=prep(R);
   const a=q.reduce(s),z=q.reduce(s|b);
   if(run(R,a,n-1)&&run(R,z,n-1)){memo.set(key,true);strategy.set(key,b);return true;}
  }
  memo.set(key,false);return false;
 }
 const result=[];for(let n=9;n<=15;n++){let yes=run(0,0,n);result.push([n,yes,seen]);if(yes)break;}

 if(result.at(-1)[0]!==13 || result.at(-2)[1])throw Error("frontier");
 let checks=0,maxDepth=0;
 for(let bits=0;bits<512;bits++){
  let truth=0;for(let i=0;i<9;i++)if((bits>>i)&1)truth^=G[i];
  for(let lie=0;lie<=13;lie++){
   let Q=0,obs=0,n=13,depth=0;
   for(;;){
    const P=prep(Q),syn=P.reduce(obs);
    const key=Q*2**19+syn*16+n,b=strategy.get(key);
    if(!b)break;
    const answer=Number((truth&b)!==0)^Number(depth===lie);
    if(answer)obs|=b;
    Q|=b;n--;depth++;
   }
   maxDepth=Math.max(maxDepth,depth);
   let count=0,last=-1;
   for(let test=0;test<512;test++){
    let w=0;for(let i=0;i<9;i++)if((test>>i)&1)w^=G[i];
    if(pc((w^obs)&Q)<=1){count++;last=test;}
   }
   if(count!==1||last!==bits)throw Error("bad strategy");
   checks++;
  }
 }
 return {result,checks,maxDepth};
}
console.log(JSON.stringify(solve(1)));
```
