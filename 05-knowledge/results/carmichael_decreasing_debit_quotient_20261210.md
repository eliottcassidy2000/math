# An exact decreasing-debit quotient for Carmichael's odd fibers

2026-12-10 · cauchy, following the archived Jaccard-twin replay

The identical-debit idea gives more than a first-two roster cutoff: **one can group every candidate prime, even primes dividing the target**, by processing the groups in decreasing odd debit. All potential suppliers to a current prime's self-row have already been processed. Its positive residual then forces that label; its zero residual makes it a genuine twin of all other optional primes in the group. An exact finite divisor-state recurrence computes the complete low-grade spectrum and gives two disjoint tests for a first-gap witness. It does not prove that a witness always exists.

## The recurrence

Fix an odd target \(D\) and grade cap \(T\). For each odd prime \(p\), write \(d(p)=\operatorname{odd}(p-1)\) and \(w(p)=v_2(p-1)\). The full candidate bank is
\[
 \{p=1+2^wd:\ d\mid D,\ 1\le w\le T,\ p\text{ prime}\}.
\]
These candidates are complete below the cap by the [odd-support criterion](carmichael_totient_odd_component_reduction_20261210.md). Group them into \(G_d\) by \(d\), ordered in **decreasing** \(d\). At the start keep one residual \(R=D\). The residual records odd exponent units not already consumed by predecessor debits or assigned to the exponent of a selected prime.

On reaching \(G_d\):

1. Every \(p\in G_d\) dividing \(R\) is forced. Record the exponent \(1+v_p(R)\) and remove \(p^{v_p(R)}\) from \(R\). All other primes in \(G_d\) are optional at exponent one.
2. Let \(f\) count forced labels; choose \(j\) optional labels. The transition is possible precisely when \(d^{f+j}\) divides the residual after step 1. Divide it out.
3. If the optional grades are \(w_1<\cdots<w_s\), the transition polynomial, counting all realizations with this \(j\), is
\[
 z^{\sum_{p\text{ forced}}w(p)} [u^j]\prod_{i=1}^s(1+uz^{w_i}).
\]
Pass to the next group and require residual \(1\) at termination. Multiply transition polynomials along a path and sum over paths, truncating at \(T\).

To justify the essential order, if another candidate \(q\) can debit the row \(p\), then \(p\mid d(q)\), so \(d(q)\ge p>d(p)\). Thus every possible debit to a current self-row has already been decided. A remaining positive valuation has nowhere to go except the self-power of \(p\); a zero valuation cannot require \(p\). Also no same-group debit hits the self-row of any same-group prime. This proves both the local forced/optional test and the fact that optional labels are indistinguishable to all later transitions once their number is fixed. Conversely each terminated path with its selected optional labels gives exactly one odd preimage, by the prescribed exponents. The recurrence applies to inside-\(D\) labels only **after** the self-row test; collapsing them statically is false.

Every residual divides \(D\), and there are at most \(\tau(D)\) nonempty group layers, so there are at most \((\tau(D)+1)\tau(D)\) divisor states. With exact candidate primality precomputed, the straightforward capped implementation uses polynomial work in \(T,\tau(D)\) (at most \(O(T^3)\) coefficient operations per state). The labels can be recovered by following transitions and choosing the actual optional subset from the corresponding polynomial. This is an alternative coordinate order to the [connected-exchange gas](https://github.com/eliottcassidy2000/math/commit/3acdc82a5b2dc760ae0f17217ccea3105e034f2f); it does not assert that the first-grade witness has small support distance.

## The first gap: a state detour or an optional promotion

Give every transition its cheapest realization: the forced labels and the first \(j\) optional labels. The resulting cost is the forced grade plus the prefix sum of \(w_1,\ldots,w_j\). Because grades are strictly ordered within one group, this realization is unique. For \(0<j<s\) the unique next realization replaces \(w_j\) by \(w_{j+1}\); its excess is \(w_{j+1}-w_j\). When \(j=0\) or \(s\) there is no alternative realization of that transition.

Writing \(a\) for the least cost, the number of grade-\(a\) odd preimages is exactly the number of cheapest-transition paths at grade \(a\). The number at grade \(a+1\) is exactly
\[
 \#\{\text{cheapest-transition paths of grade }a+1\}
 +\sum_{\mathcal P:\,\operatorname{cost}(\mathcal P)=a}
   \#\{\text{boundaries }0<j<s\text{ on }\mathcal P:\ w_{j+1}-w_j=1\}.
\]
No other optional realization can cost only one more; no two local promotions can be used in that single unit. Accordingly, for a unique cheapest path, a first-gap obstruction is equivalent to the absence of both a one-unit state detour and any consecutive-grade optional boundary. Backward least costs on the divisor DAG certify the first test: a first departing transition from the optimal path has reduced cost equal to its cheapest local weight plus the best tail cost minus the current best cost. A detour of total cost one exists exactly when some departing transition has reduced cost one. All other reduced costs are nonnegative, and uniqueness excludes zero-cost departures.

The optional promotion can involve a prime dividing \(D\) **once its self-row is saturated**: the outgoing prime then appears to exponent one, and the incoming prime is optional for the same reason. This explains precisely when a same-debit move is available beyond the static external-twin case. At any transition of an isolated minimum the consecutive-grade optional runs cannot be cut by the prefix boundary.

## Independent replay and a nontrivial spectrum

The archived [March Jaccard-twin experiment](https://github.com/eliottcassidy2000/math/commit/507fc0d664d57a916c163a44df01b8f84c0bbdd8) motivated the first observation: primes outside \(D\) with equal \(d\) are unconditional twins. For each external \(d>1\), only its first \(K+1\) labels are needed for the two lowest **support witnesses**, where \(K\) is a bound on the selected multiplicity (use the grade cap and the valuation capacities). This follows from the unique cheapest and unique next \(j\)-set above: any worse \(j\)-set has two strictly cheaper replacements in that same group. For external \(d=1\), at most the cheapest label is needed for that special first-two task, since a second selected label or a higher singleton admits two cheaper supports by deletion and/or replacement. This is not a truncation for the full polynomial; the quotient keeps all optional grades when computing that polynomial.

The replay independently compares the **full polynomial** with literal prime-subset enumeration and the first two labeled witnesses with and without external pruning, for every odd \(D\le699\) and \(1\le T\le7\): 2,450 exact matches. The external witness cutoff removes 3,956 roster entries in aggregate. At \(D=14175,\ T=12\), it shrinks the witness roster from 133 to 69. The full quotient, starting with all 133, reaches 451 memoized divisor states and counts
\[
 (0,1,6,40,117,281,478,741,1069,1554,2135,2878,3736)
\]
at grades \(0,\ldots,12\). At grade two, five of the six witnesses are state detours, while one promotes the prime \(28351\) to \(56701\) in the same debit group \(d=14175\). This verifies that the two terms really count different witnesses.

```js
function verifyOddQuotient(end=699, maxGrade=7) {
 const prime=p=>{if(p<2)return false;for(let i=2;i*i<=p;i++)if(!(p%i))return false;return true;};
 const factors=n=>{const a=[];for(let q=3;q<=n;q+=2)if(n%q===0){let e=0;while(n%q===0){n/=q;e++;}a.push([q,e]);}return a;};
 const primesOf=n=>factors(n).map(a=>a[0]);
 function bank(D,T){
   const ds=[];for(let d=1;d<=D;d+=2)if(D%d===0)ds.push(d);
   const a=[];for(const d of ds)for(let w=1;w<=T;w++){const p=1+2**w*d;if(prime(p))a.push({p,d,w});}
   return a.sort((x,y)=>x.p-y.p);
 }
 function brute(D,T,A){
   const h=Array(T+1).fill(0n), top=[];
   function go(i,R,g,S){
     if(primesOf(R).every(p=>S.includes(p))){
       h[g]++;
       top.push([g,S.join(",")]);top.sort((a,b)=>a[0]-b[0]||a[1].localeCompare(b[1]));if(top.length>2)top.pop();
     }
     for(let j=i;j<A.length;j++){const {p,d,w}=A[j];if(g+w<=T&&R%d===0)go(j+1,R/d,g+w,[...S,p]);}
   }
   go(0,D,0,[]);return {h,top};
 }
 function truncate(D,T,A){
   const b=[], groups=new Map();
   for(const p of A)if(D%p.p===0)b.push(p);else
    groups.set(p.d,[...(groups.get(p.d)||[]),p]);
   for(const [d,G] of groups){
    if(d===1){b.push(G[0]);continue;}
    const K=Math.min(T,...factors(d).map(([p,v])=>Math.floor((factors(D).find(x=>x[0]===p)?.[1]||0)/v)));
    b.push(...G.slice(0,K+1));
   }
   return b.sort((x,y)=>x.p-y.p);
 }
 function quotient(D,T,A){
   const M=new Map();
   for(const x of A)M.set(x.d,[...(M.get(x.d)||[]),x]);
   const G=[...M].sort((a,b)=>b[0]-a[0]);
   const memo=new Map(),mk=()=>Array(T+1).fill(0n);
   let transitions=0;
   function go(i,R){
     const key=i+","+R;if(memo.has(key))return memo.get(key);
     const h=mk(),base=mk();
     if(i===G.length){if(R===1)h[0]=base[0]=1n;}
     else{
       const [d,B]=G[i];let f=0,req=0,opts=[];
       for(const {p,w} of B){if(R%p===0){f+=w;req++;while(R%p===0)R/=p;}else opts.push(w);}
       if(f<=T&&R%(d**req)===0){
         R/=d**req;
         const e=Array.from({length:opts.length+1},mk);e[0][0]=1n;
         for(let o=0;o<opts.length;o++)for(let j=o+1;j>0;j--)for(let c=opts[o];c<=T;c++)
           e[j][c]+=e[j-1][c-opts[o]];
         let m=0;
         for(let j=0;j<=opts.length&&f+m<=T&&R%(d**j)===0;j++){
           transitions++;
           const [tail,bail]=go(i+1,R/(d**j));
           for(let c=0;c+f<=T;c++)if(e[j][c])for(let b=0;b+c+f<=T;b++)
             if(tail[b])h[b+c+f]+=e[j][c]*tail[b];
           for(let b=0;b+m+f<=T;b++)base[b+m+f]+=bail[b];
           m+=opts[j]||0;
         }
       }
     }
     const ans=[h,base];memo.set(key,ans);return ans;
   }
   const [h,base]=go(0,D);return {h,base,states:memo.size,transitions};
 }
 const eq=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
 let cases=0, entries=0, noLift=null;
 for(let D=1;D<=end;D+=2)for(let T=1;T<=maxGrade;T++){
   const A=bank(D,T),pruned=truncate(D,T,A);
   const Q=quotient(D,T,A), B=brute(D,T,A), P=brute(D,T,pruned);
   if(!eq(Q.h,B.h)||JSON.stringify(B.top)!==JSON.stringify(P.top))throw Error(D+","+T);
   const i=Q.h.findIndex(x=>x!==0n);
   if(i>=0 && i<T && Q.h[i]===1n && Q.h[i+1]>0n && Q.base[i+1]===0n&&!noLift)
     noLift={D,T,a:i,count:String(Q.h[i+1]),minimum:B.top[0],next:B.top[1]};
   cases++;entries+=A.length-pruned.length;
 }
 const D=14175,T=12,A=bank(D,T),Q=quotient(D,T,A);
 return {cases,entries,noLift,large:{roster:A.length,pruned:truncate(D,T,A).length,states:Q.states,transitions:Q.transitions,coefficients:Q.h.map(String),skeleton:Q.base.map(String)}};
}
console.log(verifyOddQuotient());
```

## Archive transfers

- The [March Jaccard-twin experiment](https://github.com/eliottcassidy2000/math/commit/507fc0d664d57a916c163a44df01b8f84c0bbdd8) retained exact neighbor identity before collapsing rows. Here equality means the entire odd-valuation debit, not just its support.
- The [July mod-12 bicycle recurrence](https://github.com/eliottcassidy2000/math/commit/e51c36214b9e81e388472a2101332bf1f5b83071) suggested carrying a small exact state whose transitions encode the original constraints. The declining debit order makes the residual divisor sufficient, even when the self row lies in the target.
- The [November alternative signature decoder](https://github.com/eliottcassidy2000/math/commit/a8fb1ed8b5dc0a7909b5ac66f8b6eb25543d5600) distinguished a compatible compressed signature from the conditional reconstruction of its witnesses. Likewise path cost alone gives neither the actual prime labels nor the optional promotion count.

Next: try certifying that the optimal divisor path cannot avoid **both** a reduced-cost-one departure and a consecutive optional boundary. The compression makes these two obstructions exact but does not force either one.
