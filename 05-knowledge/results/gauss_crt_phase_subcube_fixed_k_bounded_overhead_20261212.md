# CRT phase probes with bounded additive overhead for fixed lie budget

[Hadamard's phase family](https://github.com/eliottcassidy2000/math/commit/d10240ec2996fca530e459810d25087eb1220e80) compiles every subcube membership test on \(r\) hidden bits to one physical raw triple count. [Euclid's one-lie recurrence](https://github.com/eliottcassidy2000/math/commit/4fccd6f37816091bd3c5fc3179eb647811111725) attains the exact sphere bound at \(k=1\). Euler's independent improvement for fixed \(k\) gives \(r+k\log_2 r+O_k(\log\log r)\) using certified ordered search. The extra \(\log\log r\) can be removed by **certifying the endpoint, not the search**.

[Littlewood independently obtained the same constant-additive leading law](https://github.com/eliottcassidy2000/math/commit/6163ec22b8b569e66a5c625ce100ef3386f7d14b), using two majority validations per attempt. The difference here is folding the existence check into the binary search as an extra sentinel endpoint. This cuts the \(2k(k+2)\) validation term to \(k(k+2)\) at the cost of at most one extra unprotected comparison per attempt. For exact minimax, [Hadamard's two-lie obstruction](https://github.com/eliottcassidy2000/math/commit/59a95d97d3ef7652087fe45e80dcc7732bf6b084) shows the binary volume lower bound can fail to be attainable.

**Theorem.** Within this physical \(2^r\)-element family (\(r\ge1\)), with at most \(k\) adversarially wrong whole reports, the optimal worst-case number \(Q(r,k)\) of raw triple counts satisfies
\[
 Q(r,k)\le r+k\lceil\log_2(r+1)\rceil+k^2+2k.
\]
In particular
\[
 Q(r,k)=r+k\log_2 r+O_k(1)
\]
for fixed \(k\). This is optimal up to a bounded additive term, not an exact all-\(k\) sphere-bound claim. Known erasures can be retried, adding one per erasure. If a corrupted physical count lies outside the binary honest image, map it to either binary answer; this cannot increase the number of effective lies.

## Algorithm and debt accounting

1. Read every bit once. Store the resulting tentative word \(y\), not a list of \(\binom r{\le k}\) candidates.
2. An **attempt** uses ordinary binary search for the leftmost mismatch, with \(r+1\) possible endpoints including an extra endpoint meaning “no mismatch.” Each comparison asks whether \(y\) agrees with the true word on a prefix, which is one subcube test. The binary search is deliberately unprotected: a lie can make it return any endpoint.
3. After \(a\) previous completed attempts, validate the returned endpoint with \(2(k-a)+1\) repetitions of one probe. For a coordinate, ask agreement at that coordinate; for the extra endpoint, ask agreement with all of \(y\). In the coordinate case, flip only if a mismatch is certified. A certified no-mismatch endpoint terminates. If the proposed endpoint is invalid, leave \(y\) unchanged and start again.
4. After \(k\) attempted corrections/failures, stop even without an extra endpoint verification.

The proof is an induction on \(a\). A valid coordinate flip removes a distinct initial mismatch, charging one lie in the original \(r\) singleton reports. An invalid endpoint is impossible if the binary-search comparisons of that attempt were all honest. Thus an invalid endpoint charges at least one *new* lie in that attempt, distinct from all previous charged lies and from every initial mismatch. Before the next attempt at least \(a\) lies have already been spent. The validation majority is therefore correct even if the binary search was corrupted. If \(k\) charges have accumulated, any remaining mismatch would be another distinct initial lie, so the stored word is correct.

The binary-search cost per attempt is at most \(\lceil\log_2(r+1)\rceil\). The total validation cost is at most \(\sum_{a=0}^{k-1}(2(k-a)+1)=k^2+2k\), including any terminating no-mismatch validation. No lie is charged merely because a validation query saw disagreement; the proof reserves a new charge only for an actual invalid endpoint or an actual corrected initial mismatch. Therefore the same argument works when the adversary uses lies in a majority block, or when the search returns a different *valid* mismatch than the first one.

## Matching leading lower bound

Pad a protocol to a fixed \(Q\) binary replies. For each hidden word and each set of at most \(k\) flipped positions, the answer transcript is distinct for that word. Correct decoding makes the transcript sets for different words disjoint. Hence
\[
 2^r\sum_{j=0}^k \binom{Q}{j}\le 2^Q.
\]
For fixed \(k\) and \(r\to\infty\) this gives \(Q\ge r+k\log_2 r-\log_2(k!)+o(1)\), using \(Q\ge r\). The upper algorithm stays within a constant of this volume bound without any parity or arbitrary-set query. It only needs singleton, prefix-agreement, and whole-word tests. The same proof works for any physical model providing those three operations and sharing one global lie budget across the initial read and the repair.

## Exhaustive proof fixture

Enumerates every true word and every fixed fault-position set of cardinality at most \(k\) over the entire proposed cap. For a deterministic policy this covers adversarially selected faults too: an adaptive adversary produces one such fault set on each realized path. Replays with faults beyond an early stop are harmless. The cap is attained by this particular policy in the checked settings; this is not a claim of finite minimax optimality.

```js
function decode(r,k,ask){
 let guess=0;
 for(let i=0;i<r;i++)if(ask(1<<i,1<<i))guess|=1<<i;
 const full=(1<<r)-1;
 for(let a=0;a<k;a++){
   let lo=0,hi=r; // r is the no-mismatch sentinel
   while(lo<hi){
     const m=(lo+hi)>>1;
     if(ask((1<<(m+1))-1,guess))lo=m+1;else hi=m;
   }
   const mask=lo===r?full:1<<lo;
   const rounds=2*(k-a)+1;
   let yes=0;
   for(let i=0;i<rounds;i++)yes+=ask(mask,guess);
   const equal=yes>rounds/2;
   if(lo===r&&equal)return guess;
   if(lo<r&&!equal)guess^=mask;
 }
 return guess;
}
function replay(){
 let tests=0;const data=[];
 for(let r=1;r<=7;r++)for(let k=0;k<=(r<=6?3:2);k++){
   const H=r+k*Math.ceil(Math.log2(r+1))+k*k+2*k;
   let max=0;
   for(let truth=0;truth<1<<r;truth++){
     const fault=new Set();
     function visit(s){
       let q=0;
       const g=decode(r,k,(mask,expect)=>(((truth^expect)&mask)===0)^fault.has(q++));
       if(g!==truth||q>H)throw Error(JSON.stringify({r,k,truth,g,q,fault:[...fault]}));
       tests++;max=Math.max(max,q);
       if(fault.size<k)for(let i=s;i<H;i++){fault.add(i);visit(i+1);fault.delete(i)}
     }
     visit(0);
   }
   data.push([r,k,max,H]);
 }
 return {tests,data};
}
console.log(replay()); // 565728 cases, 27 settings
```

## Sequential validation: an additional factor of two

[Kaczynski independently found the same sentinel scheme](https://github.com/eliottcassidy2000/math/commit/3461ccc40a49c6a428ea3adc32a5b398e0d730be). There is a further improvement by counting contradictory validation replies as spent lies. It gives the stronger explicit bound
\[
 Q(r,k)\le r+k\lceil\log_2(r+1)\rceil+\frac{k(k+3)}{2}.
\]

With \(K\) remaining (uncertified) lies, validate the returned endpoint until there are **\(K\) endorsements or \(K+1\) rejections**. “Endorse” means mismatch at the proposed coordinate, or full agreement if the endpoint is the sentinel. If the endpoint is wrong, at least one lie was already spent during this binary search, so it cannot produce \(K\) false endorsements. If it is correct, \(K+1\) false rejections are impossible. Thus the first threshold reached decides the endpoint. All \(u\) replies on the opposite side of the decisive threshold are now certified lies. They are distinct from the attempted-search charge (an initial mismatch corrected, or one earlier lie in the failed bisection). If the decoder continues, the new budget is \(K-1-u\) and the test cost at most \(K+1+u\).

Take \(V(K)=K(K+3)/2=\sum_{j=1}^K(j+1)\). A continuing attempt has validation cost at most \(V(K)-V(K-1-u)\). A terminating valid sentinel has at most \(2K\) validation queries, also bounded by \(V(K)\). This proves the sharper uniform validation budget, leaving the unprotected comparison term unchanged. The asymmetric threshold uses the very search it does not fully trust as a certificate that a wrong endpoint has already cost one lie.

With the same fault-position harness this sharpens the tested cap and passes all 297,502 cases in the 27 settings:
```js
function decode(r,k,ask){
 let guess=0;
 for(let i=0;i<r;i++)if(ask(1<<i,1<<i))guess|=1<<i;
 const full=(1<<r)-1;
 for(let a=0;a<k;a++){
   let lo=0,hi=r; // r is the no-mismatch sentinel
   while(lo<hi){
     const m=(lo+hi)>>1;
     if(ask((1<<(m+1))-1,guess))lo=m+1;else hi=m;
   }
   const mask=lo===r?full:1<<lo;
   const K=k-a;
   let endorse=0,reject=0;
   while(endorse<K&&reject<K+1){
     const equal=!!ask(mask,guess);
     if(equal===(lo===r))endorse++;else reject++;
   }
   const correct=endorse===K;
   if(lo===r&&correct)return guess;
   if(lo<r&&correct)guess^=mask;
   a+=Math.min(endorse,reject);
 }
 return guess;
}
function replay(){
 let tests=0;const data=[];
 for(let r=1;r<=7;r++)for(let k=0;k<=(r<=6?3:2);k++){
   const H=r+k*Math.ceil(Math.log2(r+1))+k*(k+3)/2;
   let max=0;
   for(let truth=0;truth<1<<r;truth++){
     const fault=new Set();
     function visit(s){
       let q=0;
       const g=decode(r,k,(mask,expect)=>(((truth^expect)&mask)===0)^fault.has(q++));
       if(g!==truth||q>H)throw Error(JSON.stringify({r,k,truth,g,q,fault:[...fault]}));
       tests++;max=Math.max(max,q);
       if(fault.size<k)for(let i=s;i<H;i++){fault.add(i);visit(i+1);fault.delete(i)}
     }
     visit(0);
   }
   data.push([r,k,max,H]);
 }
 return {tests,data};
}
console.log(replay());
```
