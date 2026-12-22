# One residue bit at wheel 443, exact six-pin panel, and causal suffix compression
2026-12-22. Extends [Hadamard's pinned-rank 499 seed](https://github.com/eliottcassidy2000/math/blob/17dc93e36fee9efd6c66bec6a66b35a996c6d756/research/hadamard-gilbreath-509-single-guard-499-pinned-rank.md) and [our parallel singleton-composite panel at 503](https://github.com/eliottcassidy2000/math/blob/566d8865c5b3141087e12f744d73d70949bb1d83/research/erdos-gilbreath-parallel-single-guard-521-wheel-and-five-equivalent-guards.md). Same indexed mod-4 tape of 2^20 half-gaps from 3, same endpoint 16290089, same depth-120 seed on 74,999 gaps.

## Weak seed results
* **Further sharp named-rank frontier: at cutoff 433, one yes/no test x_62415≡8 (mod 9) certifies the seed.** The candidate list expands to {779243,779267,779279,779299,779327}; mod9 selects exactly the last. The >=779327 (equivalent) compressed replay checked 12,363,335 transitions, peak 272,751, 2,482,189 merges, 14 final states and 557,300,426 coordinate updates. The compatible-prefix count has 2,665 digits, leading 56956787790626279828. In contrast mod5 now fails at rank62496 (apex2), after 3,633,709 transitions: it admits both the actual value and **the DIFFERENT genuine prime 779267**, which is therefore the rank value on the bad tape (the true pin passes). Thus the obstruction is no longer just a surviving composite. Moduli 2,3,4,6,7,8 already admit one of the earlier bad candidates; mod5 is excluded by this new genuine-prime branch. Modulus 9 is therefore exactly the smallest true residue sufficient at this named rank at cutoff433. This proves the same finite downstream diagonal, not an infinite fixed binary row.
* **Cutoff 443 plus one yes/no residue read, x_62415≡2 mod 5, certifies the entire seed.** At every wheel cutoff between 443 and 499, the exact rank-62415 candidate universe is {779279,779299,779327}. The first two have residue 4 modulo 5, the last has residue 2. So a binary yes to this one congruence replaces the full-integer pin. The chart at443 has 12,427 flexible positions, first 18,397, and a family of compatible seed prefixes with **2,515 decimal digits**, leading 11584794812505483371. It has approximately 6.75×10^1354 times as many prefixes as the unpatched 599 wheel. Exact full seed: 8,404,931 reachable transitions, peak 146,893, 1,596,488 merges, 14 final states. The identical downstream cutoff-139 conditional diagonal reaches rank 292,391.
* The least sufficient modulus **at that named rank** is exactly 5: a report modulo m of the true value works iff m divides neither 28 nor 48. These are the differences between 779327 and the two bad candidate values; each false candidate appears at the same rank in a literal bad window with an actual prime prefix/suffix, so every modulus admitting either false candidate fails. All m excluding both are equivalent to the proved exact pin on this chart. No extra mark cannot suffice since the 593 witness is allowed.
* **Exactly six single-rank exact pins work at cutoff 461**, and the same six at cutoff499 (hence every intermediate prime cutoff). They are 62415→779327, 62416→779329, 62423→779413, 62424→779477, 62425→779489, 62443→779693. The entire possible one-pin universe consists of the eleven ranks at which the grafted original bad tape differs from the actual tape, not all 74,999 ranks. The other five have a witnessed apex2 at rank62496. The six-pin panel at461 checks 6,413,793 transitions (peak 139,697) with all eleven scenarios in one pass. At499 it uses 2,096,216 transitions and peak 19,184.
* At 461 and 499 three of those six pins need only a **mod-3 yes/no read**, at ranks 62416, 62423, 62443, respectively remainders 1,1,2 (calculate directly from actual integers). Their indexed candidate lists are distinct modulo3 at the indicated actual mark. Since mod2 (and mod4) is already known, 3 is the exact least extra modulus globally at these two cutoffs. This is a statement for the stated pin raw-data model, not for every possible non-modular query.
* The cutoff461 pin at 62415 is independently replayed with the old uncompressed diagonal transducer: exact counts 6,383,340 transitions, peak139,697, 1,204,970 merges and eight final states match the compressed proof. This chart's prefix count has 2,296 digits.
* Separately, deleting all nine possible singleton composites of the 593 bad tape also passed the 461 seed (6,324,929 transitions, 139,697 peak, 1,196,650 merges). This is not a minimum deletion claim at461. Gauss independently reported a single composite deletion at479; pins and composite exclusions answer different physical queries.

## Exact causal compression
For any chart choose a reference compatible tape, e.g. the earliest greedy tape. At rank i let R_i be its entire right diagonal. Define the trimmed state of any other diagonal V to be the prefix ending at its last disagreement with R_i (empty if equal). As the same R_i is used for every state at that rank, endpoint index j plus trimmed prefix identifies the full state exactly. It is not a lossy projection or an independent cap.

On appending gap a, update by v_0=a; v_(k+1)=|v_k−old_k|. Suppose the old trimmed length is ℓ. If k≥ℓ and v_k=(R_(i+1))_k, then old_k is exactly (R_i)_k, and by induction all subsequent new coordinates agree with the new reference. Stop computing immediately at that first meeting and read the apex from the new reference. Store only the prefix ending at the last disagreement so far. This proves exact equivalence of transition and merging to the original transducer. It also permits the reference itself to be an invalid seed: the apex check is still performed, whether the actual new coordinate was explicitly computed or reconstructed from the reference.

At cutoff443 this executes 349,599,600 absolute-difference/coordinate updates rather than about 1.017 billion for the full 121-cell diagonals. The maximum retained prefix length is114. At461, the same compression uses 263,207,188 updates, compared with about 772 million. The stopping/trim operation is universal algebraically for every finite depth and arbitrary nonnegative input gaps; the safety of a specific wheel still needs the finite replay. This may help future scans, but does not itself prove the infinite recurrent seed.

## Complete rank-pin panel
The rank-62,375..62,496 bad window at 593 has actual preceding prime 778727 and succeeding prime780457. The eleven differences between the fully grafted bad tape and the actual prime tape are
[[62380,778781,778793],[62411,779227,779231],[62412,779231,779239],[62415,779299,779327],[62416,779321,779329],[62423,779381,779413],[62424,779489,779477],[62425,779497,779489],[62443,779689,779693],[62463,779959,779971],[62475,780139,780163]]
Each triple is (rank,bad address,actual address). Since outside the window the graft uses actual primes, a single true-value pin outside these ranks cannot exclude that bad tape. These eleven are the entire universe for a one-pin solution at lower cutoffs.

Give each possible pin its own scenario bit. Compute the latest greedy suffix bound separately for each pin scenario, forcing the actual coordinate at its marked rank. At each transition intersect the state's scenario mask with the compatible latest index and pin predicates. Merge exact endpoint/trimmed-diagonal states by OR of masks; if a deepest read exceeds one, all bits carried on that transition have an actual extendable bad prefix, and are dropped globally. The invariant for each bit is exact reachable ordered prefixes with that pin and a compatible suffix. This is the rank-pin analog of the earlier composite guard panel, not just a list of witnesses tested in isolation. The 461 and 499 runs both reject precisely 62380,62411,62412,62463,62475, all on rank62496/apex2; all six others finish.

## Three archive connections
- [Diagonal figurate grids and Gilbreath boundary currying](https://github.com/eliottcassidy2000/math/commit/edd2e70071505f27281187a9efee9a9641f35245): gives the actual nested boundary state, rather than a similarity of staircase drawings. Here we use its recurrence to prove a suffix-rejoining rule.
- [S181 AMM R512 causal repair horizon](https://github.com/eliottcassidy2000/math/commit/b0986a9d61a3f4347be740d3f85ae84cc188ddf9): distinguishes a real causal horizon from a local numerical fix. Here the point of exact suffix meeting establishes what no later coordinate can remember about the omitted state, not an inference from sparse observed examples.
- [Pinned cap-14 noisy residue and fresh-bit frontier](https://github.com/eliottcassidy2000/math/commit/d271052bc126e82ffc61c2cb74d17a9f9525c1c4): uses a selected residue rather than full integer magnitude. Here the finite indexed rank universe makes a single binary residue report optimal, and the exact divisibility exclusions describe all adequate moduli at that rank. No noisy-report robustness is claimed for this new single bit.

## Replay
Use these functions together (Node.js). Check the exact candidate lists at both ends of each cutoff range; inclusion gives the intermediate cutoffs. The prior Hadamard witnesses supply the negative modulus tests, with grafts to actual prime prefix/suffix; the positive claim is the compressed transducer. For the pin panel, the code is independent of whether the reference seed itself passes. The reported 443 run used the >=779327 filter which is exactly equivalent to mod5 on its three-element rank fiber.

```js
// Exact named-wheel Gilbreath seed transducer. Run with Node.js.
const M=16290089,N=1<<20,K=74999,D=120;
const f=new Uint16Array(M+1);
for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);
if(p[N]!==M)throw Error("bit tape");

function compressed(cut,rank=0,value=0,mode="eq",excluded=new Set(),budget=30000000,track=false){let c=[];for(let x=3;x<=M;x+=2)if((!f[x]||f[x]>cut)&&!excluded.has(x))c.push(x);
const ok=(i,j)=>!((c[j]^p[i])&2)&&(i!==rank||(mode==="eq"?c[j]===value:mode==="ge"?c[j]>=value:mode==="mod5"?c[j]%5===value:mode==="mod9"?c[j]%9===value:c[j]<=value));
let E=new Int32Array(N+1),L=new Int32Array(N+1);for(let i=1,j=0;i<=N;i++){do{j++}while(!ok(i,j));E[i]=j;}
for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while(!ok(i,j));L[i]=j;}
let flex=0;for(let i=1;i<=K;i++)if(E[i]!==L[i])flex++;
let states=[{j:0,v:"",node:track?{j:0,prev:null}:null}],count=0,peak=1,merges=0,total=1,ops=0,trims=0,maxLen=0,ref=new Uint16Array(D+1),scratch=new Uint16Array(D+1);
for(let i=1;i<=K;i++){let next=[],m=new Set(),len=Math.min(i,D+1),base=new Uint16Array(len);base[0]=(c[E[i]]-c[E[i-1]])/2;for(let r=1;r<len;r++)base[r]=Math.abs(base[r-1]-ref[r-1]);for(let st of states)for(let j=Math.max(st.j+1,E[i]);j<=L[i];j++)if(ok(i,j)){count++;let x=(c[j]-c[st.j])/2,last=-1,t=0,s=st.v;
for(;;){ops++;scratch[t]=x;if(x!==base[t])last=t;if(t>=s.length&&x===base[t]){trims++;x=base[len-1];break}if(t===len-1)break;let y=t<s.length?s.charCodeAt(t):ref[t];x=Math.abs(x-y);t++}
if(x>1){let bad={i,apex:x};if(track){let a=[c[j]],node=st.node;for(let k=0;k<121&&node;k++,node=node.prev)a.push(c[node.j]);a.reverse();bad.positions=a}return{cut,rank,value,mode,flex,count,peak,total,merges,ops,trims,maxLen,bad}}
let v=last<0?"":String.fromCharCode(...scratch.subarray(0,last+1)),key=j+"|"+v;maxLen=Math.max(maxLen,v.length);if(m.has(key)){merges++;continue}m.add(key);next.push({j,v,node:track?{j,prev:st.node}:null})}if(!next.length)throw Error("no completion");states=next;ref=base;peak=Math.max(peak,next.length);total+=next.length;if(count>budget)return{cut,rank,value,mode,flex,count,peak,total,merges,ops,trims,maxLen,stopped:i}}
return{cut,rank,value,mode,flex,count,peak,total,merges,ops,trims,maxLen,max:1,final:states.length}}

function pinpanel(cut,pins,budget=15000000){let c=[];for(let x=3;x<=M;x+=2)if(!f[x]||f[x]>cut)c.push(x);let E=new Int32Array(N+1),L=new Int32Array(N+1);for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j;}for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j;}
let Latest=pins.map(rank=>{let a=new Int32Array(N+1);for(let i=N-1,j=a[N]=c.length-1;i>=0;i--){do{j--}while(((c[j]^p[i])&2)||(i===rank&&c[j]!==p[i]));a[i]=j}return a});
let live=(1<<pins.length)-1,states=[{j:0,v:"",mask:live}],count=0,peak=1,merges=0,total=1,ops=0,failed=[],ref=new Uint16Array(D+1),scratch=new Uint16Array(D+1);
for(let i=1;i<=K;i++){if(!live)break;let next=[],m=new Map(),len=Math.min(i,D+1),base=new Uint16Array(len);base[0]=(c[E[i]]-c[E[i-1]])/2;for(let r=1;r<len;r++)base[r]=Math.abs(base[r-1]-ref[r-1]);let opts=[];
for(let j=E[i];j<=L[i];j++)if(!((c[j]^p[i])&2)){let mask=0;for(let a=0;a<pins.length;a++)if((i!==pins[a]||c[j]===p[i])&&j<=Latest[a][i])mask|=1<<a;if(mask&live)opts.push([j,mask]);}
for(let st of states){let sm=st.mask&live;if(!sm)continue;for(let [j,am] of opts){if(j<=st.j)continue;let mask=sm&am&live;if(!mask)continue;count++;let x=(c[j]-c[st.j])/2,last=-1,t=0,s=st.v;
for(;;){ops++;scratch[t]=x;if(x!==base[t])last=t;if(t>=s.length&&x===base[t]){x=base[len-1];break}if(t===len-1)break;let y=t<s.length?s.charCodeAt(t):ref[t];x=Math.abs(x-y);t++}
if(x>1){failed.push({i,apex:x,pins:pins.filter((g,a)=>mask&(1<<a))});live&=~mask;sm&=live;continue;}let v=last<0?"":String.fromCharCode(...scratch.subarray(0,last+1)),key=j+"|"+v,old=m.get(key);if(old!==undefined){next[old].mask|=mask;merges++}else{m.set(key,next.length);next.push({j,v,mask});}
}}
if(!next.length&&live)throw Error("empty");states=next;ref=base;peak=Math.max(peak,next.length);total+=next.length;if(count>budget)return{cut,pins,count,peak,merges,total,ops,failed,stopped:i,undecided:pins.filter((g,a)=>live&(1<<a))}
}
return{cut,pins,count,peak,merges,total,ops,failed,safe:pins.filter((g,a)=>live&(1<<a))}}

function prefixCount(cut,drop=0){let c=[];for(let x=3;x<=M;x+=2)if((!f[x]||f[x]>cut)&&x!==drop)c.push(x);const ok=(i,j)=>!((c[j]^p[i])&2)&&(i!==62415||c[j]%5===2);let E=new Int32Array(N+1),L=new Int32Array(N+1);for(let i=1,j=0;i<=N;i++){do{j++}while(!ok(i,j));E[i]=j}for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while(!ok(i,j));L[i]=j;}let row=[[0,1n]],flex=0,first=0;for(let i=1;i<=K;i++){if(E[i]!==L[i]){flex++;if(!first)first=i;}let next=[],k=0,acc=0n;for(let j=E[i];j<=L[i];j++)if(ok(i,j)){while(k<row.length&&row[k][0]<j){acc+=row[k][1];k++}if(acc)next.push([j,acc])}row=next;}let z=row.reduce((a,b)=>a+b[1],0n),v=String(z);return{cut,drop,flex,first,addresses:c.length,digits:v.length,leading:v.slice(0,20),trailing:v.slice(-20)}}

console.log(compressed(443,62415,2,"mod5",new Set(),30000000));
console.log(compressed(433,62415,8,"mod9",new Set(),30000000));
console.log(compressed(433,62415,2,"mod5",new Set(),30000000));
for(let cut of[499,461])console.log(pinpanel(cut,[62380,62411,62412,62415,62416,62423,62424,62425,62443,62463,62475]));
console.log(prefixCount(443,0));
```

### Addendum: genuine-prime substitution archive routes
- [Sharp three-gap single-span substitution](https://github.com/eliottcassidy2000/math/commit/7dc9cc449af03e74e76e0f7db8a681101626d5f2) keeps the internal endpoints distinct from a coarser statistic; here mod5 stops identifying the rank address even though the alternatives are both prime.
- [Indexed tournament substitution quartet](https://github.com/eliottcassidy2000/math/commit/b947fe2b3a4bfa50bc338f581e9d2f20c5c62f25) is an exact indexed-observable collision despite distinct prime tournament blocks; the parallel here is equality of the indexed residue read, not tournament primality being the same as integer primality.
- [November Chan–Pak substitution poles and physical seam](https://github.com/eliottcassidy2000/math/commit/64280def071cc579f794a52cb9f5698af60cf935) demands each named substituted block retain its full address. This is the finite causal-rank reason a genuine prime can appear in an incorrect indexed location.

Infinite Gilbreath and a recurring coarse seed remain open.
