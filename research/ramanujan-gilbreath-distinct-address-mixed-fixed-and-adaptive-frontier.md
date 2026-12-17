# Distinct addresses: fixed mixed moduli already reach 11, adaptive mixed moduli reach 8

All banks have four reports, correct one arbitrary bad symbol, and use pairwise distinct addresses on each branch. In the four-mask model the exact thresholds form this grid:

| | Single common modulus | Largest modulus if reports can differ |
|---|---:|---:|
| Fixed | 13 | 11 |
| Adaptive | 11 | 8 |

The common-fixed corner is [Neményi’s distinct-address calculation](https://github.com/eliottcassidy2000/math/blob/90b1fb6c75f0385636d3644b53a3afcadefccec1/research/gilbreath-four-mask-distinct-address-and-pair-bank-limits.md). The adaptive corners independently match [Neményi’s four-read decision trees](https://github.com/eliottcassidy2000/math/blob/604c10c9816b3b2c1801359e9f716ebe66e50694/research/gilbreath-four-mask-adaptive-distinct-address-four-reads.md). The new distinctions are the **fixed mixed** corner and the small menus at the adaptive mixed corner. At five bits the first common modulus for a four-read adaptive distinct-address protocol is still 11; the verified tree uses 992 no-lie/one-lie transcripts. This complements the [three-read distinct-address thresholds](https://github.com/eliottcassidy2000/math/blob/eaa9bc94042869e818ac8ec9045962560252e016/research/gilbreath-mask-adaptive-three-reads-with-distinct-addresses.md), which price a different budget.

## Fixed mixed construction

The fixed bank with triples (modulus, address, guard) is
```
(5, 11, 6), (8, 14, 11), (11, 13, 15), (11, 15, 13).
```
All six two-coordinate projections are injective; the addresses 11,14,13,15 are distinct. The lower bound 11 is inherited from the stronger [mixed fixed check that permits address reuse](https://github.com/eliottcassidy2000/math/blob/7cb2dbe17b379f215d522377be7069e755d6dc43/research/ramanujan-gilbreath-four-mask-mixed-modulus-adaptive-seven.md): the whole compatible-pair graph with ceiling 10 contains no four-clique at all. Alternatively attach the address as a vertex mark and exclude edges which repeat it.

## Two-modulus adaptive menus

Of the two-modulus menus having maximum 8, exactly **{5,8} and {7,8}** work. No one-modulus bank at that ceiling works. The {5,8} tree opens at (5,7,3) and the {7,8} tree at (7,9,7). Replaying each feasible corruption at every stage verifies 253 and 307 complete transcripts respectively. In contrast, when addresses may recur a mixed bank can attain maximum 7. It is the *physical address* that must now be kept in the decision state in addition to the fresh and spent masks.

At most one Lie is handled here. To see why two lies are still impossible even adaptively, couple an input and its last-bit toggle. Their truthful outputs can differ only at the final three addresses. Follow a common transcript by giving either member’s truthful answer and charging the other one where they differ. Three such steps can always be split as at most two lies on each input. With one erasure and one lie, erase the first distinguishing query and split the two remaining conflicts. The adversary works on the queries actually selected along its single shared branch.

## Exact decision replay

The state transition is the ordinary fresh/spent recursion, with a used-address bitmask. The optional transcript-count prune for mixed moduli uses only one available false symbol per query; the denominator is bounded by powers of the largest alphabet. Distinctness is checked in the terminal replay, not inferred from a row’s partition.

```js
function search(n,P,L=4){
 const W=1<<n, all=W===32?-1:(1<<W)-1, Q=Math.max(...P);
 const pop=x=>{let v=0;while(x){v++;x&=x-1;}return v;};
 const rows=[],seen=new Set();
 for(let q of P)for(let s=0;s<4*n;s++)for(let S=0;S<W;S++){
  let bins=Array(q).fill(0);
  for(let x=0;x<W;x++){let y=1;for(let j=0;j<n;j++)if((S&x)>>j&1)y=y*Math.max(1,s+1-4*j)%q;bins[y]|=1<<x;}
  let v=bins.filter(Boolean).sort((a,b)=>a-b),key=[s,v.length<q,...v].join(",");
  if(!seen.has(key)){rows.push({q,s,S,bins,v});seen.add(key);}
 }
 rows.sort((a,b)=>b.v.length-a.v.length);
 const m=Array.from({length:L+1},()=>new Map());let calls=0;
 function g(F,E,A,k){let a=pop(F),b=pop(E);
  if(a+b<=1)return -2;if(!k||(k<=2&&a>=2))return -1;
  if(a*(1+k*(P.length===1?Q-1:1))+b>Q**k)return -1;
  let K=[F,E,A].join(","),u=m[k];if(u.has(K))return u.get(K);calls++;
  outer: for(let i=0;i<rows.length;i++){const r=rows[i];if(A>>r.s&1)continue;
    if(k===3&&r.v.some(w=>pop(F&w)>1))continue;
    for(let w of r.bins)if(g(F&w,(E&w)|(F&~w),A|1<<r.s,k-1)===-1)continue outer;
    u.set(K,i);return i;
  }u.set(K,-1);return -1;
 }
 function tree(F,E,A,k){let i=g(F,E,A,k);if(i===-1)return null;if(i===-2)return (F|E)?31-Math.clz32(F|E):-1;
  let {q,s,S,bins}=rows[i];return {q,s,S,sons:bins.map(w=>tree(F&w,(E&w)|(F&~w),A|1<<s,k-1))};}
 let T=tree(all,0,0,L),num=0,used=new Set;
 if(T)for(let x=0;x<W;x++){function walk(t,e,A){
  if(typeof t==="number"){if(t!==x)throw Error("bad leaf");num++;return;}
  let {q,s,S,sons}=t,y=1;if(A>>s&1)throw Error("address repeat");used.add(q);
  for(let j=0;j<n;j++)if((x&S)>>j&1)y=y*Math.max(1,s+1-4*j)%q;
  for(let b=0;b<q;b++)if(b===y||!e)walk(sons[b],e||b!==y,A|1<<s);
 }walk(T,false,0);}
 return {n,Q,P,calls,T,num,used:[...used]};
}
for(let q=2;q<=11;q++)for(const n of [4,5]){
 const r=search(n,[q]);console.log(n,q,!!r.T,r.num);
}
for(let q=2;q<=8;q++){
 const r=search(4,Array.from({length:q-1},(_,i)=>i+2));
 console.log(q,!!r.T,r.num);
}
for(let q=2;q<8;q++){
 const r=search(4,[q,8]);console.log([q,8],!!r.T,r.num);
}
```

This extends named report design; it does not make the masks arise from an actual prime-gap strip.
