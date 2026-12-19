# Exact square-root target search for the one-tail family

Use [Weil's exact one-tail word count](https://github.com/eliottcassidy2000/math/blob/b4e94f6e1bd067c4d84bf6f806d4fd3604f769dc/research/weil-chan-pak-one-marked-tail-exact-count-and-dyadic-clock.md). A strong word starts with 1 and ends with 0. Given an odd target H>1, one can list **all** strong words with that count in O(√H) candidate tests, with O(log H) scalar bit updates each, instead of scanning O(H) words. This is exact, not just a congruence constructor.

## Two-ended split

Write w=uv, |u|=m=ceil(|w|/2), |v|=l=floor(|w|/2). Put U=val₂(u) and V=val₂(reverse(complement(v))). The weighted 10-pair sum splits exactly as
```
H(w) = H(u)+H(v)−1+U V+[last(u)=1 and first(v)=0].
```
Indeed a pair across the split, with the zero at offset j in v, contributes U·2^(j−1) after summing over all left ones. The adjacent bonus crosses only at the split itself.

For a length-l word, H(v)≤2^l−1 (at fixed composition put ones first by the improving swap, or use the exact extremal formula). Thus the remainder after H(u)+UV belongs to [0,2^l−1]. Since U≥2^(m−1) and l≤m, knowing u places V in an interval of length strictly less than two:
```
ceil((H−H(u)−(2^l−1))/U) ≤ V ≤ floor((H−H(u))/U).
```
At most two integers need testing. For odd word length, l=m−1, so at most one. Given V, the suffix is uniquely determined, including padding to l bits. The strong condition at its last bit restricts V to [2^(l−1),2^l−1].

Only two lengths are possible. If 2^k≤H<2^(k+1), the maximum bound forces n≥k+1 and the first-to-last 10-pair forces H≥1+2^(n−2), so n≤k+2. This includes H=3 and all Mersenne boundary counts. Thus enumerating only the leading halves and checking the at most two suffixes gives the stated bound. Use the same test twice for a proposed (p,7p) pair, with no artificial word-length cutoff. This does not say every prime is hit.

## Replay
```js
function h(w){let A=0,H=1,b=0;for(const c of w){const x=+c;if(!x)H+=A+b;A=2*A+x;b=x;}return H;}
function solve(H){
 const k=Math.floor(Math.log2(H)),ans=[];
 for(const n of [k+1,k+2]){
  const l=Math.floor(n/2),m=n-l,P=2**l;
  for(let U=2**(m-1);U<2**m;U++){
   const u=U.toString(2),R=H-h(u);
   for(let V=Math.max(P/2,Math.ceil((R-P+1)/U));V<=Math.min(P-1,Math.floor(R/U));V++){
    const v=V.toString(2).split("").reverse().map(c=>c==="0"?"1":"0").join("");
    if(h(u+v)===H)ans.push(u+v);
   }
  }
 }
 return ans.sort();
}
```
The replay compares solution lists for every odd H from 3 through 4095 with direct enumeration of all strong words through length 13; counts and witnesses, not just feasible targets, agree.
