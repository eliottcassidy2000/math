# The exact fault radius of mixed Gilbreath interval marks

Combine [cold-only fault tolerance](https://github.com/eliottcassidy2000/math/commit/64fc418830292bed03013dc11fa1245a361d6770), [sharp mixed certificates](https://github.com/eliottcassidy2000/math/commit/51788d338f5459f520404c50c44f11b9f1dc5db8), and the [marked-start atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-lucas-band-marked-start-sweep.md). After any error-free marks have been absorbed, write the cap-three high bit as the XOR of interval monomials. The remaining interval coordinates are in the ordered surviving tape. On any newly selected set of k marks, with any mixed assignment of hot and cold, the least number of false marks that can admit a high apex is obtained by only 1+k(k+1)/2 specialized parity sweeps. This is an exact verification algorithm for a proposed marked certificate, not optimization over which marks to buy.

Write C for marked cold positions, H for hot, and U for free. Replace each marked symbol z_i by e_i if cold and 1+e_i if hot, where e_i represents an error. For an interval I, a coefficient at error monomial E and free key F is contributed precisely when
   
    F=I intersect U,    I intersect C contained in E contained in I.

After taking parity over intervals, a minimum-degree nonzero error coefficient is exactly the adversarial radius. Indeed all error assignments of smaller weight make the polynomial identically zero in the free symbols. At minimum-degree monomial E, the assignment with errors at exactly E leaves its nonzero coefficient polynomial in the free symbols, so some completion has a high apex.

For E nonempty, preserve its extremal indices u,v. No interval contributing to the coefficient can omit a cold index between u and v. Thus either all coefficients for E vanish, or it contains every cold index between u and v. In the latter case all coefficients are unchanged when deleting its interior hot indices. So for each pair u≤v of purchased positions, it suffices to test the canonical E consisting of the cold marks inside [u,v] plus u,v if hot. Its cost is the count of these distinct sites. Intervals retained for its sweep must contain [u,v] and avoid all cold marks outside that span. Group by free key, cancel equal keys, and report the minimum cost with a nonzero resulting polynomial. For E empty, omit all intervals meeting cold marks. If no count works the radius is infinite; radius zero means the certificate fails before any error.

For a Lucas band of fixed window length a, let L,R be the nearest cold marks strictly outside [u,v], with sentinel endpoints. The permitted start interval is exactly
   
    [max(L+1,v-a+1), min(u,R-a)].

Restrict the existing sparse parity sweep to this start interval. Its O(k+1) events suffice per pair; the full radius then costs O((k+1)^3) word operations without enumerating the ambient raw tape or 2^k possible errors. Earlier projected windows can instead be read as an explicit interval list, where the pair criterion remains exact independently of equal lengths. For pure cold certificates this recovers the requirement to put e+1 selected sites into each surviving interval; mixed hot marks can cancel, which is why the parity sweep is essential.

## Independent direct truth-table replay

```js
function compressed(n,I,cold,hot){
 const C=new Set(cold),H=new Set(hot),A=[...cold,...hot].sort((a,b)=>a-b);
 let best=Infinity;
 function query(u,v,k){let parity=new Map;for(const [l,r] of I){
  if(u!==null&&(u<l||v>r))continue;
  if(cold.some(c=>l<=c&&c<=r&&(u===null||c<u||c>v)))continue;
  let id="";for(let i=l;i<=r;i++)if(!C.has(i)&&!H.has(i))id+=","+i;
  parity.set(id,!parity.get(id));}
  if([...parity.values()].some(Boolean))best=Math.min(best,k);
 }
 query(null,null,0);
 for(const u of A)for(const v of A)if(u<=v)
  query(u,v,cold.filter(c=>u<=c&&c<=v).length+(H.has(u)?1:0)+(u!==v&&H.has(v)?1:0));
 return best;
}
function brute(n,I,cold,hot){
 const S=new Set([...cold,...hot]),H=new Set(hot);let best=Infinity;
 for(let z=0;z<1<<n;z++){
  let p=0;for(const [l,r] of I){let a=1;for(let j=l;j<=r;j++)a&=z>>j&1;p^=a;}if(!p)continue;
  let d=0;for(const s of S)if((z>>s&1)!==+H.has(s))d++;best=Math.min(best,d);
 }return best;
}
let seed=418,checks=0;
const rand=k=>((seed=Math.imul(1664525,seed)+1013904223|0)>>>0)%k;
for(let n=1;n<=9;n++)for(let z=0;z<180;z++){
 const I=[],C=[],H=[];for(let l=0;l<n;l++)for(let r=l;r<n;r++)if(rand(11)<3)I.push([l,r]);
 for(let j=0;j<n;j++){let k=rand(3);if(k===1)C.push(j);if(k===2)H.push(j);}
 if(compressed(n,I,C,H)!==brute(n,I,C,H))throw Error("mismatch "+n);
 checks++;
}
```

Checks 1,620 interval collections and marking patterns on widths 1 through 9. No conclusion here about the existence of suitable capped prime cones.
