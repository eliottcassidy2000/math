# Exactly two terminal cap-ten height-two words, and a single three-row switch

[Waller](https://github.com/eliottcassidy2000/math/commit/965dadd5d9d6a0c42c7040b28b893b3055530209) and [Hadamard](https://github.com/eliottcassidy2000/math/commit/e0040eb529a85e426af519ca8388a5c07355db0b) established binary cooling by depth 46 for physical gap cap ten, and one example proved sharpness for locally admissible words. **There are exactly two depth-45 height-two words up to reversal and translation that pass every prime congruence.** They have physical span 292 and differ only by replacing site +210 by +214, with +204 and +220 on either side. Their entire absolute-difference rows agree from row 3 onward. Neither word, in either orientation, can start at an actual prime at most 10^15. The finite prime exclusion does not improve the unconditional arbitrary-start cutoff.

The shared half-offset set is:
```
0,5,6,8,11,15,18,20,21,26,27,32,36,41,42,47,48,53,57,62,63,68,72,77,81,86,90,93,96,98,102,110,113,116,120,123,125,126,128,131,132,137,138,140,141,146
```
Insert either 105 or 107 between 102 and 110. The union, requiring both alternative sites, is also wheel-admissible. This connects the [three-row switch](https://github.com/eliottcassidy2000/math/commit/02646fe2448a2a097c69754f0534769e617078bc) perspective to the [absolute-difference inverse geometry of Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1#S1.SS4), but the occurrence claims concern only these finite windows.

## Complete word classification

Compose two existing exhaustive routines. Use [Weil's all-prime covering recursion](https://github.com/eliottcassidy2000/math/commit/9039ef50ee8ac4d08151b8f1f779841e4d5137ac), retaining only components of size at least k. The base wheel is 3,5,7,11,13,17,19. At a saturated prime delete each possible blocked class, split at half-gaps greater than five, and deduplicate by translation and reversal. Every admissible subset is contained in some final component; subsets of final components remain admissible. Use [Fermat's two-lane scanner](https://github.com/eliottcassidy2000/math/commit/7f2d0da27f6188fa7528571b9f89811676d634dc) on those components, not on all subsets: a height-two apex requires the row-31 ancestors to be in {0,2}; this forces the offset parity at indices i and i+32 to agree. The scanner traverses both lanes and then bridges them at the required length. It tests the literal difference apex of each survivor. Normalizing the covering component by reflection is harmless: the parity requirement and the ultimate apex are both reflection invariant.

| k sites | depth | cover states | terminal components | tested presentations | hot words up to reversal |
|---:|---:|---:|---:|---:|---:|
| 49 | 47 | 14938 | 13330 | 124654 | 0 |
| 48 | 46 | 16368 | 14676 | 179174 | 0 |
| 47 | 45 | 18018 | 16265 | 279849 | 2 |

For an exact rerun, take the first source replay up to (but not including) its definition of apex, append the second replay's definition of pairScan, and call `pairScan(covers(k).words,k)` for the three k values. It returns the displayed counts and both words in their common orientation. They are not reverses: in both words row 31 is a single 2 at the left edge followed by fourteen zeros. More strongly the two normalized row-0 tapes differ at zero-based indices 30 and 31, their row-1 tapes at index 31 only, their row-2 tapes again at 30 and 31, and their row-3 tapes at no index. The invisible choice is therefore the local swap (6,10) ↔ (10,6), not two separate deep patterns.

## Prime starts to 10^15

The wheel through 23 forces a unique residue for each prime, and the wheel through 31 has respectively four and six allowed CRT charts per orientation modulo 200560490130. Screening each chart through 211 rules out every start above 211 and at most 10^15. The smaller odd starts fail direct trial division. This requires only failure of primality at a selected site, so it also rules out consecutive-prime realization in range. Since the full tuples are admissible, Dickson with composite guards would still realize either singleton choice as consecutive primes eventually.

```js
const X=[0,5,6,8,11,15,18,20,21,26,27,32,36,41,42,47,48,53,57,62,63,68,72,77,81,86,90,93,96,98,102,110,113,116,120,123,125,126,128,131,132,137,138,140,141,146];
function prime(n){for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>=2;}
const P=Array.from({length:210},(_,i)=>i+2).filter(prime);
const H=[105,107].map(x=>[...X,x].sort((a,b)=>a-b).map(t=>2*t));
const union=[...new Set(H.flat())];
if(P.some(p=>new Set(union.map(x=>x%p)).size===p))throw Error("union");
let [A,B]=H.map(w=>w.slice(1).map((x,i)=>(x-w[i])/2-1));const diff=[];
for(let d=0;A.length;d++){
 diff.push(A.flatMap((x,i)=>x===B[i]?[]:[i]));
 if(d===31&&String(A)!=="2,0,0,0,0,0,0,0,0,0,0,0,0,0,0")throw Error("rail");
 if(d===45&&A[0]!==2)throw Error("height");
 [A,B]=[A,B].map(y=>y.slice(1).map((x,i)=>Math.abs(x-y[i])));
}
if(JSON.stringify(diff.slice(0,3))!=="[[30,31],[31],[30,31]]"||diff.slice(3).some(x=>x.length))throw Error("switch");
let out=[];
for(const S of H)for(const O of [S,S.map(x=>292-x).reverse()]){
 for(let n=3;n<=211;n+=2)if(O.every(x=>prime(n+x)))throw Error("small start");
 const ok=p=>Array.from({length:p},(_,r)=>O.every(x=>(r+x)%p));
 let R=[0],M=1;
 for(const p of P.filter(p=>p<=31)){
  const a=ok(p);
  R=R.flatMap(x=>Array.from({length:p},(_,i)=>x+i*M).filter(y=>a[y%p]));
  M*=p;
 }
 if(M!==200560490130)throw Error("period");
 const T=P.filter(p=>p>31).map(p=>[p,ok(p)]);let n=0;
 for(const r of R)for(let x=r;x<=1e15;x+=M)if(x>211){
  n++;if(T.every(([p,a])=>a[x%p]))throw Error("survivor");
 }
 out.push([R.length,n]);
}
if(JSON.stringify(out)!=="[[4,19944],[4,19945],[6,29916],[6,29917]]")throw Error("size");
```
