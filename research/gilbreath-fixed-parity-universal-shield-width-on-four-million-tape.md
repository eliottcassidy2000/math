# Exact universal cap-three shield widths for a fixed parity tape

Fix a parity tape, with any cap-three heights realizing it. A shield fixes the heights in a prefix; **every** choice in the remaining tail is allowed so long as the parity tape is unchanged. This is not the universal 0/M-tail problem with varying parity. The [minimum whole-wall edit problem](https://github.com/eliottcassidy2000/math/blob/1edf2eda1e8947a9145d1996a75b63de32395f19/research/gilbreath-cap-three-full-wall-minimum-parity-preserving-edits.md) instead fixes an entire initial height word and minimizes edits to that word.

For a nonzero Pascal boundary tape, let f be the first 1 and b(j) the most recent 1 at or before j. By the cited wall predicate, the input must start with f zeros followed by 1, and the intervals [j−b(j),j] must each contain an interior mark (height 1 or 2). For each age a occurring after the first 1, retain only its **first** endpoint R_a. All later intervals with that same left endpoint contain [a,R_a]. This gives a canonical finite list of exactly A+1 nested-by-left-and-right-endpoint constraints when the maximum age A is finite. A finite universal prefix exists iff the maximum age is finite, and its exact minimum width is **1+max(f,A)**. If a later interval starts outside the fixed prefix, an all-extreme suffix fails; otherwise placing interior marks from f through the last fixed position meets every interval. The initially forced zeros are not selectable interior sites. When parity is entirely zero the only safe word is all-zero, and every finite nontrivial tail must be fixed in full.

## Survivability at the same fixed parity

Fix a set P of protected interior sites including f, with the mandatory leading zeros also protected. Permit up to e other interior marks to be turned into their parity-matching extremes after fixing the shield. Every essential interval hit by P is satisfied regardless. Every residual interval [a,R_a] needs at least e+1 unprotected interior sites in the fixed prefix: if not, erase those sites and fill the free tail with extremes. Residual intervals start strictly to the right of f. Thus feasibility requires R_a−a≥e for every residual interval, and the minimum width is the larger of 1+max(P) and the largest a+e+1 over residual intervals. At that minimum width (or any larger one), clip all right endpoints to the last fixed site. Scan in increasing right endpoint order and add the rightmost still-free required number of marks to each deficient interval. This is minimum-cardinality: exchange an uncommitted mark of an optimum with the greedy choice to its right. It cannot hurt later intervals because their right endpoints are no earlier and their starts cannot exclude the rightward replacement while containing the old mark. Earlier intervals are satisfied by the already committed choices.

## Exact four-million-gap example

On the [recorded parity tape of 4,194,304 genuine odd-prime half-gaps](https://github.com/eliottcassidy2000/math/blob/98f26597ddfb0b0cbc4b20a512a48ad3864e7c19/research/gilbreath-actual-prime-pascal-plateaus-four-million.md) from 3 through 71,378,621, f=0 and A=24. A synthetic shield of width **25** is optimal; the optimum uses four interiors at indices 0,1,9,24. The parity dictates the chosen heights: 1 at all four of these indices. Four intervals force four distinct marks: [0,0], [1,1], [2,9], and [24,1451862]. In particular, both first positions must be protected to withstand even one arbitrary interior-mark erasure.

If only {0,1} are protected, the results at e=0,…,7 are:

| Mark erasures e | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum width | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 |
| Minimum extra interiors at that width | 2 | 4 | 6 | 8 | 11 | 14 | 17 | 20 |

Eight erasures are impossible at **any** width with these two protected marks: the interval [2,9] has only eight sites and misses both protected positions. This computation uses actual parity only; all synthetic heights and mark deformations are hypothetical, and it gives no infinite bound on A for actual primes.

```js
function readTape(){
 const N=2**22, L=72000000, bad=new Uint8Array((L>>1)+1), v=new Uint8Array(N);
 for(let p=3;p*p<=L;p+=2)if(!bad[p>>1])for(let j=p*p;j<=L;j+=2*p)bad[j>>1]=1;
 let n=0,last=3;
 for(let p=5;p<=L&&n<N;p+=2)if(!bad[p>>1]){v[n++]=((p-last)>>1)&1;last=p;}
 if(n!==N||last!==71378621)throw Error("range");
 const prefix=v.slice(0,60);
 for(let j=1;j<N;j*=2)for(let s=0;s<N;s+=2*j)for(let i=0;i<j;i++)v[s+j+i]^=v[s+i];
 const R=[];let b=-1;
 for(let j=0;j<N;j++){
  if(v[j])b=j;
  if(b>=0&&R[j-b]===undefined)R[j-b]=j;
 }
 return {prefix,R};
}
function choose(R,P,e){
 const H=R.map((u,l)=>[l,u]).filter(([l,u])=>!P.some(x=>x>=l&&x<=u));
 if(H.some(([l,u])=>u-l+1<e+1))return null;
 const W=Math.max(...P.map(x=>x+1),...H.map(([l])=>l+e+1));
 const X=[];
 for(const [l,u] of H){
  let n=e+1-X.filter(x=>x>=l&&x<=u).length;
  for(let j=Math.min(u,W-1);n>0;j--)if(!X.includes(j)){if(j<l)throw Error("budget");X.push(j);n--;}
 }
 return {W,X:X.sort((a,b)=>a-b)};
}
const {prefix,R}=readTape();
if(R.join()!=="0,1,9,10,11,12,13,334,986,1421,1422,1423,2888,2889,46791,46792,95163,95164,584684,895513,895514,895515,1451860,1451861,1451862")throw Error("intervals");
if(choose(R,[0],0).X.join()!=="1,9,24"||choose(R,[0],1)!==null)throw Error("clean / singleton");
const F=Array.from({length:9},(_,e)=>choose(R,[0,1],e));
if(F.map(x=>x?.W).join()!=="25,26,27,28,29,30,31,32,"||F.map(x=>x?.X.length).join()!=="2,4,6,8,11,14,17,20,")throw Error("frontier");

```
