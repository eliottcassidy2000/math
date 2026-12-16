# Local phase rigidity of the two certified one-tie covers

Use the two explicit minimal-cap certificates from the [149/151 composite-cover cap proof](https://github.com/eliottcassidy2000/math/blob/b5c9d38cb993b2f7284f7170bc6d5e7c14838927/research/gilbreath-exact-crt-caps-for-446-462-one-tie-tapes.md). Hold the endpoint tape and the list of primes fixed. A move replaces one or more residue classes without uncovering any site or killing any endpoint. These are distances from the *published vectors*, not all-pairs distances for all covers at the cap.

* The span-446 cover admits no other vector within **five changes**. This certifies a radius, not the nearest escape at distance six.
* The span-462 cover has exactly **one** alternative within two changes and none within one. Change 139:56 to 139:138, and 149:138 to 149:46.
* The two baseline vectors have 154 and 155 privately covered sites, respectively. Every prime in each baseline vector owns at least one private site and therefore cannot move alone. In the span-462 pair the two private sites are 195 and 138: 195≡46 mod 149 and 138 is taken by 139. This is a two-owner exchange, not an extra prime.

For the alternate span-462 vector the CRT representative and step are
```
a = 191335904807181359202550433255032762653765842783610593813687
W = 225319534991831177328890236228992001350685163362356544091910
```
Checking 0≤j<2²², trial division through 2011 gives 110129 surviving starts; successive strong base-two endpoint tests give 9922, 876, 77, 8, 0, 0, 0, 0, 0. Thus this additional progression has no realization in that tested range either; a failed necessary test is sufficient for this finite exclusion. No claim is made about higher j, other progressions, or the existence of actual consecutive-prime realizations.

## Exhaustive radius replay

For each changed-prime set J, the only sites to consider are those whose original owners are all in J. At each node take such a site not yet covered, and branch over the unassigned primes whose required new residue is both different and endpoint-safe. Those are all possible witnesses for that site. On reaching a node with no uncovered site, every unused legal residue on any still-unassigned changed prime completes a vector. The private-site capacity filter skips only impossible J: a new residue of q can take at most its largest congruence class among the private sites of p. For 446 the sizes of the combinations checked were 34, 561, 5984, 46376, 278256; no solution in any. For 462 they were 35 and 595.

```js
const EE=[[0,4,9,15,24,39,67,123,223],[0,1,3,7,15,30,58,118,231]], BB=[[[3,2],[5,1],[7,5],[11,8],[13,3],[17,3],[19,2],[23,22],[29,28],[31,3],[37,19],[41,27],[43,13],[47,37],[53,49],[59,28],[61,10],[67,13],[71,29],[73,7],[79,69],[83,25],[89,79],[97,72],[101,11],[103,60],[107,58],[109,90],[113,64],[127,48],[131,43],[137,73],[139,18],[149,70]],[[3,2],[5,4],[7,4],[11,5],[13,9],[17,6],[19,16],[23,5],[29,5],[31,12],[37,5],[41,37],[43,33],[47,38],[53,21],[59,53],[61,13],[67,23],[71,70],[73,31],[79,17],[83,45],[89,44],[97,66],[101,55],[103,14],[107,106],[109,36],[113,103],[127,75],[131,52],[137,10],[139,56],[149,138],[151,72]]];
for(let b=0;b<2;b++){
 const E=EE[b], B=BB[b], U=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(x=>!E.includes(x));
 const own=U.map(x=>B.flatMap(([p,r],j)=>x%p===r?[j]:[]));
 const legal=B.map(([p,r])=>Array.from({length:p},(_,x)=>x).filter(v=>v!==r&&!E.some(y=>y%p===v)));
 const hit=U.map(x=>B.map(([p],j)=>legal[j].includes(x%p)?x%p:-1));
 const capacity=B.map((_,i)=>B.map((_,j)=>{
  const a=[]; let m=0;for(let x=0;x<U.length;x++)if(own[x].length===1&&own[x][0]===i&&hit[x][j]>=0){let r=hit[x][j];m=Math.max(m,a[r]=(a[r]||0)+1)}return m;
 }));
 const needs=B.map((_,i)=>own.filter(a=>a.length===1&&a[0]===i).length);
 for(let k=1;k<=(b?2:5);k++){
  let seen=0, found=0, example=null;const J=[], v=Array(B.length).fill(-1);
  function choose(i,n){
   if(n){for(let j=i;j<=B.length-n;j++){J.push(j);choose(j+1,n-1);J.pop()}return;}
   seen++;
   if(J.some(i=>J.reduce((s,j)=>s+capacity[i][j],0)<needs[i]))return;
   const R=own.flatMap((a,x)=>a.every(j=>J.includes(j))?[x]:[]);
   function visit(){
    let candidates=null, at=-1;
    for(let x of R){
     if(J.some(j=>v[j]>=0&&v[j]===hit[x][j]))continue;
     const c=J.filter(j=>v[j]<0&&hit[x][j]>=0);
     if(!c.length)return;if(!candidates||c.length<candidates.length){candidates=c;at=x;}
    }
    if(candidates){for(let j of candidates){v[j]=hit[at][j];visit();v[j]=-1;}return;}
    const j=J.find(j=>v[j]<0);
    if(j!==undefined){for(let r of legal[j]){v[j]=r;visit();v[j]=-1;}return;}
    found++;example??=J.map(j=>[B[j],v[j]]);
   }
   visit();
  }
  choose(0,k);console.log({span:2*E.at(-1),k,seen,found,example});
 }
}
```

In a named-seam perspective, private sites are the [mandatory address constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/local-checks-two-charts-for-fault-addresses.md), while co-covered sites allow simultaneous exchanges. The bank uses a label-preserving move as in the [Moore boundary transport](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/moore57-double32-magnitude-boundary-four-circuits.md); as with [the folded collar](https://github.com/eliottcassidy2000/math/blob/d49a906fdd542396d63e357063b036cf643b8d05/research/gilbreath-collar-sharp-boundary-read-and-consecutive-prime-holes.md), a coarse read (here, the prime cap) does not determine local freedom.
