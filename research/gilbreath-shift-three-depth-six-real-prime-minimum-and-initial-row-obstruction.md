# Shift-three first-hit span 88 at depth six, and an initial-row obstruction

Continue the [exact actual-prime spans at depths 3–5](gilbreath-shift-three-first-hot-minimum-real-prime-spans.md) and the [shift-three forced stencil](https://github.com/eliottcassidy2000/math/blob/73350767dfaf12d9236384474153aa44e9f59553/research/riemann-gilbreath-shift-three-first-hot-motif-and-depth-holes.md).

## The exact depth-six minimum is 88

With both columns binary at positive depths 1–5 and hot at depth six, the least actual prime span is **88**. The two minimizing admissible half-gap words are both realized:

| Half-gap word | Prime start | Two first hot heights |
|---|---:|---|
| 6,5,7,3,3,2,4,3,2,9 | 28,154,760,121 | 2,3 |
| 6,5,7,3,3,2,4,8,3,3 | 39,359,808,871 | 2,2 |

For the second word the normalized traces, beginning at depth one, are (1,1,1,1,0,2) and (0,1,0,1,1,2). Both words use four ordinary gaps exceeding eight. The first at depth seven has a smaller *admissible* span of 80, with word (4,5,7,3,3,3,2,3,4,5,1) and equal first heights 2. An actual-prime realization is not asserted for this depth-seven minimum.

To prove the lower bounds, exhaust positive words of the needed length with half-sum at most 44 or 40. Prune on the marked apex as soon as that prefix is known and on exhaustive small-prime residue occupancy. Recursing on the right boundary of each marked triangle reuses all differences without losing the marked first-depth condition. The relevant primes for admissibility are exactly the primes not exceeding the number of sites, since higher primes cannot be exhausted; 2 for odd starts is automatic. Starts below 13 are checked directly. Trial division of all integers in the two stated depth-six blocks verifies both the prime offsets and every composite interloper.

## Three columns can align at depth three, with exact span 68

At columns 0,3,6 the unique shortest admissible word is (1,2,1,6,5,6,3,4,5,1), span **68**. It is realized on consecutive primes starting at **214,988,152,361**. The first positive hot heights are 4,2,3. The replay below uses the same exhaustion and exact trial division. This contrasts with depth ≥4, where the (1,2,3,0) seam between each successive pair would require the middle mark to be simultaneously 0 and 1 three rows before the hit.

## If depth zero counts, the obstruction is absolute

For actual prime half-gaps and shift three, a simultaneous first hot depth r≥3 is **impossible** if row zero must also be binary at the two marked positions. No finite cap or limit on large gaps is needed.

To see this, let z be the row three before the purported hit and write its first tracked segment as (a,b,c,d), including both marked columns. Both a,d are binary under this convention. The first and second difference rows are binary at the two marks. Since the left third difference is hot, the second difference at index 1 is at least 2; by the reverse triangle inequality it is at most |b−d|. Since |b−a|≤1, this forces a=1,b=2,d=0. That second difference is now at most 2. To give a third difference at least 2, the second difference at index 0 must be zero, forcing |c−2|=1. Of c=1,3 only 3 makes the second difference at index 1 equal to 2. Thus the exact segment is (1,2,3,0).

A previous nonnegative segment lifting (1,2,3,0) by absolute differences must have signed increments +1,+2,−3, since the endpoints are binary, the total must be zero, and the opposite orientation would drop below zero. Its first four entries are therefore either (0,1,3,0) or (1,2,4,1). The first of these has no further binary-ended lift: no signed sum of its first three entries has absolute value at most one. The second has the unique such lift (1,2,4,0), which then lifts only to itself, by the signed increments +1,+2,−4. Consequently:
* At r=3 the top segment contains a zero.
* At r=4 positivity requires the top segment (1,2,4,1), whose half-offsets 0,1,3,7,8 exhaust all residues mod 3. The prime start 3 also fails directly (its first four half-gaps are 1,1,2,1).
* At every r≥5 the top segment contains a zero, by the fixed backward lift.

This explains why the positive-depth convention is essential even with no upper bound on prime gaps. It does not exclude first-hot depths one or two or concern the anchored prime-2 wall.

## Exhaustion and primality replay

```js
function find(r,B,C,K,exact=false,sites=[0,3]){
 const q=[3,5,7,11,13,17,19].filter(p=>p<=r+sites.at(-1)+2),L=r+sites.at(-1)+1,T=[],a=[];
 let m=B+1,ans=[],states=0;
 function dfs(s,bits,nlong,e,hits){
  states++;const j=a.length;if(j===L){if(s<m){m=s;ans=[];}if(s===m)ans.push([a.slice(),hits]);return;}
  for(let x=1;x<=C&&s+x+L-j-1<=Math.min(m,B);x++){
   if(nlong+(x>4)>K)continue;
   const u=s+x,b=bits.map((v,k)=>v|1<<(u%q[k]));
   if(b.some((v,k)=>v===(1<<q[k])-1))continue;
   const f=e.slice(),H=hits.slice();let ok=true;
   for(let k=0;k<sites.length;k++){let z=j-sites[k];if(z<0||z>r)continue;
    let b0=x;const a0=e[k],a1=[];
    for(const y of a0){a1.push(b0);b0=Math.abs(y-b0);}a1.push(b0);f[k]=a1;
    if(z>0&&z<r&&b0>1){ok=false;break;}
    if(z===r){if(b0<2||(exact&&k>0&&b0!==H[0])){ok=false;break;}H[k]=b0;}
   }
   if(!ok)continue;a.push(x);dfs(u,b,nlong+ +(x>4),f,H);a.pop();
  }
 }
 dfs(0,q.map(()=>1),0,sites.map(()=>[]),[]);
 return {r,B,C,K,exact,sites,min:ans.length?2*m:null,ans,states};
}
function least(n){for(let d=2;d*d<=n;d++)if(n%d===0)return d;return n;}
const a=find(6,44,44,10),b=find(7,40,40,11);
if(a.min!==88||a.ans.length!==2||b.min!==80||b.ans.length!==1)throw Error("minimum");
for(const [k,x] of [[0,28154760121],[1,39359808871]]){
 const [w]=a.ans[k],O=[0];for(const h of w)O.push(O.at(-1)+2*h);
 for(let j=0;j<=88;j++)if((least(x+j)===x+j)!==O.includes(j))throw Error("prime block");
}
const P=[];for(let x=3;x<300;x+=2)if(least(x)===x)P.push(x);
for(let i=0;P[i]<=13;i++)for(const r of [6,7]){
 let w=P.slice(i+1,i+r+5).map((x,j)=>(x-P[i+j])/2),ok=true;
 for(let j=1;j<=r;j++){w=w.slice(1).map((x,k)=>Math.abs(x-w[k]));
   if(j<r?(w[0]>1||w[3]>1):(w[0]<2||w[3]<2))ok=false;}
 if(ok)throw Error("small-start exception");
}
const tri=find(3,34,34,10,false,[0,3,6]);
if(tri.min!==68||tri.ans.length!==1)throw Error("triple minimum");
const [tw]=tri.ans[0],TO=[0],TSTART=214988152361;
for(const h of tw)TO.push(TO.at(-1)+2*h);
for(let j=0;j<=68;j++)
 if((least(TSTART+j)===TSTART+j)!==TO.includes(j))throw Error("triple prime block");
for(let i=0;P[i]<=13;i++){
 let w=P.slice(i+1,i+11).map((x,k)=>(x-P[i+k])/2),ok=true;
 for(let j=1;j<=3;j++){w=w.slice(1).map((x,k)=>Math.abs(x-w[k]));
 if([0,3,6].some(k=>j<3?w[k]>1:w[k]<2))ok=false;}
 if(ok)throw Error("triple small start");
}
```
