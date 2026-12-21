# Gilbreath's first hit erases magnitude information, not height

The [reset-free finite fold test](https://github.com/eliottcassidy2000/math/blob/e571e03ca6d4fde8deb593894435ef69ff85bd66/research/erdos-gilbreath-reset-free-fold-block-suffix-law.md) distinguishes entering {0,1} from staying there. The exact integer interval propagation gives a different permanent conclusion at the first hit, even without any bound on later drivers: it erases the initial magnitude **within each parity class**.

Let F be the composition of the known folds x→|x−b| through some depth, and let the entering integer range be [0,H], H≥1. Its exact image is an integer interval [l,u]; each fold takes an interval to an interval, and has parity x−b mod 2. Thus the image of inputs of a given parity is exactly the corresponding parity slice of the full image, with the output parity translated by the sum of the drivers. This does not require independent lifts or exact knowledge of the entering height.

* The first time the width is at most one (for H≥2) is **exactly** the first hit of {0,1}. A fold only shrinks width if b lies strictly inside the previous interval; the new interval then begins at zero. Both parity classes are present, so width zero is impossible. For every later fold the interval remains a pair of adjacent integers. Its lower endpoint y updates by max(y−b,b−y−1), equivalently its midpoint follows the same absolute fold. Neither parity class can regain any dependence on the entering magnitude, even though the pair can climb arbitrarily high.
* With a measured entering parity, the singleton occurs as soon as width ≤1, or at width 2 if the translated parity is opposite the parity of l. The latter can happen much sooner. Once these parity-matched inputs meet, arbitrary later folds preserve their exact equality.
* Remaining in {0,1} after the simultaneous hit requires every remaining driver to be ≤1: the first driver b>1 sends the pair to {b−1,b}. This statement is for the entire pair, not a single known parity branch.

## Exact million-gap reheat census

Scan the same 1,048,576 half-gaps from 3 through 16,290,089, with H=77, actual preceding integer drivers, and the parity of the actual entering half-gap for the one-branch test. Inspect the first 198 available folds of every endpoint.

- Both-branch coalescence occurs by 198 folds for every j≥153 (133 early misses, last j=152), agreeing with the known first-hit test. The first worst case is j=257219.
- The known-parity branch coalesces strictly earlier at 473,469 endpoints with both hits. The largest gain is 69 folds at j=983033, appending prime 15,204,517: fold 13 gives exact image {1} for the measured branch, while the full interval is {0,1,2}; the full interval first hits {0,1} at fold 82. The worst known-parity cost is still 198. There are 132 early misses for this test, last j=144.
- At 96,881 endpoints the full pair subsequently leaves {0,1}; at 68,175 it gets far enough that both remaining candidates are at least 2. The maximum later upper value is 66: at j=325862, appending prime 4,652,689, the pair is {0,1} at fold 11 and then {65,66} at fold 12. The last observed unsafe fold anywhere after coalescence is 145, first at j=733720, appending prime 11,116,219.

The calculation quantifies how often the first-hit proof would falsely be read as persistence, and how much entering-height information is actually lost. The parity-branch calculation is exact for raw half-gap replacements of the given parity up to 77 with the preceding gaps fixed. It does not certify a uniform cap or remove the need to check later height when proving the leading wall.

## Exact replay

```js
const N=1<<20,L=16290089,sieve=new Uint8Array(L+1),a=new Uint8Array(N);
for(let i=3;i*i<=L;i+=2)if(!sieve[i])for(let j=i*i;j<=L;j+=2*i)sieve[j]=1;
let p=3,k=0;for(let i=5;i<=L;i+=2)if(!sieve[i]){a[k++]=(i-p)/2;p=i;}
if(k!==N)throw Error(k);
const lo=new Uint8Array(N),hi=new Uint8Array(N).fill(77),done=new Uint16Array(N),hit=new Uint16Array(N),firstHigh=new Uint16Array(N),warmAt=new Uint16Array(N),lastWarm=new Uint16Array(N),peaks=new Uint8Array(N),known=new Uint16Array(N),tag=Uint8Array.from(a,x=>x&1);
for(let r=0;r<198;r++){
  for(let j=r+1,i=0;j<N;j++,i++){
    const b=a[i],l=lo[j],u=hi[j];const ll=Math.max(0,l-b,b-u),uu=Math.max(b-l,u-b);
    lo[j]=ll;hi[j]=uu;tag[j]^=b&1;if(!known[j]&&(uu-ll<=1||(uu-ll===2&&((tag[j]^ll)&1))))known[j]=r+1;
    if(uu-ll<=1&&!done[j])done[j]=r+1;
    if(uu<=1&&!hit[j])hit[j]=r+1;
    if(done[j]&&ll>=2&&!firstHigh[j])firstHigh[j]=r+1;if(done[j]&&uu>1){if(!warmAt[j])warmAt[j]=r+1;lastWarm[j]=r+1;peaks[j]=Math.max(peaks[j],uu);}
  }
  for(let i=0;i<N-r-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
}
let mx=0,imax=0,missing=0,last=0,early=0,largestGain=0,igain=0,preheat=0,warm=0,warmMax=0;
let hot=0,prevHot=0,kmax=0,klast=0,kmiss=0,kearly=0,kgain=0,kj=0,peak=0,pj=0,late=0,lj=0;
for(let j=1;j<N;j++){
 if(!known[j]){kmiss++;klast=j;} else {kmax=Math.max(kmax,known[j]);if(done[j]&&known[j]<done[j]){kearly++;if(done[j]-known[j]>kgain){kgain=done[j]-known[j];kj=j;}}}
 if(peaks[j]){hot++;if(peaks[j]>peak){peak=peaks[j];pj=j;}if(lastWarm[j]>late){late=lastWarm[j];lj=j;}}
 if(!done[j]){missing++;last=j;continue;}
 if(done[j]>mx){mx=done[j];imax=j;}
 if(hit[j]>done[j]){early++;if(hit[j]-done[j]>largestGain){largestGain=hit[j]-done[j];igain=j;}}
 if(done[j]===firstHigh[j])warm++;if(firstHigh[j]){if(firstHigh[j]>warmMax)warmMax=firstHigh[j];if(hit[j]&&firstHigh[j]>hit[j])preheat++;}
}
console.log({mx,imax,missing,last,early,largestGain,igain,preheat,warm,warmMax,hot,kmax,klast,kmiss,kearly,kgain,kj,peak,pj,late,lj});
```
