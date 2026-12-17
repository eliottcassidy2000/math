# Actual stride-eight drift scan through two billion

We extend the [prior exact scan through one billion](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md) by sieving every actual prime from 999,999,001 through 2,000,000,000. The overlap is more than enough for packets crossing the previous ceiling: by the existing wheel bound they have at most 27 marks, hence span at most 8·26+4=212.

The maximum through two billion is still **14** in both the unrestricted and the no-full-width-jump models, and the old witness starting at 352,855,109 remains the unique length-14 start in each model. Within the new interval alone, the maximum is **13 unrestricted** and **10 without full-width jumps**.

The one length-13 packet starts at 1,103,196,151, with offsets
```
0,2,0,4,4,0,4,2,2,0,2,0,0
```
relative to stride eight and that starting value. The three ten-prime no-jump packets start at 1,179,454,531, 1,321,383,487, and 1,831,030,763. The tight packet primes and all intervening odd integers were independently trial-divided. These are actual consecutive primes without a CRT or prime-tuple assumption. The new interval has 47,374,798 primes.

## Replay

Keep the relative coordinate w_i=p_i−8i up to a translation; a suffix belongs to the offset model iff its maximum and minimum relative coordinates are at most four apart. A gap outside [4,12] resets both suffixes; gaps 4 and 12 also reset the neighboring-only version. An excluded old left endpoint remains excluded forever, since the incompatible pair cannot disappear while that endpoint stays. A short ring suffices by the prior wheel bound. This check is independent of the prior scan's three-offset-state recurrence.

```js
const start=999999001, stop=2000000000, span=1<<21;
const lim=Math.floor(Math.sqrt(stop)),base=new Uint8Array(lim+1),ps=[];
for(let i=3;i<=lim;i+=2)if(!base[i]){
 ps.push(i);if(i*i<=lim)for(let j=i*i;j<=lim;j+=2*i)base[j]=1;
}
let prev=0,i0=0,noj0=0,lastN=0,w=0,max=[0,0],starts=[[],[]],scanned=0;
const pp=new Float64Array(64),ww=new Int32Array(64);
for(let low=start;low<stop;low+=span*2){
 const size=Math.min(span,Math.floor((stop-low)/2)+1),mark=new Uint8Array(size);
 for(const p of ps){
  let j=p*p;
  if(j<low){j=Math.ceil(low/p)*p;if(j%2===0)j+=p;}
  for(let k=(j-low)/2;k<size;k+=p)mark[k]=1;
 }
 for(let j=0;j<size;j++)if(!mark[j]){
  const n=low+2*j,g=n-prev,now=lastN++;
  if(g<4||g>12){i0=now;noj0=now;w=0;}else{w+=g-8;if(g===4||g===12)noj0=now;}
  prev=n;pp[now&63]=n;ww[now&63]=w;let lo=w,hi=w,i=now-1;
  for(;i>=i0;i--){
   if(now-i>=60)throw Error("wheel bound failed");
   const z=ww[i&63],l=Math.min(z,lo),h=Math.max(z,hi);
   if(h-l>4)break;
   lo=l;hi=h;
  }
  i0=i+1;
  for(const [e,v] of [i0,Math.max(i0,noj0)].entries()){
   const len=now-v+1;if(len<max[e])continue;
   if(len>max[e]){max[e]=len;starts[e]=[];}
   starts[e].push(pp[v&63]);
  }
  scanned++;
 }
}
if(JSON.stringify([scanned,max,starts])!==JSON.stringify([
 47374798,[13,10],[[1103196151],[1179454531,1321383487,1831030763]]
]))throw Error(JSON.stringify([scanned,max,starts]));
```

This advances a finite actual-prime census only. The [full CRT guard discussion](https://github.com/eliottcassidy2000/math/blob/a8b311e0d805d8f9605e4e1b75382484319aec6c/research/heraclitus_gilbreath_stride8_counted_crt_consecutivity_density_reversal.md) is about modeled endpoint lengths 25 and 27, not all length-14 runs. None of these calculations bounds the actual anchored prime-2 wall.
