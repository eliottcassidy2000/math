# Zero-lookahead extension of the dense one-erasure certificate

Under the same dense prime bank and the same coarse bands, every prefix through 8,388,608 half-gaps preserves the leading wall and its whole row 174, whenever that row exists. There is no lookahead and no supplied endpoint. This extends the [unmarked final-prefix result](https://github.com/eliottcassidy2000/math/blob/a995cd5f29d18b1949371f4a14f71d4b7af99f49/research/hadamard-gilbreath-row174-one-erasure-prime-power-certificate.md); it does not assert unique endpoints at intermediate stops.

For the larger all-prime-powers language, see also [Neményi's independent zero-delay replay](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md). The early-wall replay below allows that larger language too.

Erdős's [eight-test, zero-delay replay](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) handles erasures outside the eight-test panel. For a lost test in the panel, take the exact forward graph from our final-prefix replay, **without** discarding open paths. All open episodes have just one extra record and last exactly one layer. The only alterations on a path are closed one-site swaps (which necessarily use an erased-prime power), and possibly the last open one-site deviation. Once neither of the two gaps incident to a power is in the current 175-gap cone, delete that old swap: the resulting cone is unchanged. With all such swaps deleted, a path whose final open site is prime also passes the original eight-test panel. The three closed swaps and four doomed powers thus give a finite list of online cones.

A surviving swap at position i can affect the rightmost row-174 cell at stops i through i+175. The case n=i uses one altered gap; n=i+1 returns to the true prime. At n>i+1, the sole other possible change in these cones is a prime at the final open position; no other power is in range for the same erasure. A doomed power contributes just at its own layer. The replayer evaluates exactly these right-edge cones and reports **563 binary checks** (182 for loss of 5, 182 for 7, 199 for 11). Every earlier row-174 cell is the rightmost cell of a shorter prefix. Since all candidates have the same raw parities, every binary cell agrees with the actual value.

For the left wall before depth 174, allow all prime powers simultaneously, not just powers of a single erased prime. The direct early diagonal replay visits 328 histories over 174 layers, at most four at once, with every apex 0 or 1. The leading entry of the full-gap array starting at 2 consequently stays 1. After depth 174, the certified binary row and its XOR descendants fix that entry. As for the final-prefix theorem, two erasures still fail.

## Replay addition
Insert this block at the end of the [original exact replayer](https://github.com/eliottcassidy2000/math/blob/4ad0d2606ab1d96a8046b528fe0496c0ba9ac088/research/hadamard-gilbreath-row174-one-erasure-prime-power-replay.js). Indices and all gaps are integral.

```js
{

let output=[];
for(const {p,groups} of results) {
  let runs=[],checks=0,mismatch=[];
  for(const [l,L,open] of groups){
    if(L.length!==1||open)throw Error("needs general code");
    const i=l+1,x=L[0].find(x=>x!==0),val=P[i]+x;
    let z=val;while(z%p===0)z/=p;if(z!==1)throw Error("not power");
    const closes=step[i]===-x;
    for(let n=Math.max(175,i);n<=Math.min(N,i+(closes?175:0));n++){
      const f=n-175, a=Int16Array.from({length:175},(_,j)=>(P[f+j+1]-P[f+j])/2);
      const choices=[0];
      if(n>i+1&&step[n-1]&&!c[(P[n]+step[n-1])>>1])choices.push(step[n-1]);
      for(const y of choices){
        const v=a.slice();if(i-1>=f)v[i-1-f]+=x/2;if(n>i&&i>=f)v[i-f]-=x/2;if(y)v[174]+=y/2;
        for(let r=1;r<=174;r++)for(let k=0;k<175-r;k++)v[k]=Math.abs(v[k]-v[k+1]);
        checks++;if(v[0]>1)mismatch.push({n,y,v:v[0],i,val});
      }
    }
    let left=null;
    if(i<175){
      const v=Int16Array.from({length:i},(_,j)=>(P[j+1]-P[j])/2);
      v[i-1]+=x/2;left=[];
      for(let r=0;r<i;r++){
        left.push(v[0]);for(let k=0;k<i-r-1;k++)v[k]=Math.abs(v[k]-v[k+1]);
      }
      if(left.some(z=>z>1))throw Error("left wall");
      left=Math.max(...left);
    }
    runs.push({i,val,closes,left});
  }
  output.push({p,runs,checks,mismatch});
}
console.log(JSON.stringify(output,null,2));
if(output.reduce((a,b)=>a+b.checks,0)!==563||output.some(b=>b.mismatch.length))throw Error("online collars");
}
{
const valid=n=>{let k=2;for(;k*k<=n&&n%k;k++);if(k*k>n)return true;while(n%k===0)n/=k;return n===1};
let curr=[[3,[]]],total=0,peak=0;
for(let i=1;i<=174;i++){
 const a=(P[i]-P[i-1])/2,s=step[i-1]/2,next=[];
 for(const [pos,prev] of curr)for(const x of(s?[a,a+s]:[a])){
  const u=pos+2*x;if(!valid(u))continue;
  const t=[x];for(let j=0;j<prev.length;j++)t.push(Math.abs(prev[j]-t[j]));
  if(t.at(-1)>1)throw Error("nonbinary early left wall");
  next.push([u,t]);total++;
 }
 curr=next;peak=Math.max(peak,curr.length);
}
if(total!==328||peak!==4)throw Error("early census");
console.log({total,peak});
}
```
