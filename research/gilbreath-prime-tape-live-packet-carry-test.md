# Measuring the incoming carry on the actual prime tape

The [packet feasibility congruence](https://github.com/eliottcassidy2000/math/blob/70ade7a1a7610ac3d21c69952a8474594c8dc342/research/gilbreath-two-endpoint-packet-realizability.md) is necessary and sufficient to keep the two defects live **if** the genuine incoming carry is one at every step of the fixed cutoff. The [prime-edge cusp census](https://github.com/eliottcassidy2000/math/blob/3c388ac327341b48dfb73842642306cc651a8557/research/gilbreath-repair-cusp-on-prime-edge-tails.md) checked the suffix side. Here both sides are tested on the same marked prime prefixes, with the carry computed from the actual integer row.

For each starting right edge of length L≥2W, keep the cutoff m=L−W fixed in its absolute depth coordinate. Its initial suffix has W bits. Only start a test if all eight subsequent genuine primes are in the sieve range, so the denominator is the same across packet lengths. Check the first T congruence conditions from the initial suffix for T=1,2,4,8. Separately, on each of the following T true rows require the entry at depth m, in half units, to be exactly one. This is precisely the incoming carry for the old marked suffix when forming that new row. If it is one and the old suffix is binary, the new suffix stays binary by the exact recurrence; therefore the joint test certifies a genuine packet, not a replay with an invented incoming carry.

All results below are exact counts through 200,000. Within each row the vectors use durations 1,2,4,8.

    W    starts    feasible from initial suffix         also true unit carry at every step
     64   17847    8920,4381,1135,79                    4401,1068,83,0
    256   17463    8715,4290,1111,79                    4392,1123,76,1
    512   16951    8458,4166,1081,76                    4207,1023,89,1

The first column of counts is near the 2^(−T) uniform syndrome reference for these tested durations. The genuinely live counts are much smaller: at W=512, 4,207 starts last one step but only one lasts eight. This separates the two obligations sharply. The widths and start sets overlap, and neither counts nor approximate scales give an independence or asymptotic claim.

```js
function packets(N=200000){
const s=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!s[p]){P.push(p);for(let j=p*p;j<=N;j+=p)s[j]=1;}
const Ws=[64,256,512],Ts=[1,2,4,8],by=Ws.map(W=>({W,n:0,ok:[0,0,0,0],joint:[0,0,0,0],pending:[]}));
const col=[];let y=1;for(let j=0;j<512;j++){col.push(y);y=(y^(y<<1))&255;}
const A=new Int32Array(P.length);let L=0;
for(let i=2;i<P.length;i++){
 let x=(P[i]-P[i-1])/2,hot=-1;
 for(let j=0;j<L;j++){const o=A[j];A[j]=x;if(x>1)hot=j;x=Math.abs(x-o);}
 if(x>1)throw Error('apex');A[L++]=x;
 for(const k of by){
  for(const packet of k.pending){packet.age++;packet.live=packet.live&&A[packet.m]===1;
   const t=Ts.indexOf(packet.age);if(t>=0&&packet.live&&packet.maxAge>=Ts[t])k.joint[t]++;}
  k.pending=k.pending.filter(p=>p.age<8&&p.live&&p.age<p.maxAge);
  if(L<2*k.W||i+8>=P.length)continue;
  const m=L-k.W;if(hot>=m)throw Error('tail');
  let syn=1^col[k.W-1];for(let j=0;j<k.W;j++)if(A[m+j])syn^=col[j];
  let maxAge=0;k.n++;
  for(let t=0;t<Ts.length;t++)if((syn&((1<<Ts[t])-1))===0){k.ok[t]++;maxAge=Ts[t];}
  if(maxAge)k.pending.push({m,age:0,maxAge,live:true});
 }
}
return by.map(({pending,...r})=>r);
}
const got=packets();
const want=[
{W:64,n:17847,ok:[8920,4381,1135,79],joint:[4401,1068,83,0]},
{W:256,n:17463,ok:[8715,4290,1111,79],joint:[4392,1123,76,1]},
{W:512,n:16951,ok:[8458,4166,1081,76],joint:[4207,1023,89,1]}
];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
console.log(got);
```

The next arithmetic issue is joint conditioning: a proof needs the incoming carry along an actual address while retaining enough marked suffix information to detect each terminal bit. Neither unconditional repair scores nor a parity-only model supplies that input.
