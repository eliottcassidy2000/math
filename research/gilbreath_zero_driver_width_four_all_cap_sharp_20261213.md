# Four neutral columns need exactly 2H+2 representative ticks for every H≥4

Combine the [width-three transient estimate](https://github.com/eliottcassidy2000/math/commit/df34a5feaace16483e95f9283049b4e861d24915), the [all-cap no-doubling and cap-five witness](https://github.com/eliottcassidy2000/math/commit/3ff03c1e86f90a8d17f57c87fcaad4829290fb81), and the [paired-fold trapping interval](https://github.com/eliottcassidy2000/math/commit/6035930388b79b94ff96ffa6bac30eb4d8cbfb70).

Write the four columns **from the right boundary outwards** as (a,b,c,d). With zero boundary their update is (a,|b−a|,|c−b|,|d−c|). At cap H≥4 the largest first cyclic time is **2H−1**. Since the period always divides 4, the exact longest shortest representative of a zero run is **2H+2**. Integer fold pairs, not just the Pascal parity clock, drive the proof. In particular the phase of a pair is a necessary mark, as in the archived four-vertex XOR chart; the height bound below keeps the additional integer coordinate that chart doesn't read.

## The diagonal case a=H

We prove μ≤2a−1 for a≥6. The second column already alternates u,v with u≤v and u+v=a. Align the smaller driver u first, costing at most one tick.

If u=v, b is constant and the suffix (b,c,d) is the width-three neutral system. Use its bound. If 1≤u<v, the two-tick return on c in [0,a] is c↦c+(v−u) below u, and c↦a−c at or above u. A value above v first enters below u; below u it needs at most u increments to enter [u,v], which it cannot overshoot. Consequently it aligns on its periodic interval in at most u+1 pairs. Once there, successive c-driver pairs have the form (s+u,s), each reflecting d as u−d on [0,u] and lowering a height d>u by at least u. After at most ceil((a−u)/u) such pairs the four-column state is cyclic. For u≥2 this gives
```
μ ≤ 1+2(u+1)+2 ceil((a−u)/u)
  = 1+2(u+ceil(a/u)) ≤ 2a−1.
```
For u=2 the last bound starts at a=6 and remains true; for u≥3 it holds at a=2u+1 and remains true since a−ceil(a/u) is nondecreasing.

For u=1, a c already in [1,a−1] needs no preliminary pair. If c=0 the first pair has drivers (0,1) on d, so d≤a−1 when c enters the interval. If c=a the first pair has drivers (a,a−1), sending d to |1−d|≤a−1 while c becomes 0. The next pair (0,1) sends d to ≤a−2 and c enters the interval. Each preliminary pair therefore saves at least one subsequent pair, giving at most 2(a−1) ticks after alignment, or 2a−1 with alignment.

For u=0 the c drivers, grouped in pairs, are (c,c) and (a−c,a−c) from the start of the aligned phase. Set s=min(c,a−c). If s=0, both pair returns fix [0,a]. If s>0, the pair with driver s fixes [0,s] and reduces d>s by at least two. The other pair does not increase d (and fixes [0,s]). If the s-pair comes first, after at most ceil((a−s)/2) such pairs entry takes ≤2a−2 ticks. If it comes second and s≥2, the same count costs at most 4ceil((a−s)/2)≤2a−2. If it comes second and s=1, this bound suffices when a is odd. When a is even, the first large pair (a−1,a−1) already makes d≤a−1, so at most ceil((a−2)/2) small pairs are needed. Thus all cases are cyclic by 2a−1 including alignment.

## Induction when 0<a<H

The initial cap cannot increase. A height H at time two can only be in the far column: tracing a maximum through an absolute difference requires both parents in {0,H}, one of each; repeating shows its entire three-entry top cone is in {0,H}, with the endpoints different (depth-two Pascal). Any earlier cone ending at another column hits the fixed a∉{0,H}, or has zero boundary continuation through that a. Therefore unless (b,c,d) is one of
```
(0,0,H), (0,H,H), (H,0,0), (H,H,0),
```
after two ticks the strip is capped by H−1. Induction pays those two ticks and gives μ≤2H−1.

For the four exceptional triples, put q=|H−2a| and v=|q−a|. The full states at time three, in the same order, are
```
(a,a,a,H−a)
(a,a,H−a,a)
(a,v,v,H−a)
(a,v,|H−a−q|,a).
```
If 2≤a≤H−2, every entry is ≤H−2, so induction gives the desired bound with a tick to spare. If a=1, all four states are ≤H−2 after one further tick: their triples after the fixed 1 are respectively (0,0,H−2), (0,H−2,H−2), (H−4,0,2), and (H−4,H−4,0). Induction again fits.

It remains to take a=H−1≥6, when the four time-three states are (a,a,a,1), (a,a,1,a), (a,1,1,1), and (a,1,a−2,a). They need at most 2a−2 additional ticks:
- The first maps to (a,0,0,a−1), already cyclic by the paired driver with s=0.
- The second maps to (a,0,a−1,a−1). Its drivers are (a−1,a−1) then (1,1). At the starts of small pairs the large pairs have left d unchanged while d≤a−1. If a is even, at most (a−2)/2 small pairs are needed. If a is odd, the remaining height is even and the very last small pair begins at d=2; its first tick sends d to 1, already in the cyclic phase, saving one tick. Including the initial alignment this is at most 2a−2 in both cases.
- The third is already cyclic in the u=1 trap.
- In the fourth the c driver starts (a−2,a−3), so the first pair sends d=a to a−5. It is in the u=1 paired regime and the rest takes at most 2(a−6) ticks.

Three ticks plus 2a−2 give 2H−1. The case a=0 is width three with an extra leading zero. Caps 4,5,6 are exact finite bases via the replay. All larger caps follow by induction.

Finally the [known sharp witness](https://github.com/eliottcassidy2000/math/commit/3ff03c1e86f90a8d17f57c87fcaad4829290fb81) (1,0,H,2) has at tick 2H−2 the state (1,0,1,2), and at tick 2H−1 the binary state (1,1,1,1). Before the binary entry it cannot be on a cycle, since binary states are forward invariant. The latter state has least period four, by the marked binary shift with first entry one. Its longest representative is 2H+2. The smaller caps have separate exact answers: 3, 6, 9 representative ticks at H=1,2,3 respectively. Nothing here establishes a zero boundary on actual primes.

## Exact base replay

```javascript
function census(H,r=4){
 const B=H+1,N=B**r,A=new Int32Array(N),D=new Uint32Array(N),P=new Uint16Array(N);
 for(let i=0;i<N;i++){let tmp=i,j=0,last=0;for(let k=0,m=1;k<r;k++,m*=B){const v=tmp%B;tmp=(tmp-v)/B;j+=m*Math.abs(v-last);last=v;}A[i]=j;}
 let M=0,maxMu=0,args=[],byA=Array(B).fill(0);
 for(let i=0;i<N;i++){
  if(!P[i]){let j=i,t=1;const S=[];while(!P[j]&&!D[j]){D[j]=t++;S.push(j);j=A[j];}
   let p,mu;if(P[j]){p=P[j];mu=D[j];}
   else {p=S.length+1-D[j];for(let k=0;k<p;k++){const v=S.pop();P[v]=p;D[v]=0;}mu=0;}
   while(S.length){let v=S.pop();P[v]=p;D[v]=++mu;}
  }
  maxMu=Math.max(maxMu,D[i]);let v=D[i]+P[i]-1;byA[i%B]=Math.max(byA[i%B],v);
  if(v>M){M=v;args=[];}if(v===M&&args.length<20)args.push(Array.from({length:r},(_,k)=>Math.floor(i/(B**k))%B));
 }
 return {H,r,M,maxMu,args,byA};
}

for(let H=1;H<=20;H++){
 const o=census(H);
 if(o.M!==(H<4?3*H:2*H+2)||H>=4&&o.maxMu!==2*H-1)
   throw Error(JSON.stringify(o));
}
```
