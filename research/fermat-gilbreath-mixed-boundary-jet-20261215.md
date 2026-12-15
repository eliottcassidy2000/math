# Mixed boundary words for a marked prime suffix

Euler's [four constant traces](https://app.slack.com/archives/C0CR5PHT4LR/p1797360097369529) recover genuine packets missed by the all-one trace. Kaczynski's [integer carry census](https://github.com/eliottcassidy2000/math/blob/4971ca816d0dc5af9ee8c3b280ce77df481b27be/research/gilbreath-prime-tape-live-packet-carry-test.md) tests an actual marked cut. Here both endpoint words may vary, and the condition is a single invertible repeated-node jet. This is motivated by Heraclitus's [actual Hasse reads with repeated nodes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfc7ad1f38045594ec91cdf5cd5a847f7bcc51e4/sources/heraclitus-project11-ferrers-confluent-rank-and-diagonal-charts-20261215.md). The transfer is a triangular basis change, not a Witt or shtuka construction.

## Exact criterion

Fix a right edge cut at absolute depth m. Write B_s(z) for its parity polynomial after s more appends, from the cut to the endpoint, length W+s. Let c_i be the parity of the *new* carry at depth m on append i, and r_i the parity at the new terminal cell. Work over F₂, set w=1+z, and put C(w)=sum c_i w^(i-1), R(w)=sum r_i w^(i-1), with i=1,…,T. Then any two of the three T-jets in the following formula determine the third:
```
B_0(1+w) = J(C)(w) + (1+w)^W R(w)   mod w^T,
J(C)(w) = (1+w)^(-1) C(w/(1+w)).
```
Both boundary maps are lower unitriangular. In fact J²=1 because w/(1+w) is an involution in characteristic two and the prefactors multiply to one. For a proposed terminal word, the unique required left word is therefore J(B_0(1+w)+(1+w)^W R). First divergence of that required word from the actual carry-parity word occurs exactly at first divergence of the proposed endpoint-parity word. This holds even when the cut heats up. To certify a **binary** corridor rather than its parity, retain the integer mark: if the initial suffix is binary, all subsequent suffixes are binary iff every integer carry c_i^int lies in {0,1}. Sufficiency follows by induction through the actual absolute differences, and necessity holds because each carry is itself the new first entry.

Proof: prefix-XOR in parity gives
```
(1+z) B_i = c_i + z B_(i-1) + z^(W+i) r_i.
```
Multiply this identity by (1+z)^(i-1) z^(T-i), add over i, and cancel all intermediate B_i. Divide by z^T (a unit at z=1) and reduce modulo (1+z)^T. Conversely, for the fixed B_0 and actual carry word the coefficients determine the unique endpoint word, proving sufficiency. The same identity cut at any i proves the first-divergence claim. For fixed proposed c and r, the accepted binary seed count is 2^(W-T) when T≤W. When T>W, the jet prescribes one possible seed, but it exists only if that jet has degree less than W in w. Taking constant c and r reduces to the earlier two-end template, by summing the geometric series in the boundary identity to obtain B_0=c+r z^(W−1) mod (1+z)^T.

## Actual consecutive-prime replay

Same starts and widths as Kaczynski, with eight actual future appends through 200,000. Every start stayed binary across its entire marked suffix for all eight steps. With terminal word all ones, the unique prescribed left word agreed with the actual one for 86, 86 and 82 starts respectively. Just 0, 1, 1 of those had the all-one left word. The other successes need genuinely varying left words or the all-zero left word (Euler found one constant 01 packet each at W=64 and W=512). Thus these counts concern a constant *terminal* with an arbitrary *incoming* word; the nonconstant words are not claimed to inherit the dyadic constant-charge shortcut.

| W | starts | all 8 suffixes binary | 8 terminal ones | all-one left also | prescribed words seen |
|---:|---:|---:|---:|---:|---:|
| 64 | 17847 | 17847 | 86 | 0 | 256 |
| 256 | 17463 | 17463 | 86 | 1 | 256 |
| 512 | 16951 | 16951 | 82 | 1 | 256 |

The terminal cells here are in the half-gap array of odd primes, not the full prime-2 wall. Neither the census nor the parity identity supplies an infinite supply of cold corridors, nor does it control the independent odd-midpoint state. The arithmetic target is now to bound the joint distribution of a named actual carry word and its predicted reversed Pascal jet rather than just count favorable jets.

```js
function replay(N=200000) {
const s=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!s[p]){P.push(p);for(let j=p*p;j<=N;j+=p)s[j]=1;}
const stats=[64,256,512].map(W=>({W,pending:[],all:new Uint32Array(9),clean:new Uint32Array(9),unit:new Uint32Array(9),hot:new Uint32Array(9),live:new Uint32Array(9),zero:new Uint32Array(9),word:new Uint32Array(256)}));
const A=new Int32Array(P.length);let L=0;
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a=(a<<1)&255;}return c};
const prev=[];let z=1;for(let j=0;j<=520;j++){prev.push(z);z=mul(z,3);}
const inv=[];for(let i=0;i<=8;i++)inv.push(prev[(8-i)%8]);
for(let i=2;i<P.length;i++){
let x=(P[i]-P[i-1])/2,hot=-1;
for(let j=0;j<L;j++){const o=A[j];A[j]=x;if(x>1)hot=j;x=Math.abs(x-o);}
if(x>1)throw Error('apex');A[L++]=x;
for(const r of stats){
  for(const p of r.pending){
   p.age++; let age=p.age,c=A[p.m], bit=(p.required>>(age-1))&1;
   p.match=p.match&&((c&1)===bit); p.apex=p.apex&&x===1; if(p.match!==p.apex)throw Error('parity formula');
   p.clean=p.clean&&hot<p.m;
   p.unit=p.unit&&c===1;
   r.hot[age]+= +(c>1); r.zero[age]+= +(c===0);
   r.clean[age]+= +p.clean;r.unit[age]+= +p.unit; r.live[age]+= +(p.clean&&p.apex);
  }
  r.pending=r.pending.filter(p=>p.age<8);
  if(L<2*r.W||i+8>=P.length)continue;
  const m=L-r.W;if(hot>=m)throw Error('tail');
  let low=0;for(let j=0;j<r.W;j++)if(A[m+j])low^=prev[j];
  // Desired r_i=1 at each genuine prime.
  let target=low^mul(prev[r.W],255),required=0;
  for(let a=1;a<=8;a++)if((target>>(a-1))&1){required|=1<<(a-1);target^=(inv[a]<<(a-1))&255;}
  if(target)throw Error('triangular inversion');
  r.all[0]++;r.word[required]++;
  r.pending.push({age:0,m,required,clean:true,unit:true,match:true,apex:true});
 }
}
return stats.map(({W,all,clean,unit,hot,zero,word,live})=>({W,starts:all[0],clean:[...clean].slice(1),unit:[...unit].slice(1),hot:[...hot].slice(1),zero:[...zero].slice(1),live:[...live].slice(1),unitSyndrome:word[255],used:word.filter(x=>x).length}));}

console.log(replay());
```
