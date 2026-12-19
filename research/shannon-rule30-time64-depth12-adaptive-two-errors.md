# Sharp two-error adaptive budget at depth 12 in the time-64 Rule 30 fiber

For genuine-versus-rival discrimination within the named full time-64 fiber, fix inverse depth 12 and allow at most two wrong earlier left-collar answers, no rereads. **Eight adaptive physical reads are necessary and sufficient.** The [fixed budget is nine](https://github.com/eliottcassidy2000/math/blob/2db33f6c4ad3d57a28500db058c84e73402363a7/research/rule30-time64-full-fiber-fault-tolerant-collar-banks.md), while the [one-wrong adaptive budget is five](https://github.com/eliottcassidy2000/math/blob/948c3f3f10bcb3927225731928e199ef47be083e/research/rule30-time64-depth12-adaptive-one-wrong.md).

## Prefix lower bound for any number of wrong reads

Normalize all bits by their genuine values. Suppose a policy corrects e wrong replies in q reads, with e≥1. On the all-zero spine, the first q−e queries must hit each rival's disagreement set at least e+1 times. Indeed the spine must eventually hit each rival e+1 times (otherwise that rival could fake every reply). At the (e+1)th hit for a fixed rival, consider a 1 reply. The rival has spent all e lies on its earlier hits and gives this 1 honestly; the genuine row instead spends its first lie. They now require at least e more reads: on up to e−1 future reads the genuine row can mimic the truthful rival throughout. Thus the (e+1)th hit lies no later than q−e. In particular
```
adaptive e-wrong budget ≥ e + fixed distance-(e+1) budget.
```
The fixed distance-three budget at depth 12 is six by Paley's exact multicover. Hence correcting two lies needs at least eight reads. The same inequality gives a lower bound of nine at depth 11; the present certificate does not settle that depth.

## Upper certificate

The literal decision tree below was found by tracking the number of mismatches still allowed for the genuine row and each rival. A leaf accepts exactly when there have been at most two normalized 1 reports. The replay tests every surviving row, including the genuine one, with every set of zero, one or two errors in the eight read positions. It checks that no queried physical cell is repeated. The preceding compact inverse census is unchanged.

```js
const {C,witnesses,allMatch}=(()=>{
const N=64,K=16,I=65, n=131, genuine=[new Uint8Array(n)];genuine[0][I]=1;
function step(a){const b=new Uint8Array(n);for(let i=1;i<n-1;i++)b[i]=a[i-1]^(a[i]|a[i+1]);return b;}
for(let t=0;t<N;t++)genuine.push(step(genuine.at(-1)));
function back(x,r){const y=new Uint8Array(n);for(let j=I+r;j>=I-r;j--) {const v=x[j]^(y[j]|y[j+1]);if(j===I-r){if(v)return null;}else y[j-1]=v;}if(y[I-r])return null;return y;}
const C=Array(N+1).fill(0), witnesses=Array.from({length:N+1},()=>[]), allMatch=Array(N+1).fill(0);
for(let mask=0;mask<(1<<17);mask++){
 let x=genuine[N].slice(), marks=0n;for(let j=0;j<17;j++)if(mask>>j&1){x[I+32+j]^=1;x[I-32-j]^=1;}C[0]++;
 for(let k=1;k<=N;k++){x=back(x,N-k+1);if(!x)break;C[k]++;
  for(let j=0;j<K;j++){const i=I-N+k+j;if(x[i]!==genuine[N-k][i])marks|=1n<<BigInt((k-1)*K+j);}
  if(!marks)allMatch[k]++;
  if(mask&&k>=5)witnesses[k].push({mask,marks});
 }
}
return {C,witnesses,allMatch};
})();

const T=[177,[123,[134,[142,[169,[127,true,[141,true,[154,true,true]]],[183,[62,true,[78,true,true]],[62,[178,true,true],true]]],[156,[126,[62,true,[78,true,true]],[170,true,true]],[170,[126,true,true],true]]],[164,[142,[79,true,[94,true,true]],[156,true,true]],[150,[142,[62,true,true],true],true]]],[134,[164,[142,[95,[62,true,[75,true,true]],[124,[62,true,true],true]],[156,[62,[75,true,true],true],true]],[93,[95,[111,true,true],true],true]],[164,[135,[153,[75,true,true],true],true],true]]],[123,[164,[178,[183,[180,[111,true,[126,true,true]],[154,[126,true,true],true]],[169,[180,true,true],true]],[134,[180,[169,[181,true,true],true],true],true]],[134,[178,[180,[142,[111,true,true],true],true],true],true]],[134,[164,[178,[180,[62,[75,true,true],true],true],true],true],true]]];
const rows=[0n,...witnesses[12].map(w=>w.marks)];
if(rows.length!==30)throw Error("row count");
let checked=0;
for(const truth of rows) {
  const faults=[0];
  for(let i=0;i<8;i++){faults.push(1<<i);for(let j=i+1;j<8;j++)faults.push((1<<i)|(1<<j));}
  for(const f of faults){
    let node=T,h=0,reads=0,used=0n;
    while(node!==true){
      const [i,z,o]=node,b=1n<<BigInt(i);
      if(reads>=8||used&b)throw Error("read schedule");
      used|=b;
      const bit=Number(!!(truth&b))^((f>>reads)&1);
      h+=bit; reads++; node=bit?o:z;
    }
    if((h<=2)!==(truth===0n))throw Error("wrong verdict");
    checked++;
  }
}
if(checked!==30*37)throw Error("coverage");
```

This counts exact reads of earlier rim cells in one finite ambient fiber. It does not decide the Rule 30 stationary center.
