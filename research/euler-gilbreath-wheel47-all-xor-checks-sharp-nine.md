# All single XOR checks have adaptive cost nine or impossibility on the true row-110 fixture

Use the exact [54-state wheel-47 query table](https://github.com/eliottcassidy2000/math/blob/a2edc014bec9ea65162e02e264cd3c6072f553cf/research/hadamard-gilbreath-wheel47-ternary-checksum-adaptive-no-rereads.md). An observation reads one of the eleven raw indicators once, or reads one chosen XOR of a subset of those indicators once. Any one reply may be wrong. The task accepts the actual tape and rejects every bad-row tape, with other correct-row tapes unconstrained.

Out of the 2^11 possible XORs, exactly 128 can solve the task. Every one of these has sharp nine adaptive attempts. In particular none can match the published ternary checksum's seven attempts in the same task. Complementing the checksum changes none of the counts. The statement is about XOR, not arbitrary one-bit nonlinear functions.

First discard all checks that fail to separate the actual tape from at least one of its opposite-label distance-two neighbors. Such a pair would have complete transcript words at Hamming distance two, with intersecting one-error balls; adaptive querying cannot separate the two. The code below verifies that this leaves 128 checks. On each of them run the two-mask minimax search, capped at eight. None succeeds. The rescue at nine holds for every one; the cap can be changed to nine to replay it.

```js
const S=[],Y=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)for(let l=0;l<2;l++){
  S.push([4,2,1][i]+8*[4,2,1][j]+64*[6,5,3][k]+512*[2,1][l]);
  Y.push(["ABC","BBB","BBD"][i][j]+"ABB"[k]+"AB"[l]);
}
const pop=n=>n?1+pop(n&(n-1)):0;
const full=(1n<<54n)-1n,A=Array.from({length:12},()=>[0n,0n]);
const idx=S.indexOf(1+8*4+64*3+512), act=1n<<BigInt(idx);
let g=0n;
S.forEach((s,j)=>{let k=1n<<BigInt(j);
  for(let i=0;i<11;i++)A[i][s>>i&1]|=k;
  if(Y[j]===Y[idx])g|=k;
});
const bad=full^g;
function ok(budget){
  const memo=new Map;
  function f(U,V,R,b){
    let X=U|V;
    if(!(X&act)||!(X&bad))return true;
    if(!b)return false;
    let key=(U<<70n)|(V<<16n)|BigInt(R*16+b);
    if(memo.has(key))return memo.get(key);
    for(let i=0;i<12;i++)if(R>>i&1)
      if(A[i].every(p=>f(U&p,(V&p)|(U&(full^p)),R^(1<<i),b-1))){
        memo.set(key,true);return true;
      }
    memo.set(key,false);return false;
  }
  return f(bad|act,0n,4095,budget);
}
let n=0;
for(let mask=0;mask<2048;mask++){
  const v=S.map(s=>pop(s&mask)&1);
  if(S.some((s,j)=>Y[j]!==Y[idx]&&pop(s^S[idx])===2&&v[j]===v[idx]))continue;
  A[11]=[0n,0n];v.forEach((a,j)=>A[11][a]|=1n<<BigInt(j));
  if(ok(8)||!ok(9))throw Error(mask);
  n++;
}
if(n!==128)throw Error(n);
```

This illustrates a precise marked XOR readout limit on one finite prime fixture, not a limitation of all binary encodings and not an infinite Gilbreath result.
