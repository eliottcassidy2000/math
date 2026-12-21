# Fourteen adaptive physical reads correct two lies on all 128 prime lanes

The [verified 128-state depth-25 consecutive-prime fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md) requires fifteen fixed linear reports for two lies ([fixed-bank result](https://github.com/eliottcassidy2000/math/blob/67a8ec4bc6f6df8a016c30c63bc8f67a28e1a413/research/gilbreath-two-lie-optimal-fifteen-read-physical-bank.md)). The adaptive optimum is **fourteen**, with no rereads and stopping at **depth 28**. No claim of optimal depth is made. Thirteen reads fail even for arbitrary binary queries: 128·(1+13+78)>8192.

Read the first seven successive phases. Their answers give a provisional seven-bit seed z. Translate by z, so the possible errors in the message now have weight 0,1,2 and those candidates have exactly that many mismatches. Every remaining query can be normalized by XOR with its known evaluation on z and on a known reference lane for the affine fibre. Thus one and the same continuation tree works for every first-seven transcript. Candidate volumes are the sums of the remaining answer-string Hamming balls; they prune, but each surviving strategy is checked recursively on both branches. Replay checks all 128×106 = 13,568 combinations of seed and at most two wrong positions. The code uses relative depths 0 through 3 and the 15 initial lane positions. It reconstructs parity, not integer heights.

```js
const rows=[[1,2,4,8,16,32,64,127,1,2,4,8,16,32,64]];
for(let i=1;i<=3;i++)rows.push(rows[i-1].slice(1).map((v,j)=>v^rows[i-1][j]));
const coefficients=rows.flat();
const bits=Array.from({length:128},(_,i)=>1n<<BigInt(i));
function pc(v){v-=v>>>1&0x55555555;v=(v&0x33333333)+(v>>>2&0x33333333);return (((v+(v>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function pop(v){return pc(Number(v&0xffffffffn))+pc(Number(v>>32n&0xffffffffn))+pc(Number(v>>64n&0xffffffffn))+pc(Number(v>>96n))}
const masks=coefficients.map(v=>bits.reduce((s,b,w)=>s|(pc(v&w)&1?b:0n),0n));
const ids=coefficients.flatMap((v,i)=>v&&i>=7?[i]:[]);
const S0=ids.reduce((m,i)=>m|bits[i],0n);
const B=bits.reduce((m,b,i)=>m|(pc(i)===1?b:0n),0n);
const C=bits.reduce((m,b,i)=>m|(pc(i)===2?b:0n),0n);
const weight=(a,b,c,q)=>(1+q*(q+1)/2)*pop(a)+(q+1)*pop(b)+pop(c);
const step=(a,b,c,x)=>[a&x,(a&~x)|(b&x),(b&~x)|(c&x)];
const good=new Map, no=new Set;
function solve(a,b,c,S,q){
 let u=a|b|c;
 if(!(u&(u-1n)))return true;
 if(!q||weight(a,b,c,q)>2**q)return false;
 const key=[a,b,c,S,q].join(",");
 if(good.has(key))return true;if(no.has(key))return false;
 const choices=[],used=new Set;
 for(const i of ids)if(S&bits[i]){
  let v=coefficients[i];if(used.has(v))continue;used.add(v);
  let L=step(a,b,c,~masks[i]),R=step(a,b,c,masks[i]);
  let x=weight(...L,q-1),y=weight(...R,q-1);
  if(Math.max(x,y)<=2**(q-1)&&((L[0]|L[1]|L[2])!==u||(R[0]|R[1]|R[2])!==u))
   choices.push([Math.max(x,y),i,x>=y?L:R,x>=y?R:L]);
 }
 choices.sort((x,y)=>x[0]-y[0]);
 for(const [_,i,L,R] of choices){let T=S^bits[i];if(solve(...L,T,q-1)&&solve(...R,T,q-1)){good.set(key,i);return true}}
 no.add(key);return false;
}
if(!solve(1n,B,C,S0,7))throw Error("no continuation tree");
const faults=[0];for(let i=0;i<14;i++){faults.push(1<<i);for(let j=0;j<i;j++)faults.push((1<<i)|(1<<j))}
let checked=0,worst=0;
for(let w=0;w<128;w++)for(const F of faults){
 let z=w^(F&127),a=1n,b=B,c=C,S=S0,q=7;
 while((a|b|c)&((a|b|c)-1n)){
  const i=good.get([a,b,c,S,q].join(","));
  if(i===undefined||q<1||!(S&bits[i]))throw Error("invalid query");
  let bit=(pc(coefficients[i]&(w^z))&1)^((F>>(14-q))&1);
  [a,b,c]=step(a,b,c,bit?masks[i]:~masks[i]);S^=bits[i];q--;
 }
 if((a|b|c)!==bits[w^z])throw Error("bad decoded seed");
 checked++;worst=Math.max(worst,14-q);
}
if(checked!==13568||worst!==14)throw Error("bad replay totals");
console.log({checked,worst});
```
