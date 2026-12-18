# The depth-118 terminal cooling breaks at the very next mark

**FINITE-EXACT** for the synthetic irregular 24-site append bank, not a consecutive-prime realization or a statement about the leading prime 2. In the [one-append census](https://github.com/eliottcassidy2000/math/blob/d7b5c9f5cba0d1ab0e8177150355dab9c02aca51/research/erdos-gilbreath-irregular-short-append-terminal-aperture-and-prime-wheel.md), three admissible five-mark placements cooled to terminal half-height at most one by offset +144. The question here is whether a second append within +144 preserves that integer read.

Across all 134,596 six-mark subsets there are seven ways to append after a cooled five-mark prefix. **All seven lose cooling**, to terminal half-heights between 62,467,048 and 62,467,143. The third cooled prefix (ending at +144) has no later site in the bank. No six-mark subset ends cool at all. Across all 735,471 eight-mark subsets, neither the seven-mark prefix nor the eight-mark terminal is cool. The cooling-loss and absence results were screened even before requiring a prime wheel for the full layout, so restricting to admissible layouts cannot restore a persistent example within the bank.

| First four marks | Fifth, sixth | After fifth | After sixth | First seventh half-gap restoring cooling | First such half-gap passing the full wheel |
|---|---|---:|---:|---:|---:|
| 6, 56, 60, 90 | 114, 116 | 0 | 62467136 | 184047089 | 184047417 |
| 6, 56, 60, 90 | 114, 132 | 0 | 62467142 | 184046563 | 184046565 |
| 6, 56, 60, 90 | 114, 134 | 0 | 62467143 | 184046473 | 184046474 |
| 6, 56, 60, 90 | 114, 144 | 0 | 62467142 | 184046569 | 184046571 |
| 6, 56, 60, 90 | 116, 132 | 1 | 62467048 | 184050479 | 184050481 |
| 6, 56, 60, 90 | 116, 134 | 1 | 62467049 | 184050391 | 184050395 |
| 6, 56, 60, 90 | 116, 144 | 1 | 62467048 | 184050483 | 184050486 |

In particular no continuation of any of these seven cooled-and-broken cases can recover with a seventh half-gap below 184,046,473, and the first admissible recovery across them is 184,046,474. The gap test is exact: an interval of consecutive integers maps to an interval under x↦|x−a|, so propagating [1,X] makes the event “some x≤X works” monotone. Doubling and binary search certify the unconstrained first hit without checking 184 million gaps. Then test individual subsequent values and the wheel, stopping at the first joint hit. The important distinction from parity-probe and erasure budgets is that **a verified cooled integer endpoint is not a forward-invariant state**. Any induction using it must retain the continuation aperture or a separate witness; the terminal scalar is insufficient.

```js
const w="010000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010", F=[108,107,89,88,68,67,51,49,48,47,44,43,41,2];
let H=(1n<<118n)+1n,E=0n,x=0n,old=[2n*H,x];
for(let i=0;i<w.length;i++){
 const p=117-i,z=1n<<BigInt(p); H+=BigInt(w[i]==="1"?1:-1)*(z+E);
 if(H<=0n)throw Error("tape");
 x-=2n*H;old.push(x);if(F.includes(p))E+=z;
}
old.reverse();
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
function admiss(s,D,h){
 const a=old.concat(Array.from({length:h},(_,i)=>old.at(-1)+BigInt(s+i*D)));
 for(let p=2;p<=a.length;p++)if(prime(p)){
   const P=BigInt(p);
   if(new Set(a.map(i=>(i%P+P)%P)).size===p)return false;
 }
 return true;
}
const ab=x=>x<0n?-x:x, min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function adv(v,g){const a=[g];for(let i=0;i<v.length;i++)a.push(ab(a[i]-v[i]));return a;}
let base=[];for(let i=1;i<old.length;i++)base=adv(base,(old[i]-old[i-1])/2n);
function use(s,D,h){let b=base;for(let i=0;i<h;i++)b=adv(b,BigInt(i?D:s)/2n);return b;}

const limits=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22]];
const sites=Array.from({length:144},(_,i)=>i+1).filter(j=>limits.every(([p,m])=>(Number(old.at(-1)%BigInt(p))+j)%p!==m));
if(sites.length!==24)throw Error("bank");
function im(v,X){
 let l=1n,u=BigInt(X);
 for(let b of v){
  if(u<b){[l,u]=[b-u,b-l];}
  else if(l>b){l-=b;u-=b;}
  else{u=max(u-b,b-l);l=0n;}
 }
 return l;
}
function blocked(B){
 const S=old.concat(B.map(i=>old.at(-1)+BigInt(i))), bad=[];
 for(let p=2;p<=S.length;p++)if(prime(p)){
  const q=BigInt(p);
  if(new Set(S.map(i=>(i%q+q)%q)).size===p)bad.push(p);
 }
 return bad;
}

function scan(h){
 const tot=[0,0,0,0],sample=[null,null,null,null];let cc=0;
 function rec(i,B,v,prev){
  if(B.length===h+2){
   cc++;
   let x=2*Number(prev<=1n)+Number(v.at(-1)<=1n);
   tot[x]++;
   if(!sample[x] || B.at(-1)<sample[x][0].at(-1))sample[x]=[B,String(prev),String(v.at(-1)),blocked(B)];
   return;
  }
  for(let j=i;j<=sites.length-(h+2-B.length);j++){
   const a=sites[j];rec(j+1,[...B,a],adv(v,BigInt(a-(B.at(-1)??0))/2n),v.at(-1));
  }
 }
 rec(0,[],base);
 return {h,tot,sample,cc,sites};
}
const runs=[scan(4),scan(6)];
if(String(runs[0].tot)!=='134589,0,7,0'||String(runs[1].tot)!=='735471,0,0,0')throw Error('census');


const ans=[];
function I(v,X){let l=1n,u=X;for(const b of v){if(u<b)[l,u]=[b-u,b-l];else if(l>b){l-=b;u-=b;}else{u=max(u-b,b-l);l=0n;}}return l;}
function minimum(v){let hi=1n,lo=0n;while(I(v,hi)>1n)hi*=2n;while(hi-lo>1n){const n=(hi+lo)>>1n;if(I(v,n)<=1n)hi=n;else lo=n;}return hi;}
function rec(i,B,v,prev){
 if(B.length===6){if(prev>1n)return;const m=minimum(v);let x=m,hit=null;
 for(;x<m+2000n;x++){
  let y=x;for(const b of v)y=ab(y-b);if(y>1n)continue;
  const q=BigInt(B.at(-1))+2n*x;if(q>BigInt(Number.MAX_SAFE_INTEGER))throw Error('range');if(!blocked([...B,Number(q)]).length){hit=String(x);break;}
 }
 ans.push([B,String(prev),String(v.at(-1)),String(m),hit]);return;}
 for(let j=i;j<=sites.length-(6-B.length);j++){const a=sites[j];rec(j+1,[...B,a],adv(v,BigInt(a-(B.at(-1)??0))/2n),v.at(-1));}
}
rec(0,[],base,0n);
if(String(ans.map(r=>r[4]))!=='184047417,184046565,184046474,184046571,184050481,184050395,184050486')throw Error('recovery');

```
