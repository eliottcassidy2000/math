# A sharp terminal aperture on the irregular 24-site append bank

**FINITE-EXACT.** Combine the [irregular depth-118 bank](https://github.com/eliottcassidy2000/abstract-structures/blob/c7f44c414ef75b169faa985a642c4f5509413d7c/abstract-concepts/gilbreath-depth118-irregular-launch-exact-small-window-frontier.md) with the [complete integer terminal aperture](https://github.com/eliottcassidy2000/math/blob/2a451eda591b409db59abef83396b9379a20c7db/research/erdos-gilbreath-depth118-parity-alias-terminal-first-input.md). Start with four or six marks by +144 and ask for an additional marked half-gap x∈[1,72]. Require terminal half-height ≤1 after that final mark. The last mark may initially lie beyond +144; track its offset separately.

| First marks | Placements | Placements with a small terminal hit | (placement, final gap) hits | Hits still admissible after the extra mark | Smallest admissible final gap | Earliest admissible final offset |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 10,626 | 13 | 94 | 28 | 6 | +114 |
| 6 | 134,596 | 2 | 12 | 3 | 58 | +230 |

If **all** appended marks must lie by +144, there are precisely three admissible four-plus-one placements: (6,56,60,90) followed by +114 or +116, and (14,102,110,114) followed by +144. There is no admissible six-plus-one placement. The earliest-offset four-plus-one has terminal half-height zero. The smallest-gap six-plus-one uses (6,72,74,90,102,114), then x=58 yielding +230 and terminal height one.

The unconstrained integer minima are x=5 and x=32. The first is removed by mod 3. In the six-mark case x=32 is removed by **all three of 3,5,7**. Other integer successes on that same placement get removed by different primes (including 17,29,31,11). Thus the integer aperture is not an admissibility test, and ranking placements by the first unfiltered terminal hit can reverse their ranking after the extra modular check. The retained giant and maximum-fragmentation obstruction concern a different requirement: a *single* admissible terminal input can exist even without that stronger local pattern.

## Replay

Use the original bank for the first h placements. Build each right diagonal once along the prefix tree. A fold maps an interval of consecutive integer inputs to an interval; propagating [1,72] exactly allows skipping all but 15 boards. Check the individual positive inputs only for those survivors, then test admissibility of the complete tape by every prime up to its length. Later primes cannot see all residue classes. None of this verifies any simultaneous prime translation or rules out intervening primes.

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
for(const [h,wanted] of [[4,[10626,13,94,28,5,6,114,3]],[6,[134596,2,12,3,32,58,230,0]]]){
 let count=0,good=0,extra=0,pass=0,minX=Infinity,minPass=Infinity,first=Infinity,inside=0;
 function rec(i,B,v){
  if(B.length===h){
   count++;
   if(im(v,72)>1n)return;
   if(blocked(B).length)throw Error("source board");
   good++;
   for(let x=1;x<=72;x++){
    let y=BigInt(x);for(let b of v)y=ab(y-b);if(y>1n)continue;
    extra++;minX=Math.min(minX,x);const endpoint=B.at(-1)+2*x;
    if(blocked([...B,endpoint]).length)continue;
    pass++;minPass=Math.min(minPass,x);first=Math.min(first,endpoint);inside+=endpoint<=144;
   }return;
  }
  for(let j=i;j<=sites.length-(h-B.length);j++){
   const a=sites[j];rec(j+1,[...B,a],adv(v,BigInt(a-(B.at(-1)??0))/2n));
  }
 }
 rec(0,[],base);
 if(JSON.stringify([count,good,extra,pass,minX,minPass,first,inside])!==JSON.stringify(wanted))throw Error("frontier "+h);
}
```
