# Bounded skipped-label aliases in the Gilbreath ledger

The [unrestricted skipped-prime construction](https://github.com/eliottcassidy2000/math/blob/48003eac53d23558faa036ae466bfccad1f8fa37/research/gilbreath-prime-terminal-aliases-all-dyadic-precision-mixed-ledger.md) has aliases for 6,493 true wall steps through 139,999. Keep the prefix through p, whose next prime is q, and require q≤x≤p+K and x≡q mod 4. Count an endpoint only if such an x changes the apex while preserving the mod-4 triangle and comparison ledger.

At these steps the final true gate is |2−1|. All earlier gates on the moving diagonal have same-parity inputs, so changing their subtraction signs cannot alter the mod-4 triangle or the mixed-parity ledger. For odd x with the required residue, initial half-gaps form a step-two progression. Each earlier half-gap fold z↦|z−a| sends a whole step-two progression to another: the maximum is achieved at an endpoint, and the minimum is the distance to the nearest allowed point. The two reflected sections start at the same distance or one continues the other, so there are no holes. This adapts [the archived bounded fold](https://github.com/eliottcassidy2000/math/blob/41127e2f7ad39a85c018a5267cc8f0ae619d5c44/research/gilbreath_bounded_last_gap_residue_intervals_and_cramer_scale_scan_20261214.md). Once both bounds coincide the alternatives have merged with the true diagonal. At the last gate, the even input is 2 mod 4 and therefore always preserves the odd-smaller mark; it produces a wrong apex iff its half-value is at least 3.

| Cap K | Endpoints admitting any integer alias | Last true endpoint q |
|---:|---:|---:|
| 16 | 7 | 29 |
| 32 | 11 | 113 |
| 64 | 20 | 197 |
| 128 | 51 | 673 |
| 256 | 108 | 1,571 |

Only 19 of the 20 endpoints at cap 64 have a prime alias. The smallest replacement gap with a prime alias is 10, from replacing (2,3,5) with (2,3,13), whose apex is 9 instead of 1. At every scanned endpoint above 1,571, no replacement gap at most 256 works, even with an odd composite last label. This is a finite statement about aliases, not a bound on the actual leading wall.

```js
const integerReplay = () => {

const lim=140000, bits=new Uint8Array(lim+1).fill(1);bits[0]=bits[1]=0;
for(let p=2;p*p<=lim;p++)if(bits[p])for(let j=p*p;j<=lim;j+=p)bits[j]=0;
const P=[];for(let i=2;i<=lim;i++)if(bits[i])P.push(i);
const K=[16,32,64,128,256], last=K.map(()=>null), counts=K.map(()=>0);
let d=new Int32Array(P.length),buf=d.slice(),eligible=0;
d[0]=2; for(let n=1;n<P.length;n++){
 let v=P[n],before;buf[0]=v;
 for(let j=0;j<n;j++){before=v;v=Math.abs(v-d[j]);buf[j+1]=v;}
 if(n>=2&&d[n-1]===1&&before===2){
  eligible++;
  const p=P[n-1],g=(P[n]-p)/2;
  for(let k=0;k<K.length;k++){let l=g,u=K[k]/2;if(u<l)continue;u-=((u-l)&1);
   for(let j=1;j<n-1&&l<u;j++){const a=d[j]/2;const U=Math.max(Math.abs(l-a),Math.abs(u-a));l=l<=a&&a<=u?((l-a)&1):Math.min(Math.abs(l-a),Math.abs(u-a));u=U;}
   if(l<u&&u>=3){last[k]=[p,P[n],u,n];counts[k]++;}
  }
 }
 [d,buf]=[buf,d];
}
return {eligible,K,last,counts};
};
const primeReplay = () => {

const lim=140300, bits=new Uint8Array(lim+1).fill(1);bits[0]=bits[1]=0;
for(let p=2;p*p<=lim;p++)if(bits[p])for(let j=p*p;j<=lim;j+=p)bits[j]=0;
const P=[];for(let i=2;i<=lim;i++)if(bits[i])P.push(i);
const next=[[],[]];for(let i=1;i<P.length;i++)next[(P[i]>>1)&1].push(i);
const floors=[3,100,1000,10000,100000,130000], bests=floors.map(_=>null), counts=floors.map(_=>[0,0,0,0]); let d=new Int32Array(P.length),buf=d.slice(), best=null,all=[],eligible=0;
d[0]=2;
for(let n=1;P[n]<=139999;n++){
 let v=P[n],before;buf[0]=v;
 for(let j=0;j<n;j++){before=v;v=Math.abs(v-d[j]);buf[j+1]=v;}
 if(n>=2&&d[n-1]===1&&before===2){
  eligible++;
  const x=P[n],p=P[n-1], key=(x>>1)&1;
  for(let a=n+1;a<P.length&&P[a]-p<=64;a++){
   const y=P[a];if(((y>>1)&1)!==key)continue;
   let z=y;for(let j=0;j<n;j++)z=Math.abs(z-d[j]);
   if(z<=1)continue; // mod 4 before the last gate forces its even parent to be 2 mod 4.
   const ans=[y-p,x-p,y-x,p,x,y,z,n,a-n];
   for(let j=0;j<floors.length;j++)if(p>=floors[j]){ if(bests[j]===null||ans[0]<bests[j][0])bests[j]=ans; for (const [k,b] of [12,16,32,64].entries())if(ans[0]<=b)counts[j][k]++;}
   break;
  }
 }
 [d,buf]=[buf,d];
}
return {eligible,floors,bests,counts};
};
console.log(integerReplay(), primeReplay());
```
