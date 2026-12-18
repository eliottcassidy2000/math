# Three and four wrong adjacent comparisons: sharp widths 359 and 366

This continues the exact [two-lie width-342 scan](./erdos-gilbreath-two-lie-adjacent-reserve-sharp-342.md) and uses the [arbitrary-lie sign recurrence](./gilbreath-shifted-odd-reserve-multiple-wrong-comparisons.md). Keep the same 16 unknown phases and consider every eligible odd-prime index through 30,000,000. The sharp widths are:

| Wrong adjacent XORs allowed | Minimum width | Adjacent reads | Failure at the preceding width |
|---:|---:|---:|:---|
| 0 | 322 | 306 | prior exact scan |
| 1 | 331 | 315 | 26,312,717: 103 < 104 |
| 2 | 342 | 326 | 24,506,359: 103 < 104 |
| 3 | **359** | **343** | 24,506,359: 103 < 104 |
| 4 | **366** | **350** | 24,506,359: 103 < 104 |

At this last endpoint the reserves for widths 359 and 366 in their respective fault models are exactly 104, since extending a tape by one cell raises the guaranteed reserve by at most one (extend the worst old completion truthfully across the new edge). The table is about worst compatible phase completions of the parity tape, not about the remaining integer-height step.

## Fast scan and sharpness

Pack 32 adjacent entries into each machine word. To append one new parity coordinate, the new difference tape is the prefix XOR of the old tape, shifted by one, XOR the new initial bit. Shifts by 1,2,4,8,16 compute the inclusive prefix XOR in a word; carry its last bit into the next word. Six binary bit-planes count ones simultaneously in the 16 lanes. The uncorrupted minority reserve minus the error budget times the largest lane half-size suffices to screen out safe endpoints; it is valid because an error can affect only one lane and cannot reduce that lane's reserve by more than its uncorrupted minority.

Only the endpoints unresolved by this safe bound need the exact signed DP. For each lane retain its maximal signed sum for each ending sign and each at-most error count. An unchanged sign ignores the next comparison report's error allowance; a switch spends one. Maximal signed sum is enough because the unknown whole-lane complement makes both signs equally available. The lane losses then combine by a max-plus convolution on the shared error budget. Both the maximizers and the resulting worst global reserve are realizable by the corresponding comparison errors and free complements.

The replay increases a candidate width only at a witnessed failure. A successful earlier endpoint stays successful at a longer width, because restricting any compatible longer completion yields an allowed shorter one and cannot increase its number of odds. Endpoints excluded by the minimum-index convention cannot reappear after the width increases. Thus a single scan gives both the uniform upper bound and a witness at the predecessor. It scanned 1,857,858 odd primes, with 28,944 and 197,668 exact endpoint-width DP evaluations in the three- and four-lie cases. The gap budget at the terminal index uses the same through-30-million truncation as the preceding scan.

```js
function search(X=30000000,Kmax=4,Qmax=512){
 const c=new Uint8Array(X+1),p=[];
 for(let n=3;n<=X;n+=2)if(!c[n]){p.push(n);if(n*n<=X)for(let j=n*n;j<=X;j+=2*n)c[j]=1;}
 const w=Uint8Array.from(p,n=>(n>>1)&1);
 for(let t=1;t<w.length;t*=2)for(let i=t;i<w.length;i++)if(i&t)w[i]^=w[i^t];
 const Q=Array(Kmax+1).fill(322), witness=Array(Kmax+1).fill(null), exact=Array(Kmax+1).fill(0),row=new Int32Array(Math.ceil(Qmax/32));
 const s=new Int16Array(16),xp=new Int16Array(Kmax+1),xm=new Int16Array(Kmax+1),dp=new Int16Array(Kmax+1),gain=new Int16Array(Kmax+1);
 let cap=0;
 function reserve(q,k,need){
  let a=0,b=0,c=0,d=0,e=0,f=0;
  for(let i=0;i<q;i+=16){
   let y=(row[i>>5]>>>(i&31))&65535;
   if(q-i<16)y&=(1<<(q-i))-1;
   let z=a&y;a^=y;y=b&z;b^=z;z=c&y;c^=y;y=d&z;d^=z;z=e&y;e^=y;f^=z;
  }
  let raw=0,base=q>>4,extra=q&15;
  for(let j=0;j<16;j++){
   let len=base+(j<extra),cnt=(a>>j&1)+2*(b>>j&1)+4*(c>>j&1)+8*(d>>j&1)+16*(e>>j&1)+32*(f>>j&1);
   s[j]=len-2*cnt;raw+=Math.min(cnt,len-cnt);
  }
  if(raw-k*Math.floor(Math.ceil(q/16)/2)>=need)return null;
  exact[k]++;dp.fill(0);
  for(let j=0;j<16;j++){
   xp.fill(0);xm.fill(0);
   for(let r=j;r<q;r+=16){
    let x=1-2*(row[r>>5]>>>(r&31)&1);
    for(let k0=k;k0>=1;k0--){xp[k0]=Math.max(xp[k0],xm[k0-1])+x;xm[k0]=Math.max(xm[k0],xp[k0-1])-x;}
    xp[0]+=x;xm[0]-=x;
   }
   const u=Math.abs(s[j]);for(let l=1;l<=k;l++)gain[l]=(Math.max(xp[l],xm[l])-u)/2;
   for(let z=k;z>=1;z--)for(let l=1;l<=z;l++)dp[z]=Math.max(dp[z],dp[z-l]+gain[l]);
  }
  return raw-dp[k];
 }
 for(let m=0;m<p.length;m++){
  if(m)cap=Math.max(cap,(p[m]-p[m-1])/2);
  let s=w[m];
  for(let r=0;r<row.length;r++){let x=row[r];x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;row[r]=(x<<1)^-s;s^=x>>>31;}
  if(m<322)continue;
  let need=Math.max(cap,m+1<p.length?(p[m+1]-p[m])/2:0)-1;
  for(let k=1;k<=Kmax;k++){
   while(Q[k]<=m){let v=reserve(Q[k],k,need);
    if(v===null||v>=need)break;
    witness[k]=[p[m],Q[k],v,need];Q[k]++;
    if(Q[k]>Qmax)throw Error("Qmax");
   }
  }
 }
 return {num:p.length,Q,witness,exact};
}
const r=search();
if(JSON.stringify(r)!==JSON.stringify({
 num:1857858,Q:[322,331,342,359,366],
 witness:[null,[26312717,330,103,104],[24506359,341,103,104],
 [24506359,358,103,104],[24506359,365,103,104]],
 exact:[0,106,2880,28944,197668]
}))throw Error("sharp windows");
```

This is a finite prime-parity certificate. It does not assert analogous uniform windows for all primes or a proof of Gilbreath's leading one.
