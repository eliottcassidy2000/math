# An adaptive binary-depth Gilbreath replay through 20 million

The [million-append replay](https://github.com/eliottcassidy2000/math/blob/dab47e90cc954a1063d5d5ec81d8c1da25dc5b56/research/gilbreath-prime2-million-append-complete-interval-replay.md) used one fixed binary depth; the [sparse-tail refinement](https://github.com/eliottcassidy2000/math/blob/f36aa713426b3fd53639728baeab338c3267ed2b/research/weil-gilbreath-million-append-two-deep-parity-bits.md) tightened the tail budget using exact shallow sums. Here the binary depth itself is tracked online. The replay uses all 1,270,605 appends from 3 through 19,999,999 and checks the *entire* entrance interval, not just the genuine next half-gap.

After the first 170 short edges, only **215** appends need any positive contribution from the already-binary suffix. The other **1,270,220** pass using its baseline radius 1 alone. The binary depth ends at 161, first attained on appending 17,051,981. The deepest parity entry needed in this adaptive consecutive-prefix budget is depth **161**, on the appends ending at primes **17,051,989** and **17,052,149**. Thus a fixed cutoff at depth 161 works for the whole replay as well: using further exact shallow sums cannot increase the needed radius. Adaptive checking charges an average of 133.19 entries per bulk append instead of 161, about 17.3% fewer. This is not an extension of the ordinary Gilbreath verification record or of the larger finite entrance-interval deductions.

## Online invariant

Track d, the smallest depth at which the *entire current finite row* is binary (an empty row counts as binary). Cache exact right-edge centers a_i only for i<d. For i≥d the value equals its parity. When a new half-gap x arrives, propagate the one new right edge by absolute differences. Below d one uses the cached old integers. Starting at d, use the old parity values and stop at the first binary new entry. All old entries at that depth were binary already, hence the whole enlarged row is binary there and deeper. If there is no binary entry, the next empty row is the first binary one. The binary cutoff can never move up toward depth zero, since the earlier finite triangle persists. This does not assume the cutoff stays bounded in an infinite triangle.

To check an append, write S for the sum of the old centers strictly above depth d. More explicitly S=Σ_(i<d) a_i, with depth zero the surface. The exact radius required from the binary part is

```
B = max(1, x−S, max_(i<d) [a_i−Σ_(i<j<d) a_j]).
```

Every binary fold is safe at radius ≥1, and each odd entry adds 1 to that radius in the reverse test. The algorithm stops reading binary entries when the baseline 1 plus their accumulated count reaches B. Only the prefix of the binary tail up to that read matters. The remaining deeper entries are not assumed zero.

The mod-2 right edge also updates online. If its old bits are b_j and the new gap bit is e, the new bit at depth j is e XOR the prefix b_0,…,b_(j−1). Carry one prefix parity between machine words. This avoids recomputing a Pascal submask transform of the recent gap tape.

## Exact replay

```js
function scan(L,K){
 const z=new Uint8Array((L>>>4)+1),hit=x=>z[x>>>4]&(1<<((x>>>1)&7));
 for(let p=3;p*p<=L;p+=2)if(!hit(p))for(let i=p*p;i<=L;i+=2*p)z[i>>>4]|=1<<((i>>>1)&7);
 const a=new Uint16Array(K+1),w=new Uint32Array(Math.ceil((K+1)/32)),debt=[];
 let p=3,n=0,d=0,total=0,deep=0,steps=0;
 const val=j=>j<d?a[j]:(w[j>>5]>>>(j&31))&1;
 for(let q=5;q<=L;q+=2)if(!hit(q)){
  const x=(q-p)/2;
  if(n<K){
   let R=1;for(let j=n-1;j>=0;j--){const y=val(j);if(y>R)throw Error("early hole");R+=y;}
   if(x>R)throw Error("early gap");
  }else{
   let B=1,S=0;for(let i=d-1;i>=0;i--){B=Math.max(B,a[i]-S);S+=a[i];}
   B=Math.max(B,x-S);
   let h=d;while(B>1&&h<=K)B-=val(h++);
   if(B>1)throw Error("uncertified");
   if(h>d)debt.push([p,q,d,h]);
   total+=h;deep=Math.max(deep,h);
  }
  let y=x,j=0;
  while(j<=n&&(j<d||y>1)){
   if(j>K)throw Error("binary cap");
   const old=j<n?val(j):0;
   a[j++]=y; y=Math.abs(y-old); steps++;
  }
  d=j;
  let prev=x&1;
  for(let k=0;k<w.length;k++){
   let u=w[k];u^=u<<1;u^=u<<2;u^=u<<4;u^=u<<8;u^=u<<16;
   w[k]=(u<<1)^(prev?-1:0);prev^=u>>>31;
  }
  p=q;n++;
 }
 return {n,p,d,total,deep,debt,steps};
}
const r=scan(20000000,170);
if(r.n!==1270605||r.p!==19999999||r.d!==161||r.total!==169206293||
 r.deep!==162||r.debt.length!==215||
 r.debt.filter(A=>A[3]===162).map(A=>A[1]).join()!=="17051989,17052149")
 throw Error(JSON.stringify(r));

```
