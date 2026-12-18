# Depth 118: same complete binary tape, different first successful integer append

**FINITE-EXACT** on four integer offset tapes; no simultaneous prime realization or conclusion on the leading prime-2 column. Compare the [step-30 and step-210 frontier](https://github.com/eliottcassidy2000/math/blob/463c483aee9eda43a2d326a24d29ae4df96f4ee6/research/weil-gilbreath-depth118-append-density-span-frontier.md) after making its new half-gap parities identical. A stronger read than the largest suffix deficit is the least possible *additional* half-gap x≥0 for which the final folded value is at most one. This separates the step sizes even when **every bit** of the full updated triangle agrees.

| Marks added first | Step | First shift | Least additional half-gap producing terminal 0 or 1 |
|---|---:|---:|---:|
| 4 | 30 | 26 | 1,281,304 |
| 4 | 210 | 54 | 1,454 |
| 6 | 30 | 306 | 117,111,920 |
| 6 | 210 | 210 | 13,023,555,494 |

The two step-30 shifts are the established first admissible shifts. For each step-210 row use the first positive admissible shift in the same class mod 4 as its step-30 comparator. For fixed h the appended suffix starts with half-gap shift/2, followed by h−1 copies of step/2; those parities agree entry by entry, and all old gaps are the same. Since |a−b|≡a+b mod 2, the agreement covers the entire triangle and continues after any common x. In the **four-mark pair**, at x=1454 only step 210 succeeds; in the **six-mark pair**, at x=117111920 only step 30 succeeds. Thus neither step wins unconditionally even on these parity-aligned frontier selections. No primality or admissibility constraint is imposed on this final comparison input x.

The common old right diagonal is computed once. A new half-gap g starts the new diagonal, and the next entries are |g−b_0|, then ||g−b_0|−b_1|, and so on. In particular the first integer difference is already at the rightmost half-gap, 15 versus 105. After passing the old giant gap G, at row h, the value is G−x_0−(h−1)|x_0−d|, where x_0 is the first new half-gap and d the repeated half-gap. This is the [retained-giant-driver identity](https://github.com/eliottcassidy2000/abstract-structures/blob/5e16f4724a8d3ba727fb048b377c9ee3fbeddac2/abstract-concepts/gilbreath-short-append-old-gap-retained-driver-obstruction.md) with the first-column pattern (x_0, |x_0−d|, …, |x_0−d|). It gives row-h losses (19,261) at four marks and (843,105) at six. The reversal of the rank of these losses does not alone prove the final comparison: it is necessary to keep the rest of the integer diagonal.

## Exact inverse certificate

For cap X, first propagate the integer interval [0,X] forward through all folds. Its image under a fold is an integer interval because the map takes steps of absolute size one. Intersect every later inverse step with its corresponding forward image. The preimage of [a,c] under a fold with driver b is [b−c,b−a] ∪ [b+a,b+c], exactly on the integer lattice. This computes the terminal aperture while never branching into input heights inaccessible from [0,X]. For each displayed minimum m, cap m−1 leaves nothing and cap m leaves exactly {m}; at either cap **at most one** interval is active in any inverse step. This is the marked forward-backward cut, not an exhaustive scan to 13 billion.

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
function inv(v,X){
 let forward=[[0n,X]];
 for(let b of v){let [l,u]=forward.at(-1);forward.push([b>=l&&b<=u?0n:min(ab(l-b),ab(u-b)),max(ab(l-b),ab(u-b))]);}
 let R=[[0n,1n]],w=1;
 for(let i=v.length-1;i>=0&&R.length;i--){let [l,u]=forward[i],b=v[i];let S=[];
  for(let [a,c] of R)for(let [p,q] of [[b-c,b-a],[b+a,b+c]]){p=max(p,l);q=min(q,u);if(p<=q)S.push([p,q]);}
  S.sort((x,y)=>x[0]<y[0]?-1:x[0]>y[0]?1:0); R=[];
  for(let [p,q] of S){if(R.length&&R.at(-1)[1]+1n>=p)R.at(-1)[1]=max(R.at(-1)[1],q);else R.push([p,q]);}
  w=max(w,R.length);
 }
 return {R:R.slice(0,10).map(z=>z.map(String)),n:R.length,w};
}
for(const [h,s,t,a,b,r1,r2] of [[4,26,54,1281304n,1454n,19n,261n],[6,306,210,117111920n,13023555494n,843n,105n]]){
 for(const [D,offset,step] of [[30,s,1],[210,t,4]]){
  if(!admiss(offset,D,h))throw Error("admissible");
  for(let u=offset-step;u>0;u-=step)if(admiss(u,D,h))throw Error("first");
 }
 const v=use(s,30,h),u=use(t,210,h);
 if(v.some((x,i)=>(x-u[i])%2n))throw Error("parity");
 if(base[0]-v[h]!==r1||base[0]-u[h]!==r2)throw Error("giant");
 for(const [d,k] of [[v,a],[u,b]]){
   const before=inv(d,k-1n),at=inv(d,k);
   if(before.n||at.n!==1||at.R[0].some(x=>x!==String(k))||before.w!==1||at.w!==1)throw Error("minimum");
 }
}
```
