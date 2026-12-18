# The last depth-118 half-gap must pass the wheel as well as the integer fold

The [same-parity terminal aperture](./erdos-gilbreath-depth118-parity-alias-terminal-first-input.md) found the first numerical terminal 0 or 1 on four specific step-30/step-210 boards, without requiring that the final mark be sieve-admissible. The [irregular-bank result](./erdos-gilbreath-irregular-short-append-terminal-aperture-and-prime-wheel.md) imposed this last condition on short offsets. Here both constraints are imposed on the four named progression boards. The earliest unconstrained hit **fails in all four cases**, each time at least at prime 3.

| First added marks | Step | Initial offset | First integer hit | First admissible integer hit | Terminal |
|---:|---:|---:|---:|---:|---:|
| 4 | 30 | 26 | 1,281,304 | 1,281,993 | 0 |
| 4 | 210 | 54 | 1,454 | 1,456 | 1 |
| 6 | 30 | 306 | 117,111,920 | 117,111,922 | 1 |
| 6 | 210 | 210 | 13,023,555,494 | 13,029,072,442 | 1 |

The step-210 six-mark delay is 5,516,948 half-gap units. Still only three earlier integer candidates are lost: 13,023,555,494 to primes 3,5,7,19; the next integer to 13; and the next to 11. There are no more terminal hits until the listed minimum. The original rank reversal between four and six marks therefore survives the final sieve. These are admissible integer offsets, not records of consecutive primes or an infinite leading-wall result.

## Exact intersection and certificate

For each board with rightmost marked address R, an additional mark goes at R+2x. Only primes with exactly one unoccupied residue can veto this mark (all previously occupied residues are retained). There is no veto at p=2 here, since all offsets are even. At every relevant odd p, if a is the missing residue, the veto is exactly x≡(a−R)/2 mod p. No prime larger than the total new number of marks can veto. This is the [minimal missing-residue register](./gilbreath-launch-minimal-missing-residue-register.md), applied to the one final input, not to the entire progression. All four final registers are at precisely the odd primes 3 through 31.

Apply the marked forward/backward fold recurrence to [1,U] at the claimed upper endpoint U. In order of the table, the complete terminal apertures on these truncated windows are respectively:

1. [1281304, 1281306] ∪ [1281992, 1281993].
2. [1454, 1456].
3. [117111920, 117111922].
4. [13023555494, 13023555496] ∪ {13029072442}.

The inverse computation keeps at most two active intervals at **every** stage when checked at those exact caps. Compute the final vetoes on those few integers only, not on every x up to the cap. Every earlier member fails and U passes.

```js
const w="010000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010",F=new Set([108,107,89,88,68,67,51,49,48,47,44,43,41,2]);
let G=(1n<<118n)+1n,E=0n,x=0n,old=[2n*G,x];
for(let i=0;i<w.length;i++){const p=117-i,z=1n<<BigInt(p);G+=(w[i]==="1"?1n:-1n)*(z+E);x-=2n*G;old.push(x);if(F.has(p))E+=z;}
old.reverse();
const ab=x=>x<0n?-x:x, min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b, mod=(x,m)=>(x%m+m)%m;
function adv(v,g){const a=[g];for(const u of v)a.push(ab(a.at(-1)-u));return a;}
let base=[];for(let i=1;i<old.length;i++)base=adv(base,(old[i]-old[i-1])/2n);
function make(s,D,h){let b=base;for(let i=0;i<h;i++)b=adv(b,BigInt(i?D:s)/2n);return b;}
function reg(s,D,h){
 const I=old.concat(Array.from({length:h},(_,i)=>old.at(-1)+BigInt(s+i*D))), f=I.at(-1);
 let V=[];for(let p=2;p<=I.length+1;p++){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>!(p%q)))continue;const P=BigInt(p);
 const o=new Set(I.map(a=>Number(mod(a,P))));if(o.size===p)throw Error("initially inadmissible");
 if(o.size===p-1){const a=Array.from({length:p},(_,i)=>i).find(r=>!o.has(r)); V.push([P,mod((BigInt(a)-f)*BigInt(p===2?0:(p+1)/2),P)]);}}
 return V;
}
function inv(v,L,X){
 let Q=[[L,X]];
 for(let b of v){let [l,u]=Q.at(-1);Q.push([b>=l&&b<=u?0n:min(ab(l-b),ab(u-b)),max(ab(l-b),ab(u-b))]);}
 let R=[[0n,1n]],W=1;
 for(let i=v.length-1;i>=0&&R.length;i--){let [l,u]=Q[i],b=v[i];let S=[];
  for(let [a,c] of R)for(let [p,q] of [[b-c,b-a],[b+a,b+c]]){p=max(p,l);q=min(q,u);if(p<=q)S.push([p,q]);}
  S.sort((x,y)=>x[0]<y[0]?-1:x[0]>y[0]?1:0); R=[];
  for(let [p,q] of S){if(R.length&&R.at(-1)[1]+1n>=p)R.at(-1)[1]=max(R.at(-1)[1],q);else R.push([p,q]);}
  W=Math.max(W,R.length);if(W>100000)throw Error("Too broad");
 }
 return [R,W];
}
function bad(x,V){return V.filter(([p,a])=>p>2n&&x%p===a).map(([p])=>Number(p));}
const rows = [[26,30,4,1281993n],[54,210,4,1456n],
              [306,30,6,117111922n],[210,210,6,13029072442n]];
const expected = [[["1281304","1281306"],["1281992","1281993"]],[["1454","1456"]],[["117111920","117111922"]],[["13023555494","13023555496"],["13029072442","13029072442"]]];
for(let i=0;i<rows.length;i++){
 const [s,D,h,U]=rows[i],v=make(s,D,h),V=reg(s,D,h),[I,peak]=inv(v,1n,U);
 if(peak>2||JSON.stringify(I.map(z=>z.map(String)))!==JSON.stringify(expected[i]))throw Error("aperture");
 const candidates=I.flatMap(([a,b])=>Array.from({length:Number(b-a+1n)},(_,j)=>a+BigInt(j)));
 const ok=candidates.filter(t=>!bad(t,V).length);
 if(ok.length!==1||ok[0]!==U)throw Error("wheel");
 const value=adv(v,U).at(-1);
 if(value!==(i===0?0n:1n))throw Error("terminal");
}
```
