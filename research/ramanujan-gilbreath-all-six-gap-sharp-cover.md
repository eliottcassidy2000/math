# Sharp small-divisor covers of all six gaps at the two surviving shifts

The [sixth-gap cutoff](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md) clears one gap of a seven-mark cap-18 prefix. Requiring the **same start to clear every one of its six gaps** changes the least possible largest divisor from 29 to **43** for a=3 and from 31 to **53** for a=6. At each minimal cap every odd prime at or below the cap is necessary. Here a divisor cover is periodic and unconditional; primality of the marks on such a progression is not established.

Work in half-offsets. The marks M are cumulative sums of (0,a,a+2,a+7,a+8,a,a+18); thus M₃={0,3,8,18,29,32,53} and M₆={0,6,14,27,41,47,71}. The actual integers are s+2x at even offsets and have odd start s. All odd offsets are automatically even. A residue r at odd prime p covers the half-offsets x=r mod p provided that residue misses every mark. Set s=−2r mod p. All congruences can be combined, and for sufficiently large s the divisors are proper.

Certificates written as p:r in HALF-offsets:
* a=3: 3:1, 5:1, 7:5, 11:6, 13:9, 17:10, 19:4, 23:15, 29:1, 31:14, 37:20, 41:2, 43:24.
* a=6: 3:1, 5:3, 7:2, 11:2, 13:4, 17:15, 19:7, 23:16, 29:21, 31:29, 37:5, 41:20, 43:11, 47:12, 53:36.

The replay branches on an uncovered target with the fewest still available prime-residue choices. Every cover must use one of those choices. After using a prime once it cannot be used at another residue; the future state is precisely the uncovered set and used-prime set. Two sound prunes: the union of all available masks must contain every remaining target, and the sum of their largest per-prime sizes cannot be below the remaining target count. At 3 and 5 there is only one residue avoiding the marks, so include it in advance unless that prime is explicitly forbidden.

```js
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
function cover(a,cap,omit=0){
 let M=[0];for(const b of [0,2,7,8,0,18])M.push(M.at(-1)+a+b);
 const P=Array.from({length:cap+1},(_,i)=>i).filter(p=>p>2&&prime(p)&&p!==omit);
 const R=p=>Array.from({length:p},(_,r)=>r).filter(r=>M.every(x=>x%p!==r));
 const force=P.filter(p=>p<=5).map(p=>{const r=R(p);if(r.length!==1)throw Error("force");return [p,r[0]]});
 const o=Array.from({length:M.at(-1)-1},(_,i)=>i+1)
    .filter(x=>!M.includes(x)&&force.every(([p,r])=>x%p!==r));
 const entries=P.filter(p=>p>5).map(p=>R(p).map(r=>[p,r,o.reduce((m,x,i)=>x%p===r?m|1n<<BigInt(i):m,0n)]).filter(x=>x[2]));
 const n=o.length,k=entries.length,all=(1n<<BigInt(n))-1n;
 const by=o.map((_,i)=>entries.flatMap((v,j)=>v.filter(x=>x[2]>>BigInt(i)&1n).map(x=>[j,x])));
 const pc=x=>{let c=0;while(x){c++;x&=x-1n}return c};
 const seen=new Set();
 function f(u,used){
  if(!u)return [];
  const key=(u<<BigInt(k))|BigInt(used);
  if(seen.has(key))return null;seen.add(key);
  let cap=0,rel=0n;
  for(let j=0;j<k;j++)if(!(used>>j&1)){
   let mx=0;for(const [,,b] of entries[j]){const z=b&u;rel|=z;mx=Math.max(mx,pc(z));}cap+=mx;
  }
  if(rel!==u||cap<pc(u))return null;
  let best=null;
  for(let i=0;i<n;i++)if(u>>BigInt(i)&1n){
   const L=by[i].filter(([j])=>!(used>>j&1));if(!best||L.length<best.length)best=L;
  }
  for(const [j,e] of best.sort((a,b)=>pc(b[1][2]&u)-pc(a[1][2]&u))){
   const more=f(u&~e[2],used|1<<j);if(more)return [e.slice(0,2),...more];
  }
  return null;
 }
 const tail=f(all,0);return tail?[...force,...tail]:null;
}
for(const [a,bad,good] of [[3,41,43],[6,47,53]]){
 if(cover(a,bad)!==null||!cover(a,good))throw Error("cap");
 for(let p=3;p<=good;p++)if(prime(p)&&cover(a,good,p)!==null)throw Error("omission");
}
```

## What the cover transfers

The [cap-18 two-ended wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-exact-terminal-cap-eighteen-two-ended-wheel.md) treats prime admission. Here that same residue budget must also cover forbidden interior positions, jointly across all six gaps. In [Odlyzko's original computation](https://paperzz.com/doc/9341473/consecutive-primes---american-mathematical-society), a band of 0/2 below a leading 1 propagates certainty over a finite interval. This construction addresses one separate prerequisite for realizing a difficult candidate packet: certificating consecutivity *if* the listed marks are prime. It supplies no leading-one conclusion.

For either cover, put s=s₀+Mt with M twice the product of the named odd primes. The seven marked affine forms in t are jointly admissible: at p|M they are all nonzero, while at p∤M there are at most seven forbidden residues and p is bigger than the cap. The prime-tuples conjecture would therefore give infinitely many consecutive seven-prime packets in each progression. This is a fixed-difference instance, not the nonparallel case of [Green–Tao's linear equations in primes](https://annals.math.princeton.edu/2010/171-3/p08). It gives neither an unconditional packet nor a consequence for the entire Gilbreath array.
