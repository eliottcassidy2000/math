# One gap of 18: the unrestricted 34-gap apex ceiling is six

The [rebuild-both-arms calculation](https://github.com/eliottcassidy2000/math/blob/0f974bef3f8ae49b547c6cbecd21a94c9038df87/research/gilbreath-cap16-single-gap18-rebuild-both-arms.md) restricts ordinary adjacent half-gap differences to 1 or 7. Here there is **no such restriction**. Only half-gaps 1,…,8 and at most one 9 are allowed. The 34-gap apex after 33 absolute-difference rows (on the half-gap scale) is at most six for actual consecutive prime gaps in this class. This upper bound is sharp for admissibility, not verified sharp for actual primes.

- Length 33: **27** wheel-admissible words up to reversal have apex at least seven; every one has a 9. One is `454323456787654567891234323454545`.
- Length 34: **none** have apex at least seven, and **270,680** with exactly one 9 have apex six up to reversal. Example: `1986754635423124356457867546534213`. It has actual proposed span 308, passes all wheels, contains ordinary adjacent differences neither 1 nor 7, and fails to cool odd input 1. The old cap-16 extremizer count without a 9 is recovered: one class.
- In the unrestricted 34-gap census, every apex-six word has exactly one 33-gap parent at height six and the other at zero. In particular none extend a height-seven parent. This follows from the separate rejection of all height-six append/prepend extensions of the 27 height-seven classes, plus the parent inequality. A 7 therefore cannot skip one layer down to leave a 6 at the cutoff.

## Why exhaustive growth does not assume the old arms

In a one-dimensional absolute-difference triangle, a child of height at least h has at least one parent of height at least h, because |a−b|≤max(a,b) for nonnegative a,b. If a word is wheel-admissible, every contiguous subword is also admissible: its normalized offsets are a translate of a subset. The same is true of the gap budget. Thus the exact h-hot language is initialized on length 3 and grown by appending/prepending to **one hot parent**, keeping every extension whose true apex and residue wheel tests pass. The other parent need not be hot. The key is to update the entire named edge of the old triangle. A letter x appended at the right updates the new right-edge entry successively by the maps v↦|v−R_j|, where R_j is the old rightmost value at depth j. This is the original triangle recurrence, not an assumption about a frozen sign or about the two arm heights. Reversal identifies orientations for the height census only, not for wall cooling.

For wheels through 31, retain all current partial sums including zero. A one-site extension is vetoed only if the old mask misses one residue and the new sum hits it. For prepend, keep the old sums unchanged and append the new site at −g, which differs from the normalized new sums only by translation. For append, test at total+g. This avoids recomputing a second wheel for every extension. There are at most 35 sites, so larger primes cannot be filled; prime 2 is automatic in the physical model. For an actual block beginning above 31, primality forces admissibility. The ten starting odd primes from 3 through 31 were directly replayed; their 34-gap apices are 0,1,1,0,0,1,1,0,0,0 in order and each satisfies the gap cap. Nonnegative difference preserves a whole-row upper bound, so at any later depth a cone whose gaps obey the same cap and allowance still has height at most six.

## Standalone replay

```js
const primes=[3,5,7,11,13,17,19,23,29,31], limit=34;
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function apex(a){while(a.length>1)a=D(a);return a[0];}
function canon(w){const q=[...w].reverse().join("");return w<q?w:q;}
function live(a){let s=[0];for(const v of a)s.push(s.at(-1)+v);
 return primes.every(p=>p>s.length||new Set(s.map(x=>x%p)).size<p);}
function grow(h){
 let H=new Set(),old;
 for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){
  const x=[a,b,c];
  if(x.filter(v=>v===9).length<=1&&live(x)&&apex(x)>=h)H.add(canon(x.join("")));
 }
 for(let n=3;n<limit;n++){
  if(n===33)old=H;
  const G=new Set(),L=new Int8Array(n),R=L.slice(),a=L.slice(),b=L.slice();
  for(const w of H){
   let T=0,K=9;
   for(let i=0;i<n;i++){
    const v=w.charCodeAt(i)-48;T+=v;b[i]=a[i]=v;if(v===9)K=8;
   }
   let l=0,r=0;
   for(const p of primes){
    if(p>n+2)break;
    let x=0,m=1;for(const v of a){x+=v;m|=1<<(x%p);}
    const e=(2**p-1)^m;
    if(e&&!(e&(e-1))){
     const z=31-Math.clz32(e);
     for(let g=1;g<=K;g++){
      if((T+g)%p===z)r|=1<<g;
      if((p-g%p)%p===z)l|=1<<g;
     }
    }
   }
   for(let d=0;d<n;d++){
    L[d]=b[0];R[d]=b[n-1-d];
    for(let i=0;i<n-1-d;i++)b[i]=Math.abs(b[i]-b[i+1]);
   }
   for(let g=1;g<=K;g++){
    if(!((r>>g)&1)){
     let t=g;for(const v of R)t=Math.abs(t-v);if(t>=h)G.add(canon(w+g));
    }
    if(!((l>>g)&1)){
     let t=g;for(const v of L)t=Math.abs(t-v);if(t>=h)G.add(canon(g+w));
    }
   }
  }
  H=G;
 }
 return [old,H];
}
const [p7,f7]=grow(7),[,f6]=grow(6);
if(p7.size!==27||[...p7].some(w=>!w.includes("9"))||f7.size||
   f6.size!==270681||[...f6].filter(w=>w.includes("9")).length!==270680)
 throw Error("census");
for(const w of p7)for(let g=1;g<=8;g++)for(const x of [g+w,w+g]){
 const r=Array.from(x,Number);
 if(live(r)&&apex(r)>=6)throw Error("7-to-6 seam");
}
const P=[];for(let n=2;n<=1000;n++)if(P.every(p=>n%p))P.push(n);
const small=[];
for(let j=1;P[j]<=31;j++){
 const a=P.slice(j+1,j+35).map((x,i)=>(x-P[i+j])/2);
 if(a.length!==34||a.some(g=>g>9)||a.filter(g=>g===9).length>1)
  throw Error("small-start test scope");
 small.push(apex(a));
}
if(small.join()!=="0,1,1,0,0,1,1,0,0,0")throw Error("small starts");
```

The wheel census closes the height-seven question for the full capped cone at this depth. It does not prove the cap-six value of any actual 34-gap prime block, nor force the prime-2 boundary to remain at one.
