# All single primitive wheel excursions with four or more edits cool before row 110

On the 262,144-gap prime prefix from 3 to 3,681,151, retain the usual parity bands (1 and 2 fixed, otherwise a same-parity pair in each block of four). Keep the two endpoint primes. A proposed tape differs at a raw gap by ±2 in half-gap units, so the reconstructed next prime shifts by ±4. Read the shifts in order. A **primitive excursion** leaves shift zero once, does not return to zero in the middle, and returns to zero once at the end. It is a single translated region that can have several different nonzero displacement levels inside it.

The exact census has **2,279 primitive excursions with four or more edits** that pass just the prime tests at **3 and 5**. Every one leaves the earlier prime-2 wall and the entire integer row 110 unchanged, and all coalesce with the original tape by row **87**. No bound on the number of edits or maximum edit distance is imposed by the search. The wheel forces at most sixteen edits and span at most thirty raw positions in this family. Two-edit excursions are different: the scan counts 56,258 of them, and they are not asserted safe. This complements the [full two-edit wheel analysis](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md) and the [four-edit composition](https://github.com/eliottcassidy2000/abstract-structures/blob/6934b3ebbe7a7de4080013393c8bad38e0469c85/abstract-concepts/gilbreath-row110-global-four-edit-wheel-certificate.md).

| Edits | Admitted single excursions | Latest extinction depth |
|---:|---:|---:|
| 4 | 1,326 | 87 |
| 6 | 447 | 68 |
| 8 | 256 | 68 |
| 10 | 144 | 68 |
| 12 | 61 | 55 |
| 14 | 36 | 55 |
| 16 | 9 | 34 |

## Exact streaming census and bounded replay

After raw position i, maintain each surviving nonzero displacement H in units of four, with the history of the edited indices. At the next position either leave H unchanged or change it by the allowed ±1. The newly proposed prime must avoid both tested divisors, except equality with the divisor. A zero displacement closes the excursion, and is not allowed to continue in that same path. In parallel at every eligible position propose a new start from zero. Induction on position proves that the list is exactly the full set of possible single excursions. Distinct histories with the same shift are retained; the observed peak is 480 histories. The largest absolute shift is 11 in units of four. No truncation or assumption of primality or adjacency is used for alternate completions.

Replay each surviving excursion with at least four edits from its first to last marked input. At each depth recompute precisely the positions that can differ, then shrink to the hull of actual differences. Empty support permanently rejoins the reference. The small temporary arrays are safe because the independently measured closed span is at most 30 (and thereafter a cone grows at most one position per row). The replay checks the base seed and binary row 112. Multiple disjoint excursions can still interact when their surviving cones meet, and the common row here is **not** proved for arbitrary compositions or arbitrarily long prime prefixes.

```js

const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

const Q=[3,5];let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    if(n>=4)pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}

let deaths={},maxDeath=0,witness=null,bad=0,wall=0,changed=0;
const v=new Int16Array(D+64),w=v.slice();
for(const edits of pieces){
 let a=edits[0],b=edits.at(-1),alive=true;
 v.set(R[0].subarray(a,b+1));for(const j of edits)v[j-a]+=d[j];
 for(let t=1;t<=D;t++){
  const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],B=R[t];let l=U+1,r=L-1;
  for(let z=L;z<=U;z++){
   const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1],q=Math.abs(x-y);
   w[z-L]=q;if(q!==B[z]){if(l>U)l=z;r=z;if(z===0&&q>1)wall++;}
  }
  if(r<l){
   const n=edits.length;deaths[n]=Math.max(deaths[n]??0,t);
   if(t>maxDeath){maxDeath=t;witness=edits;}
   alive=false;break;
  }
  v.set(w.subarray(l-L,r-L+1));a=l;b=r;
 }
 if(alive){changed++;for(let z=a;z<=b;z++)if(v[z-a]>((z&1)?1:2)){bad++;break;}}
}
const info={maxActive,maxShift,maxSpan,counts,closed,deaths,maxDeath,witness,changed,bad,wall};

if(p.at(-1)!==3681151||R.some(a=>a[0]>1)||R[D].some((v,i)=>v>((i&1)?1:2)))throw Error("base");
let C=R[D];for(let j=0;j<2;j++)C=C.slice(1).map((v,i)=>Math.abs(v-C[i]));
if(C.some(x=>x>1))throw Error("reset");
if(closed!==58537||pieces.length!==2279||maxActive!==480||maxSpan!==30||maxShift!==11||
 Object.values(counts).join()!=="56258,1326,447,256,144,61,36,9"||
 Object.values(deaths).join()!=="87,68,68,68,55,55,34"||changed||bad||wall)throw Error(JSON.stringify(info));


```
