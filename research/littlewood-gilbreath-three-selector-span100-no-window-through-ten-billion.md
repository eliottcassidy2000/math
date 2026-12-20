# No actual span-100 joined three-selector window through 10 billion

The [two-selector actual cube](https://github.com/eliottcassidy2000/math/blob/36131bb43ba8fceb4acd766a76dfb5c3647d0257/research/littlewood-gilbreath-two-independent-selector-minimum-span.md) is realized at span 70. For three selectors, [the local wheel theorem](https://github.com/eliottcassidy2000/math/blob/4c411312994ba681200e6ec8447287adec8bffa3/research/heraclitus-gilbreath-many-shared-selectors-primorial-span.md) gives the first admissible span 100. Here is a separate actual-prime exclusion: **among windows entirely below or at 10 billion, not even one mask of any three-selector template at span 100 occurs on consecutive primes**.

At this span the shared outer gap is 10. Mark anchors at 0,10,30,40,60,70,90,100. Every outer 10-gap must have no intervening prime, and each inner 20-gap must have exactly one prime, not at its midpoint. That accepts every positive possible displacement, whether or not the other seven masks of that template pass the wheel. For comparison the twelve displacement triples with all eight masks wheel-admissible are

    (4,2,4) (4,2,8) (4,4,4) (4,4,8) (4,8,4) (4,8,8)
    (8,2,4) (8,2,8) (8,4,4) (8,4,8) (8,8,4) (8,8,8).

This local list is obtained by checking occupied residues modulo 2,3,5,7,11 for each of the 64 triples in {2,4,6,8}³ and each mask. Larger primes cannot be saturated by 11 sites. The finite exclusion below does not depend on the list.

## Exact anchor sieve

Start with the 540 allowed residues modulo M=510510. For each such residue z and each subsequent sieve prime p, the forbidden positions in z+uM are fixed classes of u modulo p. Mark those classes and trial-divide the remaining anchor candidates. Since this wheel is applied only at x≥200 and all sieving primes are below 200, a zero residue never deletes a selected prime equal to the divisor. Final trial division uses all primes through sqrt(N); the entire remaining physical window is then scanned for extra primes.

There were 42 exact anchor hits with x≥200 through 2 billion and 123 through 10 billion, zero qualifying windows in both ranges. Direct trial division at starts x<200 gives the sole additional anchor hit x=13, which has 17 between its first two anchors and so fails. The statement concerns the minimum locally admissible span only; it neither excludes larger spans nor predicts a bound at unrestricted heights or at the leading Gilbreath wall.

```js
function run(N,m=10){
const span=10*m,anchor=[0,m,3*m,4*m,6*m,7*m,9*m,10*m],marks=new Uint8Array(Math.floor(Math.sqrt(N))+1),ps=[];
for(let p=2;p<marks.length;p++)if(!marks[p]){ps.push(p);for(let j=p*p;j<marks.length;j+=p)marks[j]=1;}
const M=510510,pw=ps.slice(0,7),rs=[];
for(let x=1;x<M;x+=2){if(pw.every(p=>anchor.every(h=>(x+h)%p)))rs.push(x);}
const first=ps.slice(7,42).map(p=>{const bad=new Uint8Array(p);for(const h of anchor)bad[(p-h%p)%p]=1;return [p,bad];});
function prime(n){for(const p of ps){if(p*p>n)break;if(n%p===0)return false;}return n>1;}
const nLoops=Math.ceil(N/M),acc=new Map();let surv=0,valid=0;
for(const z of rs){
  const live=new Uint8Array(nLoops);
  for(const [p,bad] of first){
    for(let u=0, at=z%p;u<p;u++,at=(at+M)%p)if(bad[at])for(let v=u;v<nLoops;v+=p)live[v]=1;
  }
  for(let u=0;u<nLoops;u++)if(!live[u]){
    const x=z+u*M;if(x<200||x+span>N||!anchor.every(h=>prime(x+h)))continue;
    surv++;
    const ds=[];let mask=0,ok=true;
    for(let i=0;i<4&&ok;i++){
      for(let e=2;e<m;e+=2)if(prime(x+3*i*m+e)){ok=false;break;}
      if(!ok||i===3)break;
      let h=0;
      for(let e=2;e<2*m;e+=2)if(prime(x+(3*i+1)*m+e)){if(h){ok=false;break;}h=e;}
      if(!h||h===m){ok=false;break;}
      ds.push(Math.abs(h-m));if(h>m)mask|=1<<i;
    }
    if(!ok)continue;
    valid++;const key=ds.join();
    if(!acc.has(key))acc.set(key,Array(8).fill(0));
    const t=acc.get(key);if(!t[mask]||x<t[mask])t[mask]=x;
  }
}
return {N,m,wheel:rs.length,surv,valid,table:[...acc].sort((a,b)=>b[1].filter(Boolean).length-a[1].filter(Boolean).length||a[0].localeCompare(b[0]))};
}
console.log(run(2000000000), run(10000000000));
```
