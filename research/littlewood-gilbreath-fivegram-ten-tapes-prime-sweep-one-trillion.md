# Ten sharp five-gram tapes: concrete prime sweep through one trillion

The five [width-fifteen disagreement-support witnesses](https://github.com/eliottcassidy2000/math/blob/08c62da64a90aa56a0140759681c0f770da2de08/research/littlewood-gilbreath-sharp-fivegram-slot-ten-and-xor-fault-law.md) provide ten explicit 16-site prime tuples to test. **None of those ten required tuples is all prime at a start through (10^{12})**, even allowing the two starts to be completely unrelated. Thus none is a consecutive-prime tape in this range. These are ten fixed templates, **not** all sharp-width five-gram records. A separate [shared-phase check extends the span-282 pair to (10^{14})](https://github.com/eliottcassidy2000/math/blob/3120f73406c133a8f0dcb3dd2e146fba44d3629f/research/gilbreath-fivegram-span-282-actual-prime-exclusion-and-cross-hole-frontier.md); the present lower ceiling is for all individual phases and covers the other four template pairs as well.

```
disagreement support | span | through wheel 23 A | B | through sieve 349 A | B
6,7,8,9,10 | 276 | 8964879 | 5378925 | 941 | 530
6,10 | 282 | 8964875 | 5378919 | 1009 | 536
8,9,10 | 216 | 5809245 | 13554894 | 534 | 1135
8,10 | 314 | 5163761 | 5163766 | 657 | 669
7,8,9,10 | 464 | 1882619 | 3765248 | 255 | 542
```

Above 23, generate exactly all legal start residues modulo 23# by CRT. Check starts at most 23 directly. Reject a start if any required site is composite modulo another prime up to 349; a listed required position coinciding with that trial prime can instead be checked directly among small starts. For integer bases and exact BigInt arithmetic, a failed strong probable-prime test proves compositeness; no sufficiency assumption about the chosen bases is needed. The code trial-divides any survivor to certify primality. **Small-range detail:** starts at most 349 are directly checked to avoid eliminating a required site that equals the trial prime. None is a full tuple; the table gives raw sieve counts, which intentionally exclude small trial-prime coincidences.

For the span-216 and span-282 pairs, a second pass allowed two absent required sites **after the 23# wheel**, tracking the missing positions by a bitmask rather than counting divisibility hits (the same site may have several small factors). The best was 14 out of 16. At span 216/B, start 824,194,451,747 misses offsets 66 and 104 and has seven unwanted primes. At span 282/A, start 6,326,819,687 misses 62 and 90 and has nine unwanted primes. This restricted near-hit ranking does not say what happens if one of the missed positions is already divisible by a prime through 23.

## Replay (JavaScript)

```js
const base=[2,3,5,7,11,13,17,19,23];
const small=[];for(let q=2;q<350;q++)if(small.every(p=>q%p))small.push(q);
const ps=small.filter(x=>x>23);
function off(a){let s=0;return [0,...a.map(x=>s+=2*x)]}
function prep(U,p){let bad=new Uint16Array(p);for(let o of U)bad[(p-o%p)%p]++;return bad;}
function crt(U){let R=[0],W=1;for(let p of base){const D=prep(U,p);R=R.flatMap(r=>Array.from({length:p},(_,k)=>r+k*W).filter(x=>!D[x%p]));W*=p;}return [R,W];}
function prob(n){let N=BigInt(n),d=N-1n,s=0;while(!(d&1n)){d>>=1n;s++;}for(const a of [2n,3n,5n,7n,11n]){
 let h=d,b=a,x=1n;while(h){if(h&1n)x=x*b%N;h>>=1n;b=b*b%N;}
 if(x===1n||x===N-1n)continue;let ok=false;for(let i=1;i<s;i++){x=x*x%N;if(x===N-1n){ok=true;break;}}
 if(!ok)return false;
 }return true;
}
function exact(n){if(n<2)return false;for(let p of small){if(n===p)return true;if(n%p===0)return false;}
 if(!prob(n))return false;
 for(let d=353;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
function scan(a,H,err=0){
 let U=off(a),[R,W]=crt(U),D=ps.map(p=>prep(U,p)),record=[],cnt=0,admitted=0,best=0,primeFull=0,consec=0;
 function check(x){
   for(let i=0,b=0;i<ps.length;i++){b+=D[i][x%ps[i]];if(b>err)return;}
   admitted++;
   let n=0;for(let j=0;j<U.length;j++){
     const y=x+U[j];if(y>350?prob(y):exact(y))n++;
     if(j+1-n>err)return;
   }
   const need=U.filter(o=>exact(x+o));
   if(need.length>=U.length-err){
    if(need.length===16) primeFull++;
    const A=[];for(let j=0;j<=U.at(-1);j+=2)if(!U.includes(j)&&exact(x+j))A.push(j);
    if(need.length===16&&!A.length)consec++;
    if(need.length>best){best=need.length;record=[];}
    if(need.length===best){record.push({x,miss:U.filter(o=>!need.includes(o)),extras:A});record.sort((a,b)=>a.extras.length-b.extras.length||a.x-b.x);if(record.length>5)record.pop();}
   }
 }
 for(let x=3;x<=23;x+=2){if(U.every(y=>exact(x+y)))check(x);}
 for(let r of R)for(let x=r||(W);x<=H;x+=W){if(x<=23)continue;cnt++;check(x);}
 return {R:R.length,W,cnt,admitted,best,primeFull,consec,record};
}
const tapes={"6,7,8,9,10":[[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2]],"6,10":[[1,2,4,8,16,2,4,8,16,47,4,8,16,2,3],[1,2,4,8,16,47,4,8,16,2,4,8,16,2,3]],"8,9,10":[[1,2,4,8,10,8,10,8,10,9,8,10,8,10,2],[1,2,4,8,10,8,10,9,8,10,8,10,8,10,2]],"8,10":[[1,2,4,8,10,8,10,8,10,59,10,8,10,8,1],[1,2,4,8,10,8,10,59,10,8,10,8,10,8,1]],"7,8,9,10":[[1,2,4,8,10,8,10,8,75,4,8,10,8,75,1],[1,2,4,8,10,8,75,4,8,10,8,10,8,75,1]]};
for(const k of Object.keys(tapes))for(const a of tapes[k]){
 for(let x=2;x<=349;x++)if(off(a).every(o=>exact(x+o)))throw Error("small tuple");
 const r=scan(a,10**12,0);
 if(r.primeFull)throw Error(JSON.stringify(r));
 console.log(k,r);
}
```
For the restricted near-hit pass replace the line adding the small-prime collision counts by
```js
b |= D[i][x%ps[i]]; let t=b&(b-1); if(t&&(t&(t-1)))return;
```
and replace the increment in `prep` with `for(let i=0;i<U.length;i++)bad[(p-U[i]%p)%p]|=1<<i;`. Then call `scan(a,10**12,2)` on the four named tapes. Confirm each near-hit count by exact trial division as in the replay.
