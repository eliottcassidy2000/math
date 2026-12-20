# With zeros allowed, cap-nine depth two holds at most 71 positive multiples of three

The [minimum-spacer frontier](https://github.com/eliottcassidy2000/math/blob/02af155cbb2e89e59098ca95d75e1a8d160e73f3/research/cauchy-gilbreath-cap-nine-sparse-positives-spacer-frontier.md) priced small positive totals inside one divisible run. The unrestricted total, still keeping half-gaps at most nine, is now exact in the **all-prime-admissible** model:

| Common residue of first differences | Maximum positive depth-two cells | Fewest zeros at that maximum |
|---|---:|---:|
| 0 | 41 | 9 |
| 1 | **71** | **40** |
| 2 | 18 | 17 |

These maxima are unconditional upper bounds for actual consecutive primes. Their realization as actual blocks would follow from Dickson and is not established. In particular the sharp positive-only run of sixteen and the sharp zero-inclusive run of 125 are both different optimizations.

## Exact transfer and coverage

Set d_i=|g_(i+1)−g_i|. A run in which every depth-two cell is divisible by three has constant d_i mod 3. In each wheel component retain the last gap and exact last d, and reward one on an allowed transition exactly when d changes. Store two plus the positive count at two or more gaps (so a genuine two-gap prefix has value 2). Longest paths are over increasing sites; future reward depends only on those two marks. Ties at a fixed reward keep the fewest gaps, equivalently the fewest zeros.

Start with the unit wheel for primes 3,5,7,11,13,17,19. CRT translates the omissions of any admissible shape into that wheel. Cut at a gap over nine and split all gaps over nine, since no path crosses such a gap. For each additional prime, retain an entire component if it already omits a residue; else branch on the omitted residue, delete it and split again. Both operations cover every possible pattern. A component below the threshold cannot later reach it, since deleting sites can only remove already-available paths with their marked edges. Normalize translation and reflection without changing score or length.

Residues 0 and 2 already have the stated score bounds on the initial wheel, and attain those bounds with all-prime-admissible witnesses. For residue 1, retaining score+2≥73 gives maxima of score+2 equal to 90,86,74,74,73 through primes 19,23,29,31,37, respectively. At 41 the whole run cannot exceed 127 gaps by the [zero-inclusive bound](https://github.com/eliottcassidy2000/math/blob/942a62886b8ebf1ea6f7e9a79ab8383c9cc3e2e4/research/hardy-gilbreath-cap-nine-depth-two-wheel-125.md). We then refine through 127 to compute the exact minimum zero budget with full admissibility. At most 128 selected sites cannot fill any prime modulus above 127. There are 2,857 retained component types at the end, not 2,857 distinct winning gap words. Starting primes at most 127 give no positive divisible cell in their capped divisible prefixes by trial division; these are checked separately for the actual-prime upper bound.

Witness gap sequences (half-gaps):
```
r=0: 3,9,9,6,6,9,9,6,6,9,3,3,9,6,3,9,6,9,6,6,3,3,3,9,6,6,9,6,6,9,3,3,3,9,6,6,9,9,3,9,9,6,6,9,3,3,9,9,9,3,9,9
r=1: 9,2,1,5,4,8,1,2,3,7,8,1,5,4,5,1,5,6,7,8,4,5,4,5,4,8,4,3,2,6,7,8,4,5,1,8,7,3,2,3,7,8,7,8,4,3,2,3,4,8,7,8,1,5,1,8,7,6,2,3,7,3,2,6,7,3,2,3,4,8,4,5,4,5,4,8,7,3,2,6,7,8,1,5,1,5,4,3,2,6,7,8,4,8,7,6,2,3,7,3,2,6,7,8,1,5,1,8,1,5,4,5,9
r=2: 9,4,2,7,2,4,2,7,5,7,5,3,1,6,8,6,1,3,8,3,1,6,8,6,4,2,7,2,4,2,7,5,7,5,3,1,6
```
The residue-one witness spans 1,078, with 113 gaps and 114 selected sites. For each omitted even offset in its physical span, assign a different prime larger than the span, and impose the associated divisibility by CRT together with an odd start. The selected forms remain admissible: a guard prime cannot divide a nonzero difference smaller than itself, and all other primes retain their original omitted residue. Dickson would give infinitely many simultaneous prime realizations; then the guarded sites cannot be intervening primes.

## Actual-prime check through one billion

In each residue the largest observed positive total is **8, 9, 5**. The residue-zero record rises from six through 50 million to eight, with one zero. Trial division verifies the entire interval 420588577–420588709:
```
420588577,420588589,420588601,420588607,420588613,420588631,420588643,420588661,420588667,420588673,420588691,420588709
depth two: 3,3,6,3,0,3,6,6,6
```
The overall observed maximum remains nine and the zero-free observed maximum remains eight. These are bounded scan results, not global actual-prime maxima.

## Exact replay

```js
const wheel=(T,rr,P)=>{const H=9,W=4849845,unit=new Uint8Array(W).fill(1);
for(const p of [3,5,7,11,13,17,19])for(let i=0;i<W;i+=p)unit[i]=0;
const ok=x=>unit[x%W];let cut=0,prev=-1;for(let x=0;x<W;x++)if(ok(x)){if(prev>=0&&x-prev>9){cut=x;break}prev=x}if(!cut)throw Error();
const E=Array.from({length:10},(_,d)=>Array.from({length:9},(_,i)=>i+1).filter(e=>Math.abs(d-e)%3===rr));const DD=[0,1,2,3,4,5,6,7,8].filter(d=>d%3===rr);
function hi(a,wit=false){const map=new Int32Array(a.at(-1)+1).fill(-1);
const F=new Uint16Array(a.length*100), D=new Uint16Array(a.length*10);let best=0,bi,bg,bd;
for(let i=0;i<a.length;i++){const x=a[i]; map[x]=i;
 for(let g=1;g<=9&&g<=x;g++){const j=map[x-g];if(j<0)continue;D[i*10+g]=1;if(best===0){best=1;bi=i;bg=g;bd=-1}
  for(const e of E[g])if(D[j*10+e]){const d=Math.abs(g-e);let h=2;for(const f of DD)if(F[j*100+e*10+f])h=Math.max(h,F[j*100+e*10+f]+Number(f!==d));
  const ix=i*100+g*10+d;if(h>F[ix])F[ix]=h;if(h>best){best=h;bi=i;bg=g;bd=d}}}
}
if(!wit)return best;if(!best)return [0,[]];let out=[a[bi]], gid=bg,did=bd,idx=bi;while(best>=1){const j=map[a[idx]-gid];out.push(a[j]);if(best===1)break;let next;for(const e of E[gid])if(Math.abs(gid-e)===did&&D[j*10+e]){if(best===2){next=[e,-1];break}for(const f of DD)if(f!==did&&F[j*100+e*10+f]===best-1){next=[e,f];break}if(next)break}if(!next)throw Error("replay");[gid,did]=next;idx=j;best--;}return [out.length-1,out.reverse()];}
function add(a,S){if(a.length<=T)return;const b=a.map(x=>x-a[0]),M=b.at(-1),k0=b.join(),k1=b.map((_,i)=>M-b[b.length-1-i]).join(),key=k0<k1?k0:k1;if(S.has(key))return;const u=hi(b);if(u>=T)S.set(key,[b,u]);}
let S=new Map,A=[],stats=[];for(let x=cut;x<cut+W;x++)if(ok(x)){if(A.length&&x-A.at(-1)>9){add(A,S);A=[]}A.push(x)}add(A,S);
const report=p=>[p,S.size,Array.from(S.values()).reduce((h,z)=>Math.max(h,z[1]),0)];stats.push(report(19));
for(const p of P){const F=new Map;for(const [key,z] of S){const a=z[0];const seen=new Set(a.map(x=>x%p));if(seen.size<p){F.set(key,z);continue}for(let r=0;r<p;r++){let B=[];for(const x of a)if(x%p!==r){if(B.length&&x-B.at(-1)>9){add(B,F);B=[]}B.push(x)}add(B,F)}}S=F;stats.push(report(p));if(S.size===0)break}
const best=stats.at(-1)[2];return [stats,Array.from(S.values()).filter(z=>z[1]===best).map(z=>z[0])]};
const net=(a,r)=>{
const ix=new Int32Array(a.at(-1)+1).fill(-1),DP=new Uint16Array(a.length*100),L=new Uint16Array(a.length*100),P=new Int32Array(a.length*100).fill(-2);
let best=0,bl=0,at=-1;for(let i=0;i<a.length;i++){ix[a[i]]=i;for(let g=1;g<=9&&g<=a[i];g++){let j=ix[a[i]-g];if(j<0)continue;for(let e=1;e<=9&&e<=a[j];e++){const d=Math.abs(g-e);if(d%3!==r||ix[a[j]-e]<0)continue;
  let h=2,l=2,p=-e;for(let v=r;v<=8;v+=3){let k=j*100+e*10+v;if(DP[k]){const s=DP[k]+(v!==d?1:0),ll=L[k]+1;if(s>h||(s===h&&ll<l)){h=s;l=ll;p=k;}}}
  const k=i*100+g*10+d;if(h>DP[k]||(h===DP[k]&&l<L[k])){DP[k]=h;L[k]=l;P[k]=p;}
  if(h>best||(h===best&&l<bl)){best=h;at=k;bl=l;}
}}}
let seq=[];for(let k=at;k>=0;k=P[k]){seq.push(Math.floor((k%100)/10));if(P[k]<0)seq.push(-P[k]);}
return [best-2,bl,seq.reverse()];
};
const more=[23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
const cases=[[0,38,[]],[1,73,more],[2,20,[]]];
const expected=[[41,52],[71,113],[18,37]];
for(const [r,T,p] of cases){
 const [tab,comps]=wheel(T,r,p);
 const top=comps.map(a=>net(a,r)).sort((a,b)=>b[0]-a[0]||a[1]-b[1])[0];
 if(top.slice(0,2).join()!==expected[r].join())throw Error(JSON.stringify(tab));
}
const winners=[[3,9,9,6,6,9,9,6,6,9,3,3,9,6,3,9,6,9,6,6,3,3,3,9,6,6,9,6,6,9,3,3,3,9,6,6,9,9,3,9,9,6,6,9,3,3,9,9,9,3,9,9],[9,2,1,5,4,8,1,2,3,7,8,1,5,4,5,1,5,6,7,8,4,5,4,5,4,8,4,3,2,6,7,8,4,5,1,8,7,3,2,3,7,8,7,8,4,3,2,3,4,8,7,8,1,5,1,8,7,6,2,3,7,3,2,6,7,3,2,3,4,8,4,5,4,5,4,8,7,3,2,6,7,8,1,5,1,5,4,3,2,6,7,8,4,8,7,6,2,3,7,3,2,6,7,8,1,5,1,8,1,5,4,5,9],[9,4,2,7,2,4,2,7,5,7,5,3,1,6,8,6,1,3,8,3,1,6,8,6,4,2,7,2,4,2,7,5,7,5,3,1,6]];
for(let r=0;r<3;r++){
 const D=[0];for(const x of winners[r])D.push(D.at(-1)+2*x);
 for(const p of [2,3,5,7,11,13,17,19,...more])if(new Set(D.map(x=>x%p)).size===p)throw Error("admissibility");
 const fold=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 const d=fold(winners[r]), e=fold(d);
 if(d.some(x=>x%3!==r)||e.filter(Boolean).length!==expected[r][0]||winners[r].length!==expected[r][1])throw Error("witness");
}
const scan=(N)=>{const B=1<<20,R=Math.floor(Math.sqrt(N));const base=[];for(let p=3;p<=R;p+=2){let ok=true;for(const q of base){if(q*q>p)break;if(p%q===0){ok=false;break}}if(ok)base.push(p)}
let prev=0,g1=0,d1=0,n=0,prevs=[],s=0,spanStart=0,rz=-1,z=0,run=0,bestRun=[0,0,0],best=Array.from({length:3},()=>[0,0,0,0]);for(let L=3;L<=N;L+=2*B){const U=Math.min(L+2*B-2,N),C=new Uint8Array(1+((U-L)>>1));for(const p of base){if(p*p>U)break;let a=Math.max(p*p,Math.ceil(L/p)*p);if(!(a%2))a+=p;for(let j=(a-L)>>1;j<C.length;j+=p) C[j]=1;}
 for(let j=0;j<C.length;j++)if(!C[j]){const p=L+2*j, g=(p-prev)/2,d=Math.abs(g-g1), val=Math.abs(d-d1),r=d%3;prevs.push(p);if(prevs.length>5)prevs.shift();
 if(n>=3&&g<=9&&g1<=9&&prevs.at(-3)-prevs.at(-4)<=18&&val%3===0){if(r!==rz||!spanStart){rz=r;spanStart=prevs.at(-4);s=z=0;} if(val){s++;run++;if(run>bestRun[0])bestRun=[run,p,r];}else{z++;run=0;}if(s>best[r][0])best[r]=[s,spanStart,p,z];}
 else{s=z=run=0;rz=-1;spanStart=0;}
 n++;prev=p;g1=g;d1=d;
 }}return {N,n,best,bestRun}};
const actual=scan(1000000000);
if(actual.n!==50847533||actual.best.map(a=>a[0]).join()!=="8,9,5"||actual.bestRun[0]!==8)throw Error(JSON.stringify(actual));
```
