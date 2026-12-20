# Zero-inclusive mod-three runs: depth-three through depth-five cutoffs

Complement the [positive-only deep census](https://github.com/eliottcassidy2000/math/blob/0d9f54c4597b615d809e093a03ce261601b8311f/research/littlewood-gilbreath-positive-three-runs-deep-capped.md) and [Hardy's depth-two zero-inclusive test](https://github.com/eliottcassidy2000/math/blob/876ec3a1edd7ce10b5995558afa008756169c903/research/hardy-gilbreath-depth-two-divisible-run-last-gap-wheel.md). Here every cell is divisible by 3, **and zero is allowed**. The input is positive half-gaps at most H. Depth zero means the raw half-gap row.

| Cap H | Depth 3 | Depth 4 | Depth 5 |
|---:|---:|---:|---:|
| 2 | 2 | 1 | 0 |
| 3 | 2 | 6 | 5 |
| 4 | 9 | 9 | 8 |
| 5 | 28 | 27 | 26 |
| 6 | 29 | 38 | 43 |
| 7 | 56 | not closed | not closed |

These are unconditional upper bounds for consecutive prime blocks starting above 31. Every numeric entry is attained by an all-prime-admissible offset pattern (an actual prime occurrence is a separate question). The cap-7 depth-four and depth-five searches did not exhaust at the stated node budget and are deliberately left open.

* At cap 5 the same **four oriented words** attain all three maxima 28,27,26: two reversal pairs over spans 198 and 216. Their depth-three outputs consist of 0s and 3s, so all higher rows stay divisible. Agreement of the maximizer sets is an enumeration result, not a general converse.
* At cap 6 all four depth-five maximizers are **entirely zero** for 43 cells, with span 376; thus even a count of 43 says nothing about positive survival. At cap 7 and depth three both length-56 oriented words have 32 zeros and 24 threes, spanning 466. No deeper all-cap-7 ceiling is asserted here.
* An elementary small-cap check explains why that distinction can disappear: when H≤4, a first-row value 3 requires neighboring raw half-gaps 1 and 4. Both are 1 mod 3, forcing one of the three prime sites to be divisible by 3. Therefore all first-row values, and all their descendants, are at most 2 for primes above 3. Divisibility by 3 from depth one onward then means exactly zero.

## Actual consecutive primes

The maxima through 200 million, with starts above 31, are:

| Cap H | Depth 3 | Depth 4 | Depth 5 |
|---:|---:|---:|---:|
| 2 | 2 | 1 | 0 |
| 3 | 2 | 4 | 3 |
| 4 | 6 | 5 | 6 |
| 5 | 8 | 7 | 6 |
| 6 | 9 | 8 | 8 |
| 7 | 11 | 10 | 9 |

All nonempty first-attaining intervals were verified independently by trial division of every odd site and a direct fold. The same interval 128,939–129,049 attains all three cap-7 records (11,10,9); its depth-three output is `3,3,3,0,3,3,0,0,0,0,0`. Compare the positive-only cap-7 depth-three maximum of six in the separate census. Already the cap-2 depth-3 and depth-4 wheel bounds (2,1) are unconditional equalities, both attained on 97–113.

## Reproducibility and scope

The exact prefix tree stores the d+1 entries of its right edge and one starting-residue mask per test prime. After each append the new diagonal value and the new site are tested, so an invalid prefix cannot later recover. When a branch is pruned by the node budget the result is not an upper bound. On each completed search the maximal word is tested against any additional prime at most the number of sites; higher primes cannot be obstructed. Pruning uses neither a model for prime independence nor an assumption on the chronological prime rank. This remains a fixed-depth, fixed-cap result.

```js
function run(H,d,W,lim=4000000,depthCap=130){
 const P=W, R=P.map(p=>2**p-2), a=[], counts=[], leaves=[];let n=0,max=0,stop=false;
 function step(s,M){
  const len=a.length, j=len-d;
  if(j>0){counts[j]=(counts[j]||0)+1;if(j>max){max=j;leaves.length=0;}if(j===max&&leaves.length<100)leaves.push(a.map(r=>r[0]));}
  if(++n>lim||len>=depthCap){stop=true;return;}
  for(let x=1;x<=H;x++){
   const b=[x];for(let k=0;k<d&&k<len;k++)b.push(Math.abs(b[k]-a[len-1][k]));
   if(len>=d&&b[d]%3)continue;
   const t=s+2*x,K=M.map((m,k)=>m&~(1<<((P[k]-t%P[k])%P[k])));
   if(!K.every(Boolean))continue;
   a.push(b);step(t,K);a.pop();if(stop)return;
  }
 }
 step(0,R);return {H,d,n,max,stop,terms:counts[max]??0,w:leaves[0],all:leaves,tail:counts.slice(-5)};
}
const P=[3,5,7,11,13,17,19,23,29,31];
const Q=[];for(const H of [2,3,4,5,6,7])for(const d of [3,4,5]){const r=run(H,d,P);Q.push(r);console.log(JSON.stringify(r));}
for(const r of Q.filter(r=>!r.stop&&r.max>0))for(const w of r.all){const V=[0];for(const g of w)V.push(V.at(-1)+2*g);for(let p=3;p<=V.length;p+=2){let ok=true;for(let q=2;q*q<=p;q++)if(! (p%q))ok=false;if(ok&&new Set(V.map(x=>x%p)).size===p)throw Error("not admissible");}}
const eq=Q.filter(r=>r.H===5).map(r=>r.all.map(w=>w.join(",")).sort().join(";"));
if(eq[0]!==eq[1]||eq[1]!==eq[2])throw Error("champion sets");
```

The actual-prime scan needs only a rolling prior right edge and lengths of the currently divisible streaks. The latest oversized gap limits each streak by the same subtract-depth rule as in the positive-only census.

```js
const X=200000000, MAX=5, LO=31, PR=[], f=new Uint8Array(Math.floor(Math.sqrt(X))+1);
for(let p=3;p<f.length;p+=2)if(!f[p]){PR.push(p);for(let i=p*p;i<f.length;i+=2*p)f[i]=1;}
const N=1<<19, mask=new Uint8Array(N), ring=new Uint32Array(256), E=new Uint16Array(MAX+1), streak=new Uint32Array(MAX+1), bad=new Int32Array(8).fill(-1);
const B=Array.from({length:8},()=>Array.from({length:MAX+1},()=>[0,0,0]));
let prev=0,gix=-1,pr=0;
for(let lo=3;lo<=X;lo+=2*N){let m=Math.min(N,1+Math.floor((X-lo)/2));mask.fill(0);
for(const p of PR){if(p*p>lo+2*(m-1))break;let x=Math.max(p*p,Math.ceil(lo/p)*p);if(!(x&1))x+=p;for(let i=(x-lo)>>1;i<m;i+=p)mask[i]=1;}
for(let i=0;i<m;i++)if(!mask[i]){const p=lo+2*i;pr++;if(prev<=LO){prev=p;continue;}
 const g=(p-prev)/2;prev=p;gix++;ring[gix&255]=p;
 for(let h=2;h<=7;h++)if(g>h)bad[h]=gix;
 let a=g;for(let d=0;d<=MAX;d++){const old=E[d];E[d]=a;if(d>=3&&gix>=d){
  if(a%3===0){streak[d]++;for(let h=2;h<=7;h++){const n=Math.min(streak[d],gix-bad[h]-d);
   if(n>B[h][d][0])B[h][d]=[n,n+d>gix?37:ring[(gix-n-d)&255],p];
  }}else streak[d]=0;
 }a=Math.abs(a-old);}
}}
console.log(JSON.stringify({X,pr,B:B.slice(2).map(b=>b.slice(3))}));
```
