# Fixed-base period-240 Brier robustness frontier: 26 → 31 → 32

Following [Euler's six masks for the 19-guard optimum](https://github.com/eliottcassidy2000/math/blob/e0a10ce1130c9465932f418ef9196890e2e20a0a/research/euler-brier240-joint-erasure-six-masks.md), let J count the exponent phases with two distinct covering primes on *each* sign. A bank must still cover every one of the 480 signed cells ordinarily. The fifteen old phases are fixed when retained, and the six new primes may each take any of their phases.

| Total guards | Maximum J | Number of assignments attaining it |
| ---: | ---: | ---: |
| 19 | 26 | 16 |
| 20 | 31 | 16 |
| 21 | 32 | 2,360 |

Thus a twentieth guard buys five jointly protected phases, but a twenty-first buys only one. The optimal twentieth guard is **the same 61681 that was redundant for ordinary coverage**. Keeping all six new primes and replacing 61681 does much worse: 27. In fact among the fifteen possible old deletions with six new primes, only deleting 61681 gives any valid ordinary cover.

## Exhaustion and one explicit maximizing progression

The [19-guard classification](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) rules out fewer guards, needs at least five new primes and gives the 19-row count together with Euler's masks. At size 20 there are two possibilities: all fifteen old with five new, or one old omitted and all six new. At size 21 there is only the full bank.

To enumerate each case, retain the uncovered signed cells. One cell fixes the unique phase of any particular unused prime that could hit it. Branch on each such prime and fix its phase; when no hole remains, enumerate arbitrary phases of the remaining unused primes. Deduplicate completed vectors. This is exhaustive: any valid extension must hit the chosen cell with one of those unused primes. No protection optimization is used to prune. The resulting counts are:

- 20, all old and no order-80 prime: 8 valid, each with 29 protected phases.
- 20, all old and omit either one of the two order-240 primes: 8 valid each, all with 31 protected phases.
- 20, six new and omit 61681: 4,456 valid, with histogram 24:32, 25:168, 26:1808, 27:2448.
- 21, full bank: 4,504 valid, with histogram 28:48, 29:48, 30:168, 31:1880, 32:2360.

For the best 20-guard class with smallest odd representative, keep all old guards and assign minus phases (7,15,47,78,198,omitted) in new-prime order (257,97,673,4278255361,394783681,46908728641). The CRT progression is
```
k = 177932459418815542920864458797208966016165545450752182560143
M = 5022084704960697606878173448307529359537060994707845488267170
```
Its 31 phases are
```
7,15,25,35,38,47,51,55,75,85,87,95,103,111,115,118,127,135,145,151,155,167,171,175,195,199,205,207,215,231,235
```
The least positive representative exceeds every selected prime, so the divisibility statements give proper divisors. These optima are for this fixed base and prime menu only. They do not claim unrestricted Brier robustness.

## Exact replay

```js
const R=(()=>{

const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],N=240;
const p=[257,97,673,4278255361,394783681,46908728641],D=[16,48,48,80,240,240];
const m=(d,r,s)=>{const a=[];for(let e=0;e<N;e++){if(e%d===r)a.push(e);if(e%d===s)a.push(e+N);}return a;};
const om=old.map(([p,d,r,s])=>m(d,r,s)),nm=D.map(d=>Array.from({length:d},(_,r)=>m(d,r,(r+d/2)%d)));

function inv(a,m){let r=a,s=m,u=1n,v=0n;while(s){const q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return (u%m+m)%m;}
function pow(a,b,m){let r=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)r=r*a%m;return r;}
function point(R,omit){
 let Q=old.filter((_,j)=>j!==omit).concat(Array.from(R).flatMap((r,i)=>r>=0?[[p[i],D[i],r,(r+D[i]/2)%D[i]]]:[])), k=1n,M=2n;
 for(const [pp,d,r,s] of Q){const m=BigInt(pp),z=r===null?m-inv(pow(2n,BigInt(s),m),m):inv(pow(2n,BigInt(r),m),m);const h=(((z-k)*inv(M%m,m))%m+m)%m;k+=M*h;M*=m;}
 return [k,M];
}
function run(omit, skip){
 const M=skip<0?63:63^(1<<skip),base=new Uint8Array(480);
 for(let i=0;i<15;i++)if(i!==omit)for(let e of om[i])base[e]++;
 const holes=[];for(let e=0;e<480;e++)if(!base[e])holes.push(e);
 const opts=holes.map(e=>D.flatMap((d,i)=>M>>i&1?[[i,e<N?e%d:((e-N)%d+d/2)%d,0n]]:[]));
 let active=0n;for(let i=0;i<holes.length;i++)active|=1n<<BigInt(i);
 const bs=nm.map(L=>L.map(a=>a.reduce((z,e)=>{let k=holes.indexOf(e);return k<0?z:z|(1n<<BigInt(k));},0n)));
 for(const Z of opts)for(const a of Z)a[2]=bs[a[0]][a[1]];
 const R=new Int16Array(6).fill(-1),sets=new Set();let best=-1,bestR=null,bestCount=0,count=0,score={},kmin=null,Mmin=null,Jmin=null;
 function eval1(){
  const key=R.join();if(sets.has(key))return;sets.add(key);
  const c=base.slice();for(let i=0;i<6;i++)if(R[i]>=0)for(const e of nm[i][R[i]])c[e]++;
  let j=0;for(let e=0;e<N;e++){if(!c[e]||!c[e+N])throw Error("bad");j+=+(c[e]>=2&&c[e+N]>=2);}
  count++;score[j]=(score[j]??0)+1;
  if(j>best){best=j;bestCount=0;kmin=null;}
  if(j===best){bestCount++;const [k,M]=point(R,omit);if(kmin===null||k<kmin){kmin=k;Mmin=M;bestR=Array.from(R);Jmin=Array.from({length:N},(_,e)=>e).filter(e=>c[e]>=2&&c[e+N]>=2);}}
 }
 function fill(uu){if(!uu){eval1();return;}const i=31-Math.clz32(uu&-uu);
    for(let r=0;r<D[i];r++){R[i]=r;fill(uu^(1<<i));}R[i]=-1;
 }
 function go(h,uu){if(!h){fill(uu);return;}let Z=null,n=7,HH=h;
  for(let j=0;HH;HH>>=1n,j++)if(HH&1n){const Q=opts[j].filter(([i])=>uu>>i&1);if(Q.length<n){Z=Q;n=Q.length;}if(!n)return;}
  for(const [i,r,b] of Z){R[i]=r;go(h&~b,uu^(1<<i));R[i]=-1;}
 }
 go(active,M);return {omit:old[omit]?.[0]??0,skip:p[skip]??0,best,bestR,bestCount,count,score,min:kmin===null?null:[String(kmin),String(Mmin)],Jmin};
}
const A=[run(-1,-1)];for(let i=0;i<15;i++)A.push(run(i,-1));for(let i=0;i<6;i++)A.push(run(-1,i));
return A;
})();
const live=R.filter(x=>x.count);
const want=[[0,0,32,2360,4504],[61681,0,27,2448,4456],[0,4278255361,29,8,8],[0,394783681,31,8,8],[0,46908728641,31,8,8]];
if(JSON.stringify(live.map(x=>[x.omit,x.skip,x.best,x.bestCount,x.count]))!==JSON.stringify(want))throw Error("frontier");
console.log(live);
```
