# Five literal shared gaps, including a sharp four-step alternating witness

Continues [the first four-step match and six-output law](https://github.com/eliottcassidy2000/math/blob/256e29e7336ca885bf43a9d8c4bb49d4c028d016/research/gilbreath-hard-pair-four-literal-appends-and-six-output.md) and [Euler’s first two and three](https://github.com/eliottcassidy2000/math/blob/9f792f66b2e72fc6f2f01d08fc4741e69be3abf3/research/gilbreath-hard-pair-literal-two-and-three-step-witnesses.md). The targeted tuple sieve through 10¹¹ old starts found **1,183** occurrences of A and **1,474** of B. There are **47** pairs matching at least four actual continuations, **5** matching five, and **none** matching six within this cutoff.

The first literal five-step match, ordered by the larger endpoint of its matching portion, is **A at 28,799,042,801** and **B at 1,630,318,357**. They share **(8,6,6,1,8)** and then split into 7 and 19. The sixth far-end echo would necessarily be **5 versus 3** if the pair shared any sixth probe. The actual sixth probes differ, so this pair does not realize a common distinguishing drive.

Verified consecutive primes through the first split:
```
A: 28799042801,28799042803,28799042807,28799042809,28799042813,
   28799042819,28799042821,28799042837,28799042849,28799042861,
   28799042863,28799042879,28799042893
B: 1630318357,1630318363,1630318367,1630318369,1630318373,
   1630318379,1630318381,1630318397,1630318409,1630318421,
   1630318423,1630318439,1630318477
```

There is also exactly **one** odd-first alternating length-four match in this bank: **(3,12,9,2)** at A start **7,219,975,571** and B start **30,106,524,577**. Their fifth half-gaps are 22 and 10. The old pinned three-step result is still sharp for its nonmovable class; this example has a different relative shift. There are two even-first alternating length-four matches and no alternating length-five matches in the range. These are end-bounded finite data, not a claim about prime behavior beyond the scan.

## Replay

The starting-site wheel is exact above 199. Additional small-prime tests and the single-base strong compositeness screen only reject proved composites; all survivors and all consecutive windows are checked by full trial division through their square roots.

```js
const N=100_000_000_000, A=[0,2,6,8,12,18,20], B=[0,6,10,12,16,22,24];
const mark=new Uint8Array(Math.ceil(Math.sqrt(N+10000))+1), primes=[];
for(let p=2;p<mark.length;p++)if(!mark[p]){primes.push(p);for(let x=p*p;x<mark.length;x+=p)mark[x]=1;}
function trial(n){if(n<2)return false;for(const p of primes){if(p*p>n)return true;if(n%p===0)return n===p;}throw Error("trial bound");}
function screen(n){
 if(n<2)return false;
 for(const p of [2,3,5,7,11,13,17,19,23,29,31])if(n%p===0)return n===p;
 const N=BigInt(n);let d=N-1n,r=0;while((d&1n)===0n){d>>=1n;r++;}
 for(const a0 of [2n]){let a=a0,u=1n,k=d;while(k){if(k&1n)u=u*a%N;a=a*a%N;k>>=1n;}
 if(u===1n||u===N-1n)continue;let yes=false;for(let j=1;j<r;j++){u=u*u%N;if(u===N-1n){yes=true;break;}}if(!yes)return false;}
 return true; // only a rejection screen, all survivors verified by trial division
}
function occurrences(S){
 const H=[],m=223092870;
 let residues=[1],M=2;for(const p of [3,5,7,11,13,17,19,23]){
   const r=[];for(const a of residues)for(let j=0;j<p;j++){const b=a+j*M;if(S.every(x=>(b+x)%p))r.push(b);}
   residues=r;M*=p;
 }
 if(M!==m)throw Error("wheel");
 const filters=primes.filter(p=>p>=29&&p<=199).map(p=>[p,Array.from({length:p},(_,a)=>S.every(x=>(a+x)%p))]);
 const pts=new Set(S), mid=Array.from({length:S.at(-1)/2+1},(_,i)=>2*i).filter(x=>!pts.has(x));
 function test(s,small=false){
   if(!small&&filters.some(([p,w])=>!w[s%p]))return;
   if(!S.every(x=>screen(s+x))||!S.every(x=>trial(s+x)))return;
   if(mid.some(x=>screen(s+x)&&trial(s+x)))return;
   const tail=[], endpoints=[];
   let p=s+S.at(-1);for(let j=0;j<12;j++){let x=p+2;while(!(screen(x)&&trial(x)))x+=2;tail.push((x-p)/2);endpoints.push(x);p=x;}
   H.push({s,tail,endpoints});
 }
 for(let s=3;s<=199;s+=2)test(s,true);
 for(const a of residues)for(let s=a;s<=N;s+=m)if(s>199)test(s);
 return H.sort((a,b)=>a.s-b.s);
}
const U=occurrences(A),V=occurrences(B),best={},counts={};
for(const a of U)for(const b of V){
 let k=0;while(k<a.tail.length&&a.tail[k]===b.tail[k])k++;
 const alt=a.tail.slice(0,k).every((v,i)=>v%2===1-i%2);
 for(let j=1;j<=k;j++){const n=Math.max(a.endpoints[j-1],b.endpoints[j-1]);const w=a.tail.slice(0,j);const x={a:a.s,b:b.s,w,n,next:[a.tail[j],b.tail[j]]};for(const kind of ["any",...(w.every((v,i)=>v%2===1-i%2)?["oddFirst"]:[]),...(w.every((v,i)=>v%2===i%2)?["evenFirst"]:[])]){const key=kind+":"+j;counts[key]=(counts[key]||0)+1;if(!best[key]||n<best[key].n)best[key]=x;}}
}
const pairs=[];for(const a of U)for(const b of V){let k=0;while(k<a.tail.length&&a.tail[k]===b.tail[k])k++;if(k>=4)pairs.push({a:a.s,b:b.s,w:a.tail.slice(0,k),end:Math.max(a.endpoints[k-1],b.endpoints[k-1]),next:[a.tail[k],b.tail[k]]});}
const out={N,number:[U.length,V.length],best,counts,pairs};if(U.length!==1183||V.length!==1474||counts["any:4"]!==47||counts["any:5"]!==5||counts["any:6"]||counts["oddFirst:4"]!==1||best["any:5"].a!==28799042801)throw Error("census");
console.log({...out,pairs:pairs.filter(x=>x.w.length>4)});

```
