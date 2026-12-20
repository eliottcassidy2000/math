# The depth-eight ternary slot (4,2) also switches at global span 54

**Exact on consecutive primes.** The globally least span for an isolated change at ternary first-carry slot (4,2), with all ten mod-9 prime marks and the lower ledgers fixed, is **54**. [Cauchy's updated pair](https://github.com/eliottcassidy2000/math/blob/fa11686ab413434ea59460e360d49519a17e6248/research/cauchy-gilbreath-ternary-carry-span-fifty-eight-eight-slots.md) gave 56. [Neményi's global lower bound](https://github.com/eliottcassidy2000/math/blob/128542231efa6f1d2cc17b16444e1fca71ccefe7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md) excludes every span below 54 for every slot. Targeting a minimal wheel shape yields actual attainment for (4,2), distinct from Neményi's sharp (4,1) pair. See the [all-precision fold atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md) for the readout distinction.

| Start | All relative prime offsets | L | S0 | S1 | Apex |
|---:|---|---:|---:|---:|---:|
| 16837366517 | 0, 2, 6, 12, 14, 24, 26, 30, 32, 54 | 366 | -181 | 0 | 4 |
| 6362568467 | 0, 2, 6, 12, 14, 24, 26, 30, 50, 54 | 285 | -145 | 1 | 1 |

Both starts are 8 mod 9. Their common prime marks are (8,1,5,2,4,5,7,2,4,8), and (L mod 9,S0 mod 9)=(6,8). After alignment, the only changed position is the penultimate prime: offset 32 becomes 50. In row-major order the folded residues change from (2,0,0,0,0,0,0,0,1) to (2,0,0,0,0,0,0,0,0); the last slot is (4,2). The apices are 4 and 1. Both lists are checked by trial division at all odd sites, not only at the ten reported primes.

## Replay
```js
const make=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v};
const C=Array.from({length:9},(_,n)=>Array.from({length:n+1},(_,i)=>(-1)**(n-i)*make(n,i)));
const mod=(x,n)=>(x%n+n)%n;
function score(A){
 let a=A.slice(1).map((x,i)=>(x-A[i])/2); const L=a.reduce((s,x,i)=>s+x*C[8][i],0);
 let S=0,T=0,M=[];
 for(let m=7;m>=0;m--)for(let i=0;i<=m;i++){
  const d=a[i+1]-a[i],f=Math.max(0,-d),c=C[m][i];a[i]=Math.abs(d);
  if(c%3)S+=c*f;else{T+=c/3*f;M.push(f%3);}
 }
 return {L,S,T,M,apex:a[0],key:A.map(x=>x%9).join()+'/'+mod(L,9)+'/'+mod(S,9)}
}
const V=[[16837366517,[0,2,6,12,14,24,26,30,32,54]],[6362568467,[0,2,6,12,14,24,26,30,50,54]]];
function prime(n){
 if(n===2)return true;
 if(n<2||n%2===0)return false;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
const s=[];
for(const [p,A] of V){
 const seen=Array.from({length:28},(_,i)=>2*i).filter(x=>prime(p+x));
 if(seen.join()!==A.join())throw Error('consecutive');
 if(A.map(x=>(p+x)%9).join()!=='8,1,5,2,4,5,7,2,4,8')throw Error('marks');
 s.push(score(A));
}
if(s[0].key!==s[1].key||s[0].apex!==4||s[1].apex!==1)throw Error('key');
if(s[0].M.map((x,i)=>x!==s[1].M[i]?i:-1).filter(x=>x>=0).join()!=='8')throw Error('slot');
```
The targeted scan is only how the witnesses were found. The lower bound is the separate global shape certificate. This is an interior-prime result, not a left-wall counterexample.
