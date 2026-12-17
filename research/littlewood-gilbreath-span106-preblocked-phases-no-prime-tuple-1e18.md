# No span-106 first-drop tuple through 10^18 in any minimally preblocked phase

The [minimum-span classification](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) gives six actual site sets to test at full span 106. The [all-phase census through 10^10](https://github.com/eliottcassidy2000/math/blob/119dd4c7b93ddc49cc48adb2cb60aea78a7d07ac/research/gilbreath-minimal-span-tapes-prime-realization-through-ten-billion.md) found no consecutive-prime realization. Here I check a smaller, exactly defined set of phases to a much higher height: **every starting residue at the least wheel cutoff that already makes all unmarked sites composite and avoids divisibility at all marked sites**.

For the six increasing offset words below, the least upper primes of such wheels are 37,37,37,31,37,31. There are 14,44,93,4,22,2 complete-cover starting classes at those cutoffs. The scan of all of them through endpoint **10^18** tests 53,229,216 start/tape pairs. After marking divisibility through 997, 10,011 pairs survive, but none has all marked sites passing the base-two strong probable-prime test. That last test is only used as a one-sided compositeness certificate; no probable prime is reported as prime.

| Tape | Complete-cover classes at its cutoff | Starts tested | Survive through 997 |
|---:|---:|---:|---:|
| 1 | 14 | 1886604 | 939 |
| 2 | 44 | 5929333 | 1427 |
| 3 | 93 | 12532451 | 3045 |
| 4 | 4 | 19944108 | 1494 |
| 5 | 22 | 2964667 | 1488 |
| 6 | 2 | 9972053 | 1618 |

This does **not** rule out configurations above 10^10 in other, untested starting phases: intervening sites there could be composite using larger prime factors. It also does not compare longer spans. For the covered phases all starts exceed 997, so a sieve hit on a marked site is genuine compositeness.

## Exact replay

For each small prime retain only local starting residues avoiding every marked slot, and group them by the unmarked positions they cover. The memoized decision checks whether the remaining primes can cover all surviving positions; the residue recursion lists every successful CRT class, without losing a class whose mask coincides with another. Since these six patterns are all even-offset prime words, only unlisted even offsets have to be preblocked for large odd starts. At the height scan, each class has progression s=r+Mj. A new sieve prime p assigns one arithmetic progression of j to each forbidden marked residue, found by the inverse of M modulo p. This is the same step-size arithmetic as the [cap-ten parity-run sieve](https://github.com/eliottcassidy2000/math/blob/cb524323c8c0b3c266902185b12387556bfbcc7f/research/gilbreath-fold39-cap-ten-trillion-billion-billion-sieve.md), but the start classes here enforce actual consecutive spacing if the marked sites are prime.

```js
const V=[[0,4,12,30,40,46,60,64,72,82,100,106],[0,4,12,30,40,46,52,60,64,72,82,100,106],[0,4,12,30,40,46,54,60,64,72,82,100,106],[0,4,12,30,40,46,52,54,60,64,72,82,100,106],[0,4,12,22,40,46,60,64,72,90,100,106],[0,4,12,22,40,46,54,60,64,72,90,100,106]],P=[2,3,5,7,11,13,17,19,23,29,31,37];
const phases=function phases(v,max){
 const U=Array.from({length:54},(_,i)=>2*i).filter(z=>!v.includes(z));const A=(1n<<BigInt(U.length))-1n;
 const B=P.filter(p=>p<=max).map(p=>{const M=new Map();for(let r=0;r<p;r++)if(v.every(z=>(z+r)%p)){const w=U.reduce((m,x,i)=>m|((x+r)%p?0n:1n<<BigInt(i)),0n),y=M.get(w)??[];y.push(BigInt(r));M.set(w,y);}return [BigInt(p),[...M]];});
 const T=Array(B.length+1).fill(0n),mem=B.map(()=>new Map()),out=[];
 for(let i=B.length-1;i>=0;i--)T[i]=B[i][1].reduce((m,z)=>m|z[0],T[i+1]);
 function exists(i,K){if(!K)return true;if(K&~T[i])return false;if(mem[i].has(K))return mem[i].get(K);const r=B[i][1].some(([m,v])=>exists(i+1,K&~m));mem[i].set(K,r);return r;}
 let Mod=1n;for(const [p] of B)Mod*=p;
 function go(i,M,r,K){if(!exists(i,K))return;if(i===B.length){out.push(r.toString());return;}const [p,o]=B[i];let k=1n;while(M*k%p!==1n)k++;for(const [m,a]of o)if(exists(i+1,K&~m))for(const t of a)go(i+1,M*p,r+M*((((t-r)%p+p)*k)%p),K&~m);}
 go(0,1n,0n,A);return {m:Mod.toString(),R:out};
};
const R=V.map((v,i)=>phases(v,[3,5].includes(i)?31:37));
if(R.map(x=>x.R.length).join()!=="14,44,93,4,22,2" ||
 V.some((v,i)=>phases(v,[3,5].includes(i)?29:31).R.length))throw Error("phases");
const run=(X,V,R)=>{
 const P=[];for(let p=2;p<=997;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
 function strong(n,a){let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}let y=1n;for(;d;d>>=1n,a=a*a%n)if(d&1n)y=y*a%n;
 if(y===1n||y===n-1n)return true;while(--s>0){y=y*y%n;if(y===n-1n)return true;}return false;}
 return V.map((v,j)=>{
 const M=BigInt(R[j].m),phases=R[j].R.map(BigInt),Ptest=P.filter(p=>M%BigInt(p));
 const W=Ptest.map(p=>{let k=1;const m=Number(M%BigInt(p));while(m*k%p!==1)k++;return [p,k,[...new Set(v.map(z=>(p-z%p)%p))]];});
 let count=0,sieved=0,first=null;const rem=[];
 for(const r of phases){const n=Number((X-106n-r)/M)+1;if(n<=0)continue;count+=n;const F=new Uint8Array(n);
 for(const [p,k,Z] of W){const h=Number(r%BigInt(p));for(const z of Z)for(let i=(z-h+p)*k%p;i<n;i+=p)F[i]=1;}
 for(let i=0;i<n;i++)if(!F[i]){sieved++;const s=r+BigInt(i)*M;first=first===null||s<first?s:first;
 if(v.every(z=>strong(s+BigInt(z),2n)))rem.push(String(s));}}
 return {count,sieved,first:first===null?null:String(first),rem};
 });
};
const q=run(10n**18n,V,R);
if(JSON.stringify(q)!=='[{"count":1886604,"sieved":939,"first":"499411668972367","rem":[]},{"count":5929333,"sieved":1427,"first":"291247703649757","rem":[]},{"count":12532451,"sieved":3045,"first":"624007361430307","rem":[]},{"count":19944108,"sieved":1494,"first":"784161646681267","rem":[]},{"count":2964667,"sieved":1488,"first":"173336869085377","rem":[]},{"count":9972053,"sieved":1618,"first":"228033528218647","rem":[]}]')throw Error("height scan");
console.log(q);
```

This is a finite exclusion under the named CRT phases, not an answer at the leading Gilbreath wall.
