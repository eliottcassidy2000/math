# Ternary fold (4,2) also attains the global span 54

[Cauchy's span-56 pair](https://github.com/eliottcassidy2000/math/blob/fa11686ab413434ea59460e360d49519a17e6248/research/cauchy-gilbreath-ternary-carry-span-fifty-eight-eight-slots.md) left a two-unit gap for the isolated depth-eight ternary fold (4,2). The two prime starts **16,837,366,517** and **6,362,568,467** close it, with all mod-9 prime marks and both lower ledgers fixed. Their full relative prime offsets are
```text
0,2,6,12,14,24,26,30,32,54
0,2,6,12,14,24,26,30,50,54
```
Only the ninth trit changes (1 to 0). The apices are **4 and 1**. The first eight named trits agree. In the aligned window only 32 moves to 50. The universal [Neményi lower bound 54](https://github.com/eliottcassidy2000/math/blob/128542231efa6f1d2cc17b16444e1fca71ccefe7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md) applies since exactly one trit switches and its weight is a nonzero multiple of 3 modulo 9. Thus (4,1) and (4,2) both attain 54; these witnesses are on different keys. The target shape is one of the three marked in Cauchy's shape census.

```js
function ledger(A){
let row=A.slice(1).map((x,i)=>x-A[i]),L=row.reduce((s,x,i)=>s+x*[1,-8,28,-56,70,-56,28,-8,1][i],0),S0=0,S1=0,C=[],K=0,base=1;
for(let n=7;n>=0;n--)for(let j=0,c=1;j<=n;j++){let d=row[j+1]-row[j], f=Math.max(0,-d),a=(-1)**(n-j)*c;row[j]=Math.abs(d);if(c%3)S0+=a*f;else {S1+=(a/3)*f;C.push(f%3);K+=base*(f%3);base*=3;}c=c*(n-j)/(j+1);}
return [L,S0,S1,K,row[0],C];
}
const [p,q,A,B]=[16837366517,6362568467,[0,2,6,12,14,24,26,30,32,54],[0,2,6,12,14,24,26,30,50,54]];
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
for(const [s,X] of [[p,A],[q,B]]){
 const a=Array.from({length:55},(_,i)=>i).filter(i=>prime(s+i));
 if(String(a)!==String(X))throw Error('prime interval');
}
const mod=x=>(x%9+9)%9;
const a=ledger(A.map(x=>x/2)),b=ledger(B.map(x=>x/2));
if(String(A.map(x=>mod(p+x)))!==String(B.map(x=>mod(q+x))))throw Error('marks');
if(mod(a[0])!==mod(b[0])||mod(a[1])!==mod(b[1]))throw Error('lower ledger');
if(String(a[5].flatMap((x,j)=>x===b[5][j]?[]:[j]))!=='8'||a[4]===b[4])throw Error('slot');
```

Interior windows only; this is not a left-wall counterexample or a proof of Gilbreath's conjecture.
