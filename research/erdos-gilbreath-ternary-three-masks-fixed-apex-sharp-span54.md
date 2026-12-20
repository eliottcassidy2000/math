# Three ternary carry vectors with the same exact apex: sharp span 54

Three actual consecutive-prime windows share the mod-9 prime word, both lower ledger residues, and the exact integer half-gap apex **1**, yet have three different nine-slot ternary carry vectors. The global minimum common span for such a triple is **54**.

| First prime | Complete relative prime offsets | Carry trits (row-major) |
|---:|---|---|
| 2,282,338,559 | 0,2,8,12,14,20,42,44,50,54 | 1,1,0,0,0,2,1,0,0 |
| 6,412,074,959 | 0,2,8,12,14,38,42,44,50,54 | 1,1,0,0,0,0,1,0,1 |
| 7,023,749,069 | 0,2,8,30,32,38,42,44,50,54 | 1,1,0,2,0,0,0,0,0 |

The shared mod-9 prime marks are (2,4,1,5,7,4,8,1,7,2) and the lower residues (L,S0)=(0,2) modulo 9. This complements the [span-80 full isolated trit](https://github.com/eliottcassidy2000/abstract-structures/blob/be9042ea5c58e39685c47260d668c085e0018229/abstract-concepts/gilbreath-full-isolated-ternary-trit-actual-span80.md), whose apices must differ rather than agree, and the [span-64 full output fiber](https://github.com/eliottcassidy2000/math/blob/e1260c42a57fa7de94eab413e4c68d3c65dd64ac/research/lagrange-gilbreath-ternary-all-apex-residues-global-span64.md). Here multiple carry coordinates can change jointly, but none of the exact output data reveals which vector occurred.

The wheel excludes every smaller even span after checking the exceptional small starts. At 54 there are precisely four qualifying shape keys and each has exactly three different vectors, all with apex 1. The code checks these facts independently of the prime search and trial-divides every site in the three listed intervals. Start 2 has odd span and cannot participate with any all-odd window.

```js
function ledger(A){
let row=A.slice(1).map((x,i)=>x-A[i]),L=row.reduce((s,x,i)=>s+x*[1,-8,28,-56,70,-56,28,-8,1][i],0),S0=0,S1=0,C=[],K=0,base=1;
for(let n=7;n>=0;n--)for(let j=0,c=1;j<=n;j++){let d=row[j+1]-row[j], f=Math.max(0,-d),a=(-1)**(n-j)*c;row[j]=Math.abs(d);if(c%3)S0+=a*f;else {S1+=(a/3)*f;C.push(f%3);K+=base*(f%3);base*=3;}c=c*(n-j)/(j+1);}
return [L,S0,S1,K,row[0],C];
}
const [P,V]=[[2282338559,6412074959,7023749069],[[0,2,8,12,14,20,42,44,50,54],[0,2,8,12,14,38,42,44,50,54],[0,2,8,30,32,38,42,44,50,54]]];
const mod=x=>(x%9+9)%9;
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
for(let i=0;i<3;i++){
 const p=P[i], A=Array.from({length:55},(_,j)=>j).filter(j=>prime(p+j)), z=ledger(A.map(x=>x/2));
 if(String(A)!==String(V[i])||String(A.map(x=>mod(p+x)))!=="2,4,1,5,7,4,8,1,7,2")throw Error('prime interval');
 if(String([mod(z[0]),mod(z[1]),z[3],z[4]])!=="0,2,"+[1219,7294,58][i]+",1")throw Error('ledger');
}
const ex=new Map();
for(const p of [2,3,5,7]){
 let A=[];for(let j=0;A.length<10;j++)if(prime(p+j))A.push(j);
 if(p===2){if(A[9]%2!==1)throw Error('exception');continue;}
 ex.set(A[9]/2,A.slice(1,9).reduce((k,v)=>k*9+(v/2)%9,0));
}
if(ex.size!==3)throw Error('exception grouping');
for(let h=9;h<=27;h++){
 const A=[0],M=new Map();
 function walk(j,a,b,c,k){
  if(A.length===9){
   if(ex.get(h)===k)throw Error('matching exceptional mark');
   A.push(h);const [L,S0,S1,K,apex]=ledger(A);A.pop();
   const key=(k*81+mod(L)*9+mod(S0))*128+apex;
   let v=M.get(key);if(!v)M.set(key,v=new Set());v.add(K);return;
  }
  for(let i=j;i<=h-(9-A.length);i++){
   const x=a|(1<<(i%3)),y=b|(1<<(i%5)),z=c|(1<<(i%7));
   if(x===7||y===31||z===127)continue;
   A.push(i);walk(i+1,x,y,z,k*9+i%9);A.pop();
  }
 }
 walk(1,1|1<<(h%3),1|1<<(h%5),1|1<<(h%7),0);
 const large=[...M].filter(([k,v])=>v.size>=3);
 if(large.length!==(h===27?4:0)||large.some(([k,v])=>v.size!==3||k%128!==1))throw Error('span '+h);
}
```

This is an ambiguity inside the array, not a left-wall counterexample to Gilbreath.
