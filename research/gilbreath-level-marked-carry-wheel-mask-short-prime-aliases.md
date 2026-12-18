# Genuine prime-window aliases separated by level-marked borrows

A borrow means a right parent strictly smaller than its left parent in the absolute-difference triangle. For each pair below the two genuine consecutive-prime half-gap tapes agree in their endpoint gaps, total span, every gap modulo 8, and their full occupied cumulative residue masks at the stated primes. Their parity triangles therefore agree as well.

| Start | Half-gaps | Wheel mask primes | Borrows by row | Apex |
|---:|---|---|---|---:|
| 12659 | 6,9,4,3 | 3,5,7 | 2,1,0 | 2 |
| 17669 | 6,1,12,3 | 3,5,7 | 2,1,1 | 4 |
| 155009 | 4,5,10,11,6,1 | 3,5,7,11,13 | 2,1,1,0,0 | 4 |
| 281849 | 4,5,10,3,14,1 | 3,5,7,11,13 | 2,0,2,0,0 | 0 |

Pair one separates by the total count, 3 versus 4. Pair two has total 4 on each side, so this extra count alone still cannot read the apex. The second row's count separates it. Neither pair concerns the leading column starting at 2.

```js
const X=[[12659,[6,9,4,3]],[17669,[6,1,12,3]],[155009,[4,5,10,11,6,1]],[281849,[4,5,10,3,14,1]]];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function data(s,w,P){
 const S=[s];for(const h of w)S.push(S.at(-1)+2*h);
 const Q=[];for(let n=s;n<=S.at(-1);n++)if(prime(n))Q.push(n);
 if(String(Q)!==String(S))throw Error("primes");
 let a=w.slice(),B=[];
 while(a.length>1){let b=0;a=a.slice(1).map((x,i)=>{b+=Number(x<a[i]);return Math.abs(x-a[i]);});B.push(b);}
 const M=P.map(p=>{let x=0,m=1;for(const h of w){x=(x+h)%p;m|=1<<x;}return m;});
 return {key:[w[0],w.at(-1),S.at(-1)-s,w.map(x=>x%8).join(),M.join()].join("|"),B,A:a[0]};
}
const out=X.map((x,i)=>data(...x,i<2?[3,5,7]:[3,5,7,11,13]));
if(out[0].key!==out[1].key||out[2].key!==out[3].key)throw Error("mark");
if(String(out.map(x=>x.B.join(":")))!=="2:1:0,2:1:1,2:1:1:0:0,2:0:2:0:0"||
 String(out.map(x=>x.A))!=="2,4,4,0")throw Error("fold");
```
