# The ninth ternary carry slot switches at sharp span 66

[Cauchy's census](https://github.com/eliottcassidy2000/math/blob/a5dd349bc66edeac2f16a4483038ca67d01c63e6/research/cauchy-gilbreath-ternary-carry-span-fifty-eight-eight-slots.md) isolated eight of the nine depth-eight one-carry fold residues among consecutive primes, leaving (0,5). This last slot occurs at **global minimum span 66**, with starts **137,943,347** and **4,896,226,877**. The minimum over *any* slot remains [Neményi's 54](https://github.com/eliottcassidy2000/math/blob/128542231efa6f1d2cc17b16444e1fca71ccefe7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md).

The full relative prime offsets are respectively
```text
0,2,6,12,14,20,24,26,36,66
0,2,6,12,14,20,24,44,54,66
```
They share mod-9 prime marks (5,7,2,8,1,7,2,4,5,8) and lower residues (L,S0)=(6,0) mod 9. Their nine one-carry trits are (2,1,0,0,0,0,0,0,0) and (2,0,0,0,0,0,0,0,0); the apices are 0 and 3. This finishes isolated realizability for all nine individual slots across keys, not simultaneous freedom within one key and not a left-wall counterexample.

## Sharpness and replay

A change of exactly one one-carry trit forces a change of apex mod 9 when the lower key agrees, so the existing global minimum 54 excludes all smaller spans. For each even span 54 to 66, the code below lists half-offset shapes omitting a residue at 3, 5 and 7. For a start above 7 this is automatic. The starts 2,3,5,7 all give spans below 54, so need not be included here. Group by the mod-9 half-offset word, two lower residues and the eight unchanged trits. The second trit is (0,5), since the first row uses m=7 and divisibility by 3 occurs at indices 2 and 5. The groups below span 66 have no differing second trits. At 66 exactly two shape pairs work: the displayed pair and its reversal. Finally verify every site in each full prime interval by trial division.

```js
function ledger(A){
let row=A.slice(1).map((x,i)=>x-A[i]),L=row.reduce((s,x,i)=>s+x*[1,-8,28,-56,70,-56,28,-8,1][i],0),S0=0,S1=0,C=[],K=0,base=1;
for(let n=7;n>=0;n--)for(let j=0,c=1;j<=n;j++){let d=row[j+1]-row[j], f=Math.max(0,-d),a=(-1)**(n-j)*c;row[j]=Math.abs(d);if(c%3)S0+=a*f;else {S1+=(a/3)*f;C.push(f%3);K+=base*(f%3);base*=3;}c=c*(n-j)/(j+1);}
return [L,S0,S1,K,row[0],C];
}
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
const V=[137943347,4896226877,[0,2,6,12,14,20,24,26,36,66],[0,2,6,12,14,20,24,44,54,66]];
for(let z=0;z<2;z++){
 const p=V[z], A=Array.from({length:67},(_,j)=>j).filter(j=>prime(p+j));
 const [L,S0,S1,K,apex,C]=ledger(A.map(x=>x/2));
 if(String(A)!==String(V[z+2])||String(A.map(v=>(p+v)%9))!=="5,7,2,8,1,7,2,4,5,8")throw Error('prime interval');
 if(String([L,S0,S1,apex,K])!==["114,-36,-7,0,5","357,-108,-23,3,2"][z])throw Error('ledger');
}
for(const p of [2,3,5,7]){
 let j=0,n=0;for(;n<10;j++)if(prime(p+j))n++;
 if(j-1>=54)throw Error('small exception');
}
for(let h=27;h<=33;h++){
 const A=[0],M=new Map();let pairs=0;
 const mod=x=>(x%9+9)%9;
 function walk(j,a,b,c,k){
  if(A.length===9){
   A.push(h);const [L,S0,S1,K,apex,C]=ledger(A);A.pop();
   const t=C[1], I=k*81+mod(L)*9+mod(S0), Z=(K%3)+Math.floor(K/9)*3;
   const key=I*6561+Z, V=M.get(key)||[0,0,0];
   pairs+=V[(t+1)%3]+V[(t+2)%3];V[t]++;M.set(key,V);return;
  }
  for(let i=j;i<=h-(9-A.length);i++){
   const x=a|(1<<(i%3)),y=b|(1<<(i%5)),z=c|(1<<(i%7));
   if(x===7||y===31||z===127)continue;
   A.push(i);walk(i+1,x,y,z,k*9+(i%9));A.pop();
  }
 }
 walk(1,1|1<<(h%3),1|1<<(h%5),1|1<<(h%7),0);
 if(pairs!==(h===33?2:0))throw Error('shape count '+h);
}
```
