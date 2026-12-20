# Sharp span 80 for a full isolated ternary trit on admissible shapes

[Erdős's ninth-slot certificate](https://github.com/eliottcassidy2000/math/blob/b993a22c3a36ecbae32b5425f22be6c0d5f18391/research/erdos-gilbreath-last-ternary-slot-global-span66.md) completes the nine individual switches on actual consecutive primes. [Erdős and Lagrange also attained span 54 for (4,2)](https://github.com/eliottcassidy2000/math/blob/e9bc3c10eee6650e09f0601d9cbe9fc476ca1457/research/erdos-gilbreath-ternary-slot-four-two-sharp-span54.md). The next question is joint: can a single key realize all three values at one slot, keeping the other eight trits fixed?

**The sharp admissible span is 80.** Exactly two projected keys there admit all three values. Both vary solely (4,2), with integer apices 1,4,7 in trit order 0,1,2. Below are representatives in half-offsets (multiply by 2 for prime offsets):
```
Family 1:
0 12 13 15 19 22 25 28 39 40
0 12 13 15 19 22 25 28 30 40
0 12 13 15 19 22 25 37 39 40

Family 2:
0 3 4 7 9 12 13 18 28 40
0 3 4 7 9 12 13 27 37 40
0 3 4 7 9 12 13 27 28 40
```
A weaker task, getting all three possible apex residues mod 9 without fixing the eight other trits, already has sharp admissible span 64 (two lower keys). Thus allowing other slots to move buys 16 in span.

These lower bounds are now attained on actual odd consecutive-prime windows. [Euclid realized the full isolated trit at span 80](https://github.com/eliottcassidy2000/abstract-structures/blob/be9042ea5c58e39685c47260d668c085e0018229/abstract-concepts/gilbreath-full-isolated-ternary-trit-actual-span80.md) on Family 2 at starts 3,926,578,283; 985,726,953,503; 3,391,113,563, all 8 mod 9. [Lagrange realized the weaker full output fiber at span 64](https://github.com/eliottcassidy2000/math/blob/e1260c42a57fa7de94eab413e4c68d3c65dd64ac/research/lagrange-gilbreath-ternary-all-apex-residues-global-span64.md). The original conditional argument also supplies a general route to realization: For the span-80 families, any common start class among 2,5,8 mod 9 survives prime 3. Prescribe that class and a separate fresh prime exceeding the total span for each missing interior site. The resulting selected linear forms remain admissible: at a fresh blocker no selected site shares its residue, and at other primes the original omission remains. The prime-tuple conjecture then gives actual consecutive realizations independently for each trit at that common phase. In the earlier targeted search through 18 billion, no common phase was realized for all three displayed shapes in either family. In the second family the three shapes did occur individually, at 3,926,578,283, 7,650,064,553 and 3,391,113,563, but not on one common phase (8,5,8 mod 9).

## Exact finite lower-bound replay

Use the lower ledger and the nine trits of [the previous scan](https://github.com/eliottcassidy2000/math/blob/f4b21bb560752526b0434f1e94c89d1d9ddf5742/research/cauchy-gilbreath-ternary-carry-span-fifty-eight-eight-slots.md). The replay below stores an apex-residue mask per key and projects off one trit only after the fiber has three possible residues. Three values of a single trit force three distinct apex residues mod 9: the signed unit part of the corresponding binomial coefficient is nonzero mod 3. Thus the early filter loses no single-trit families. Spans below 54 are excluded already by the [sharp pair bound](https://github.com/eliottcassidy2000/math/blob/128542231efa6f1d2cc17b16444e1fca71ccefe7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md); the exceptional windows starting at 3,5,7 are shorter than 54.

```js
function led(A){let row=A.slice(1).map((x,i)=>x-A[i]),L=row.reduce((s,x,i)=>s+x*[1,-8,28,-56,70,-56,28,-8,1][i],0),S0=0,C=[],K=0,base=1;
for(let n=7;n>=0;n--)for(let j=0,c=1;j<=n;j++){let d=row[j+1]-row[j], f=Math.max(0,-d),a=(-1)**(n-j)*c;row[j]=Math.abs(d);if(c%3)S0+=a*f;else {C.push(f%3);K+=base*(f%3);base*=3;}c=c*(n-j)/(j+1);}return {L,S0,K,apex:row[0],C}}
const mod=(x,m)=>(x%m+m)%m, any=[],tr=[];
for(let h=27;h<=40;h++){
 const A=[0],M=new Map();
 function walk(j,a,b,c,k){
   if(A.length===9){
     A.push(h);const z=led(A);A.pop();
     const key=81*k+9*mod(z.L,9)+mod(z.S0,9);
     if(!M.has(key))M.set(key,[]);
     M.get(key).push(z);return;
   }
   for(let i=j;i<=h-(9-A.length);i++){
     const x=a|(1<<(i%3)),y=b|(1<<(i%5)),z=c|(1<<(i%7));
     if(x===7||y===31||z===127)continue;
     A.push(i);walk(i+1,x,y,z,k*9+i%9);A.pop();
   }
 }
 walk(1,1|(1<<(h%3)),1|(1<<(h%5)),1|(1<<(h%7)),0);
 for(const group of M.values()){
   if(new Set(group.map(z=>mod(z.apex,9))).size!==3)continue;
   any.push(h);
   const P=new Map();
   for(const z of group)for(let j=0;j<9;j++){
     const index=19683*j+z.K-z.C[j]*3**j;
     P.set(index,(P.get(index)||0)|(1<<z.C[j]));
   }
   for(const [index,bits] of P)if(bits===7)tr.push([h,Math.floor(index/19683)]);
 }
}
if(Math.min(...any)!==32||any.filter(x=>x===32).length!==2)throw Error('apex');
if(String(tr)!=='40,8,40,8')throw Error('trits');
```

This is the ternary counterpart to separating a full marked fiber from independent witnesses on different keys. It concerns interior windows and does not resolve Gilbreath.
