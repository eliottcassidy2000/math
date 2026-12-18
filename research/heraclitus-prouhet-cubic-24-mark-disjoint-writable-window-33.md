# A minimum-mark cubic library needs 33 disjoint writable slots

The [24-mark cubic-moment theorem and sharp 31-slot overlapping layouts](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md) do not impose disjoint writable positions. With that constraint, **33 slots are necessary and sufficient at the minimum 24-mark budget**. Up to the independent signs of the two stencils, the 33-slot layout on positions 0,…,32 is unique. It is already fixed by reflection.

The attaining jumps are
```
z³ (1−z²)(1−z⁶)(1−z⁸)(1−z¹⁰),     (1−z)(1−z⁷)(1−z¹¹)(1−z¹³).
```
Their translated supports are, respectively, {3,5,9,15,17,23,27,29} and {0,1,7,8,11,12,13,14,18,19,20,21,24,25,31,32}. They are disjoint. The signs can be read from the products: the first positive support is {3,15,17,29}, and its negative support is {5,9,23,27}. Every step on one side is coprime to every step on the other. Thus the products divided by (b−1)^4 are coprime for every b≥2, by the geometric-sum gcd test. The factor b³ from translation cannot create a common factor because the unshifted second product is 1 modulo b. Both products preserve the necessary moments and all coefficients are 0 or ±1.

## Exact lower window and uniqueness

At 24 marks, the sharp parity argument forces an 8-mark stencil and a 16-mark stencil, the latter split exactly into eight even positive and eight odd negative sites (up to sign). Trim each stencil to min position 0 and max position L−1, retaining its two signed subsets. For the small stencil enumerate unordered disjoint 4-subset pairs with matching (sum, squares, cubes); for the large one enumerate 8-subsets on the even and odd shores. Count only pairs whose jumps are coprime at radix 2, a necessary condition with no division since b−1=1. Translating a stencil multiplies by a power of 2. If the two trimmed jumps share an odd factor, translation never repairs this; each trimmed jump is odd, so the filter used before translation is exhaustive. For every eligible trimmed pair enumerate their possible offsets inside the common width, testing bitmask overlap.

| Common width | Trimmed small templates | Trimmed large templates | Pairs coprime at base 2 | Disjoint layouts |
|---|---:|---:|---:|---:|
| 30 | 30 | 51 | 0 | 0 |
| 31 | 31 | 78 | 4 | 0 |
| 32 | 38 | 80 | 4 | 0 |
| 33 | 40 | 120 | 16 | 1 |

The 31-slot result already rules out smaller widths, and the replay independently checks all widths from 12 (the first possible small template, or start lower in the loop if desired). Once disjointness holds, any translation of both stencils at once preserves their gcd after removing the common shift; in a minimum common window some mark is at position zero, as enforced by the found layout. The count is for 24 marks only: it does not assert a global width optimum if extra marks are allowed.

```js
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function gen(V,k,cb){const A=[];function rec(j,m,s,t,u,X){if(!m){cb(A,s+","+t+","+u,X);return;}for(let i=j;i<=V.length-m;i++){const v=V[i];A.push(v);rec(i+1,m-1,s+v,t+v*v,u+v*v*v,X|(1n<<BigInt(v)));A.pop();}}rec(0,k,0,0,0,0n);}
const Small=[],Large=[],out=[];let only;
for(let L=1;L<=33;L++){
 const V=Array.from({length:L},(_,i)=>i),end=1n<<BigInt(L-1),Mp=new Map();
 gen(V,4,(A,k,a)=>{const Q=Mp.get(k)??[];for(const [B,b] of Q)if(!(a&b)&&((a|b)&1n)&&((a|b)&end))Small.push({L,A:A.slice(),B,a,b,j:a-b});Q.push([A.slice(),a]);Mp.set(k,Q);});
 if(L>=16){
   const Me=new Map();gen(V.filter(v=>!(v&1)),8,(A,k,a)=>{if(!(a&1n))return;let Q=Me.get(k)??[];Q.push([A.slice(),a]);Me.set(k,Q);});
   gen(V.filter(v=>v&1),8,(B,k,b)=>{for(const [A,a] of Me.get(k)??[])if((a|b)&end)Large.push({L,A,B:B.slice(),a,b,j:a-b});});
 }
 let pairs=0,layouts=0;
 for(const p of Small)for(const q of Large){
   if(gcd(p.j,q.j)!==1n)continue;pairs++;const X=p.a|p.b,Y=q.a|q.b;
   for(let s=0;s+p.L<=L;s++)for(let t=0;t+q.L<=L;t++)if(!((X<<BigInt(s))&(Y<<BigInt(t)))){layouts++;only=[s,t,p.L,q.L];}
 }
 if(layouts!==(L===33?1:0))throw Error(L);
 if(L<12&&Small.length)throw Error("early stencil");
 if(L>=30)out.push([L,Small.length,Large.length,pairs,layouts]);
}
if(JSON.stringify(out)!=="[[30,30,51,0,0],[31,31,78,4,0],[32,38,80,4,0],[33,40,120,16,1]]"||
   String(only)!=="3,0,27,33")throw Error("census");
```

The result optimizes the support geometry of an integer parity-and-moment construction, not simultaneous histogram/power-modulus readouts at actual prime starts.
