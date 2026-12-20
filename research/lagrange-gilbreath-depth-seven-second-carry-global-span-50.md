# The depth-seven second-carry switch has global minimum span 50

**Exact for actual consecutive primes.** Among pairs of nine-prime windows with the same span, the same prime residues mod 16 at every site, and separately matching linear, zero-carry and first-carry contributions mod 16, the smallest span for an apex change by 8 mod 16 is **50**. This is a global minimum over the starting primes, not a sieve record. In the minimizing witness only the middle of the three valuation-two slots changes parity, and only one interior prime moves after aligning the windows. It is an interior statement, not a left-wall counterexample.

Start from [Neményi's span-96 witness](https://github.com/eliottcassidy2000/math/blob/484bd3a93cf8a0a6d88a2eb9fbe3fdcda7747e0d/research/nemenyi-gilbreath-second-carry-prime-witness-mod-sixteen.md), [Cauchy's three-slot scan](https://github.com/eliottcassidy2000/math/blob/99d0b7d1003bf4da699079a8946f2be20decc5d6/research/cauchy-gilbreath-each-second-carry-slot-prime-witness.md) and [Weil's all-precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md). The distinction between the wheel bound and sequence realization is decisive: use the wheel only to rule out smaller spans, and trial division to realize the surviving shape.

## Attainment at the only retained type needed

| Start | All offsets of primes in the closed interval | L | S0 | S1 | S2 | Second-carry negative parts | Apex |
|---:|---|---:|---:|---:|---:|---|---:|
| 6080574551 | 0,2,6,8,30,32,36,42,50 | 367 | 9 | 42 | −68 | (10,9,9) | 9 |
| 1335734087 | 0,2,6,24,30,32,36,42,50 | −81 | 97 | −6 | −11 | (2,0,1) | 1 |

The marks mod 16 are (7,9,13,15,5,7,11,1,9). Both starts are odd, so checking all 26 odd sites of each interval by trial division gives exactly the displayed prime sets and establishes consecutiveness. The columns S_v use the signed odd part of the Pascal coefficient as in Neményi's ledger; the apex is L+2S0+4S1+8S2. The lower fields are (L mod 16,S0 mod 8,S1 mod 4)=(15,1,2). The mod-16-matched shift 8→24 of one aligned site triggers (t,j)=(2,1) alone in the top layer. The apices themselves are 9 and 1.

## Lower bound over every starting prime

Use half-offsets 0=x0<…<x8≤29. If the start is greater than 7, then the half-offsets miss a residue class modulo each of 3,5,7: multiplication by 2 is invertible and the prime tuple avoids the class that would produce a multiple of that prime. This is necessary, not sufficient. Check the actual starts 3,5,7 separately. If a window starts at 2, any other window matching its first residue modulo 16 must also start at the only even prime, so it cannot supply a distinct pair.

Recursively choose half-offsets while maintaining the three residue masks; prune at the first full mask. Align starts and pack gaps mod 8, then group by (span/2, gap residue word, L mod 16,S0 mod 8,S1 mod 4). Dropping the first absolute prime residue only *relaxes* equality, so any actual pair must lie in one of these groups. Record all observed three-bit valuation-two masks. Pairing masks that differ in 1 or 3 positions is exactly an apex flip by 8 mod 16. The enumeration gives 41,070 wheel words through half-span 29. The first odd mask change appears at half-span 25. The first half-spans for a change of only slot (0,3), (2,1), or (2,3) are respectively 29,25,29 **in this wheel relaxation**. Thus the actual first/third-slot minimum can still lie above 58; the present witness attains the overall and middle-slot lower bounds globally.

## Standalone lower-bound replay

```js
const ps=[3,5,7], cut=29;
const mask=ps.map(p=>Array.from({length:cut+1},(_,i)=>1<<(i%p)));
const full=ps.map(p=>(1<<p)-1);
const A=Array.from({length:8},(_,n)=>Array.from({length:n+1},(_,i)=>{let b=1;for(let k=1;k<=i;k++)b=b*(n+1-k)/k;let v=0;while(b%2===0){b/=2;v++}return [v,((n-i)%2?-1:1)*b]}));
const g=new Int32Array(8),pool=Array.from({length:9},()=>new Int32Array(3));
pool[0].fill(1);
const tab=new Map();let total=0,min=[100,100,100],res=[],any=100,anyW=null;
function reg(g,span,kind) {
 let L=0,R=0;for(let i=0;i<8;i++){L+=A[7][i][1]*(2**A[7][i][0])*g[i];R=R*8+(g[i]&7)}
 let S0=0,S1=0,S2=0,W=0;const row=Array.from(g);
 for(let n=6;n>=0;n--)for(let j=0;j<=n;j++){let d=row[j+1]-row[j];row[j]=Math.abs(d);const [v,c]=A[n][j];if(v===2&&d<0) W|=(-d&1)<<(n===6?0:j===1?1:2);if(d>=0)continue;if(v===0)S0-=c*d;else if(v===1)S1-=c*d;else if(v===2)S2-=c*d;}
 const id=(((span*16777216+R)*16+(L&15))*8+(S0&7))*4+(S1&3);
 let rowBank=tab.get(id);if(!rowBank)tab.set(id,rowBank=[]);
 for(let m=0;m<8;m++)if(rowBank[m]){
  const diff=W^m;
  if([1,2,4,7].includes(diff)&&span<any){any=span;anyW=[rowBank[m],[Array.from(g),kind],diff];}
  const slot=[1,2,4].indexOf(diff);if(slot>=0&&span<min[slot]){min[slot]=span;res[slot]=[rowBank[m],[Array.from(g),kind]];}
 }
 if(!rowBank[W])rowBank[W]=[Array.from(g),kind];
}
function dfs(i,x) {
 if(i===8){total++;reg(g,x,"wheel");return;}
 for(let y=x+1;y<=cut-(7-i);y++){let ok=true;for(let k=0;k<3;k++){let v=pool[i][k]|mask[k][y];if(v===full[k]){ok=false;break;}pool[i+1][k]=v;}if(ok){g[i]=y-x;dfs(i+1,y);}}
}
dfs(0,0);
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const small=Array.from({length:180},(_,i)=>i).filter(x=>x%2&&prime(x));
for(let i=0;small[i]<=7;i++){const list=small.slice(i,i+9), G=list.slice(1).map((n,j)=>(n-list[j])/2);if(list[8]-list[0]<=2*cut)reg(G,(list[8]-list[0])/2,small[i]);}
if(total!==41070 || any!==25 || min.join()!=='29,25,29')throw Error('census');
console.log({total,any,min,res,anyW});
```

For the witness, the following compact test independently checks the full prime intervals (ordinary integer division is exact on these inputs):
```js
const prime = n => {
 if (n===2) return true;
 if (n<2 || !(n%2)) return false;
 for (let d=3;d*d<=n;d+=2) if (n%d===0) return false;
 return true;
};
for (const [p,w] of [
 [6080574551,[0,2,6,8,30,32,36,42,50]],
 [1335734087,[0,2,6,24,30,32,36,42,50]]
]) {
 const v=Array.from({length:26},(_,i)=>2*i).filter(x=>prime(p+x));
 if (v.join()!==w.join()) throw Error('prime interval');
}
```
