# A nondegenerate reserve triangle costs exactly one more physical read

On the signed T=1373 minus board, keep the original fourteen physical products. Allow any new positive product with both factors inside the original square and require distance five on all twenty tables. Also require *some* three reads among the bank to give a nondegenerate XOR triangle: on the twenty rows z=x XOR y, with all four patterns of (x,y). The original named reserve is not prescribed.

The exact minimum is **24 total reads**. The unrestricted distance-five optimum is 23, so one additional read suffices and is necessary for a triangle. The old three-product reserve, if pinned by name, costs 25 total. These are different optimization targets.

## Lower bound
Each of the first nine named twins starts at distance three and needs two additional distinctions. A full integer threshold sweep proves that each product distinguishes at most two of these nine. Thus fewer than nine new reads cannot work, and with exactly nine new reads every new word distinguishes exactly two of those twins. There are 49 such threshold intervals. Include all words from these intervals **and** all fourteen base words in the allowable union. Even ignoring physical factorability and all other distance constraints, no two words in that union have their nondegenerate XOR in that union. This rules out a triangle at 23 total reads whether it uses old reads, new reads, or both.

## Upper bound
The ten distinct in-square factor pairs below give distance five on all 190 pairs. Read pairs 1–3 as the reserve triangle. It is not necessary to put three extra products on top of an optimal repair. In the nine-twin projection these three masks have weights 1,2,1, which spend exactly the two distinctions of slack released by moving from nine new reads to ten.

## Exact replay
```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n], v=6144n*1373n+1n,R=2124n*v-895n,N=v*R;
const M=a.map(c=>(c*N-(c*1229n-4n*1227n+6144n)%6144n)/4n);
M.push(...M.map(x=>x+12n));
const bit=P=>M.reduce((s,m,i)=>s|(Number(P/m&1n)<<i),0);
const raw=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]];
const base=raw.map(([y,d])=>BigInt(y)*N/4n+BigInt(d)), BW=base.map(bit);
const A=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){const d=5-BW.reduce((n,w)=>n+((w>>i^w>>j)&1),0);if(d>0)A.push([i,j,d]);}
const C=new Set([1n,R*R+1n]);
for(const m of M)for(let P=m;P<=R*R;P+=m)C.add(P);
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const L=[...C].sort((a,b)=>a<b?-1:a>b?1:0),S=[];
for(let t=0;t<L.length-1;t++){const p=L[t],q=L[t+1]-1n,w=bit(p),twin=(w^w>>10)&1023;
 const mask=A.reduce((n,[i,j],k)=>n|(((w>>i^w>>j)&1)<<k),0);
 if(pop(twin&511)===2)S.push([String(p),String(q),w,twin,mask]);}

const all=[...BW,...S.map(row=>row[2])];
const nondeg=(x,y)=>(x&y)&&(x&~y)&&(y&~x)&&((~(x|y))&1048575);
const U=new Set(all);
if(L.slice(0,-1).some(p=>pop((bit(p)^bit(p)>>10)&511)>2)||
 Array.from({length:9},(_,j)=>BW.reduce((n,w)=>n+((w>>j^w>>(j+10))&1),0)).some(n=>n!==3))throw Error("nine-read reduction");
for(const x of U)for(const y of U)if(x<y&&nondeg(x,y)&&U.has(x^y))throw Error("unexpected 23-read triangle");
const P=[["8881146923","13717155732"],["15960631465","11572287599"],["6612570641","9668700887"],["16533308046","17394824655"],["16388824826","17548176729"],["11309159497","16986867672"],["17258834099","16516891523"],["13758627063","15665436797"],["15560736583","9791031852"],["9067054791","16803214609"]].map(([a,b])=>{a=BigInt(a);b=BigInt(b);if(a<1n||b<1n||a>R||b>R)throw Error("outside square");return a*b;});
if(new Set([...base,...P]).size!==24)throw Error("reuse");
const [x,y,z]=P.slice(0,3).map(bit);if((x^y)!==z||!nondeg(x,y))throw Error("not a nondegenerate triangle");
const W=[...base,...P].map(bit);
let ds=50;
for(let i=0;i<20;i++)for(let j=0;j<i;j++)
 ds=Math.min(ds,W.reduce((s,w)=>s+((w>>i^w>>j)&1),0));
if(ds!==5)throw Error(ds);

```
Related: [the nine-read product floor and pinned-reserve variant](https://github.com/eliottcassidy2000/math/blob/c3db25c7f59139edeffc2ed4f366079593561b2f/research/fermat-collatz-exact-nine-read-product-floor-and-pinned-eight.md). The triangle here is a finite relation among quotient-code words, not an orbit-descent result.
