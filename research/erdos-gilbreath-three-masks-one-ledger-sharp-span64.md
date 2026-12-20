# Depth seven: three second-carry masks in one ledger first at span 64

[Hardy's seven pairwise minima](https://github.com/eliottcassidy2000/math/blob/725c8455b5afcb2b35d874cc79319d2035f6cbdc/research/hardy-gilbreath-all-seven-second-carry-switch-minimum-spans.md) and [Lagrange's single-slot minima](https://github.com/eliottcassidy2000/math/blob/851ce55ca401280fd8cce47cfa60454800836679/research/lagrange-gilbreath-all-three-second-carry-global-minima.md) allow different lower keys for each pair. Requiring *three distinct masks on one key* has global minimum common span **64** for windows of nine consecutive primes.

| Start | Relative prime offsets | Mask | Half-gap apex |
|---:|---|---:|---:|
| 21,050,923 | 0,4,6,10,18,40,46,60,64 | 0 | 2 |
| 61,809,240,523 | 0,4,6,10,18,24,30,60,64 | 1 | 10 |
| 4,932,879,163 | 0,4,6,10,18,24,46,60,64 | 5 | 2 |

All three windows have absolute prime marks (11,15,1,5,13,3,9,7,11) modulo 16, and (L,S0,S1)=(6,6,0) in moduli (16,8,4). Here L is the signed linear Pascal apex and Sv sums signed reverse folds at binomial valuation v, weighted by the odd binomial part. The triangles use half-gaps. In the order (0,3),(2,1),(2,3), the mask bits are the parities of the three valuation-two folds, numbered low to high. The chain 0 to 5 to 1 changes just one relative site by 16 on each edge; the first edge changes two bits without changing the apex.

## Global lower bound and replay

For start p>=11, the nine even offsets omit a residue class at each of 3,5,7. Enumerate strictly increasing offsets from 0 to the common span, pruning as soon as one of those three residue sets fills. Group by the full mod-16 offset word (all matching absolute marks also force matching p mod 16) and the three lower residues. There is no three-mask group at a smaller even span; at 64 there is exactly one, as displayed. For start below 11 there are only the windows at 2,3,5,7. The one starting at 2 has odd span 21, unique among windows. The other three have distinct relative mod-16 words (the first two share span 26, the third has span 30) and none has even a single matching shape passing the three-prime wheel. This is an interior ambiguity result, not a statement about the left edge or a resolution of Gilbreath.

```js
const F=(A)=>{const row=A.slice(1).map((v,j)=>(v-A[j])/2);const L=row.reduce((s,x,i)=>s+x*[-1,7,-21,35,-35,21,-7,1][i],0);const S=[0,0,0],F=[];for(let n=6;n>=0;n--)for(let j=0,c=1;j<=n;j++){let d=row[j+1]-row[j],k=c,v=0;row[j]=Math.abs(d);while(k%2===0){k/=2;v++}const a=Math.max(0,-d);S[v]+=(-1)**(n-j)*k*a;if(v===2)F.push(a);c=c*(n-j)/(j+1);}return [L,S,F.reduce((x,v,i)=>x+((v&1)<<i),0),row[0]]};
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true;}
const starts=[21050923,61809240523,4932879163];
const witnesses=[[0,4,6,10,18,40,46,60,64],[0,4,6,10,18,24,30,60,64],[0,4,6,10,18,24,46,60,64]];
const key=A=>{const [L,S]=F(A);return A.map(x=>x&15).join(',')+':'+[L&15,S[0]&7,S[1]&3].join(',');};
for(let z=0;z<3;z++){
 const p=starts[z], A=[];
 for(let i=0;i<=64;i++)if(prime(p+i))A.push(i);
 if(String(A)!==String(witnesses[z])||p%16!==11||key(A)!==key(witnesses[0])||F(A)[2]!==[0,1,5][z])throw Error('witness');
}
const small=new Map();
for(const p of [2,3,5,7]){
 const A=[];
 for(let i=0;A.length<9;i++)if(prime(p+i))A.push(i);
 if(p!==2)small.set(A[8]+':'+A.map(x=>x&15).join(','),A);
 else if(A[8]!==21)throw Error('odd exception');
}
if(small.size!==3)throw Error('small count');
for(let span=16;span<=64;span+=2){
 const M=new Map(), R=[0];
 function walk(j,b,c,d){
  if(R.length===8){
   const A=[...R,span], k=key(A);
   if(small.has(span+':'+A.map(x=>x&15).join(',')))throw Error('wheel exception matches');
   M.set(k,(M.get(k)||0)|(1<<F(A)[2]));
   return;
  }
  for(let x=j;x<=span-2*(8-R.length);x+=2){
   const u=b|1<<(x%3),v=c|1<<(x%5),w=d|1<<(x%7);
   if(u===7||v===31||w===127)continue;
   R.push(x);walk(x+2,u,v,w);R.pop();
  }
 }
 walk(2,1|1<<(span%3),1|1<<(span%5),1|1<<(span%7));
 const groups=[...M].filter(([k,v])=>{v&=v-1;return Boolean(v&(v-1));});
 if(span<64&&groups.length||span===64&&(groups.length!==1||groups[0][0]!==key(witnesses[0])||groups[0][1]!==35))throw Error('span '+span);
}
```
