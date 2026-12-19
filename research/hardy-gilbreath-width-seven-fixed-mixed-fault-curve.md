# Width seven: the exact fixed-bank mixed-fault curve

Use the [width-seven half-gap model](https://github.com/eliottcassidy2000/abstract-structures/blob/550a35f2e408dba143d7c4823265e6792eab1ea7/abstract-concepts/gilbreath-width-seven-first-hit-fixed-second-bit-bank.md): starts above 7, ordinary gaps at most 14, at most two gaps above 8. All cell parities and adjacent comparison signs are trusted. Read only distinct second-bit cells of one bank chosen **before** seeing the trusted transcript. Recover the first positive depth with left height above 1, or none. Allow t arbitrary lies and e flagged erasures among the fresh reads.

Set k=2t+e+1. The exact minimum sizes for k=1,...,7 are **2, 4, 6, 8, 10, 12, 15**. For k≥8 even the full bank fails, by the seven-cell pair in the [transcript-selected result](https://github.com/eliottcassidy2000/math/blob/97e0fadfda28d0ea8c9dc1f01869b12d9dfe3888/research/hardy-gilbreath-width-seven-transcript-selected-second-bit-bank.md). In particular three lies need **15** fixed reads, versus **7** transcript-selected reads.

Within a trusted transcript a selected bank must capture at least k disagreements between each pair of different target labels. At k or more the e erasures leave at least 2t+1 differences, hence disjoint Hamming balls. At most k−1 lets an adversary erase up to e disagreements and split the others between the two words.

The wheel leaves eleven distinct disagreement masks. Nine are witnessed by actual consecutive prime pairs, and these nine already give the entire curve. The minimum search takes an unmet mask, branches over all subsets of exactly its deficit among unused cells in that mask, and adds such a subset. Every extending feasible bank contains at least one branch. Branching stops at a feasible bank or when the current size plus one mask's deficit cannot improve the incumbent. Thus the wheel gives certified upper banks while the actual pairs give lower bounds. No prime gap distribution assumption is used. This is not a prime-2 wall result.

```js
const units=Array.from({length:105},(_,j)=>j).filter(x=>x%3&&x%5&&x%7);
const live=Array.from({length:105},(_,o)=>units.reduce((r,x,i)=>{const y=x+o;return y%3&&y%5&&y%7?r|(1n<<BigInt(i)):r},0n));
const G=new Map();let words=0;
function measure(w){
 let h=w.slice(), a=[], b=[], hit=-1,mask=0,j=0,d=0;
 while(h.length){
  a.push(h.map(x=>x%2).join(''));
  for(const x of h)mask|=((x>>1)&1)<<j++;
  if(d&&hit<0&&h[0]>1)hit=d;
  const t=h.slice(1).map((x,i)=>x-h[i]);b.push(t.map(x=>Math.sign(x)+1).join(''));h=t.map(Math.abs);d++;
 }
 return [a.join('.')+'/'+b.join('.'),mask,hit];
}
function gen(w,s,k,phases){
 if(w.length===7){
  words++;const [a,b,c]=measure(w),g=G.get(a)||[];
  g.push([b,c]);G.set(a,g);return;
 }
 for(let x=1;x<=7;x++){
  const c=k+Number(x>4),q=(s+2*x)%105,p=phases&live[q];
  if(c<=2&&p)gen([...w,x],q,c,p);
 }
}
gen([],0,0,live[0]);
const hist={};let ambiguous=0,min=28;
for(const g of G.values()){
 if(g.every(x=>x[1]===g[0][1]))continue;
 if(g.length!==2)throw Error('fiber');
 ambiguous++;
 const distance=(g[0][0]^g[1][0]).toString(2).replace(/0/g,'').length;
 hist[distance]=(hist[distance]||0)+1;min=Math.min(min,distance);
}
if(words!==10146||G.size!==10070||ambiguous!==34||min!==7)throw Error('census');

const cells=[];for(let d=0;d<7;d++)for(let c=0;c<7-d;c++)cells.push([d,c]);
const bankMasks=new Set();
for(const g of G.values())if(g.some(x=>x[1]!==g[0][1]))bankMasks.add(g[0][0]^g[1][0]);
const seenMasks=[...bankMasks].sort((a,b)=>pc(a)-pc(b));
function pc(x){return x.toString(2).replace(/0/g,'').length;}
function opt(k,ms){
 const active=ms.reduce((a,b)=>a|b,0);
 let best=1e9,bank=-1,calls=0;const seen=new Set();
 function dfs(s){
  calls++;const z=pc(s);if(z>=best||seen.has(s))return;seen.add(s);
  let branch=null,def=0,score=1000000;
  for(const m of ms){const d=k-pc(s&m);if(d<=0)continue;if(z+d>=best)return;
   const a=m&~s,n=pc(a);let cost=1;for(let j=1;j<=d;j++)cost=cost*(n-j+1)/j;
   if(cost<score){branch=a;def=d;score=cost;}
  }
  if(branch===null){best=z;bank=s;return;}
  function expand(a,d,b){if(!d){dfs(s|b);return;}while(pc(a)>=d){const j=a&-a;a^=j;expand(a,d-1,b|j);}}
  expand(branch,def,0);
 }
 dfs(0);return {best,bank,calls,cells:cells.filter((_,j)=>(bank>>>j)&1)};
}

const witnesses=[[[17,"1231321"],[6691457,"3451543"]],[[444517,"3215432"],[5587489,"5435432"]],[[69463,"2345121"],[15906949,"2345343"]],[[338263,"2154326"],[44549339,"4354324"]],[[13338953,"4512151"],[27416009,"4534353"]],[[69457,"3234512"],[30653983,"3234534"]],[[44617,"2154323"],[1155929,"4354323"]],[[5377357,"3212453"],[35124361,"3212673"]],[[1973,"3432124"],[1189607,"3432126"]]];
const actual=witnesses.map(pair=>{
 const v=pair.map(([start,str])=>{
  let x=start;if(!prime(x))throw Error('start');
  const w=[...str].map(Number);
  for(const gap of w){for(let j=1;j<2*gap;j++)if(prime(x+j))throw Error('interloper');x+=2*gap;if(!prime(x))throw Error('site');}
  return measure(w);
 });
 if(v[0][0]!==v[1][0]||v[0][2]===v[1][2])throw Error('pair');
 return v[0][1]^v[1][1];
});
function prime(x){if(x<2)return false;for(let k=2;k*k<=x;k++)if(x%k===0)return false;return true;}
const curve=[2,4,6,8,10,12,15];
for(let k=1;k<=7;k++){
 const x=opt(k,seenMasks),y=opt(k,actual);
 if(x.best!==curve[k-1]||y.best!==curve[k-1])throw Error('curve');
 console.log(k,x.best,x.cells);
}

```
