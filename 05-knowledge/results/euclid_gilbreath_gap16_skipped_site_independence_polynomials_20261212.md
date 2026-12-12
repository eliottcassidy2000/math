# The full admissible-subset polynomials of the gap-16 witness bank

For each of the 80 gap-16 depth-99 witness words, let I_w(z) enumerate admissible subsets of its 50 or 52 individually insertable skipped sites, counted by cardinality. These are unweighted residue-model counts, not prime occurrence probabilities. The input is the [exact witness bank](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4); only the four active primes in [the joint closure test](https://github.com/eliottcassidy2000/math/commit/4d27d48f64114992fd8ce16c587ced31363552bf) can restrict these subsets.

## Three exact distinctions

1. **Only 24 polynomials occur over the 80 words.** Reflection preserves the polynomial. In the 40-word orientation fixing the missing residue 6 modulo 7, the only further equalities are the middle-menu exchanges 102 versus 106 when 114 is present (with either 120 or 124). These give 16 pairs among the 40; the other 8 stand alone. Each equality is stronger than matching coefficients: swapping the newly free 102/106 position gives a literal bijection of free sites preserving the four families of residue blocks. The replay checks all 16 such isomorphisms.
2. **The seventh coefficient is the first complete read.** The numbers of different individual coefficients at degrees 0 through 7 are 1,2,6,8,8,8,19,24. Even all coefficients through degree six together distinguish only 19 profiles. The one coefficient at degree seven distinguishes all 24; so does any single coefficient from seven through 43. This is only a read of the unweighted admissible-subset profile, not the 40 distinct singular-series weights.
3. **The last menu changes every nontrivial size layer.** Hold the other three menu choices fixed and compare marking 532 with marking 540. Their free sets have the same size and differ by swapping 532 and 540. In all 20 matched pairs the 532 word has strictly more admissible subsets at every size from two through 46, with equality at sizes zero and one (and both zero above 46). This strengthens [Hadamard's maximum-size and exchange-barrier distinction](https://github.com/eliottcassidy2000/math/commit/b3e481d16729b6883c0ac10d5107d3c31c260e41); the dominance is coefficientwise, not just an order on maxima.

For scale, selecting a uniformly random subset of the free sites gives an admissible subset with probability between 3.8077% and 16.0458% depending on the word. These percentages refer to uniform finite set sampling, not independent prime events.

## Exact simultaneous inclusion-exclusion

For each active prime p, partition the free sites that hit previously missing residues into blocks L_(p,r), one per missing residue. A subset is allowed at p iff at least one block is disjoint from it. If any block is empty, p drops out. For each active p, expand this union indicator by inclusion–exclusion over nonempty sets A_p of blocks to keep empty. The coefficient sign is the product over p of (-1)^(|A_p|-1). A joint choice of these empty blocks allows all subsets of their complement, hence contributes
```
sign * (1+z)^(f - |union of the chosen blocks|),
```
where f is the number of free sites. This computes the entire polynomial without enumerating 2^f subsets. The replay uses exact bit masks for the unions and BigInt for every polynomial coefficient. It also verifies the menu isomorphisms by comparing residue-block families after the relabeling. There is no asymptotic approximation in the coefficients or the dominance checks.

## Replay

Pass the Markdown source of the linked 80-word bank as the JavaScript string `source`.

```js

function run(words) {
const P=[37,41,59,61], modp=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101];
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const B=[[1n]];
for(let n=1;n<=52;n++){const r=B.at(-1);B.push(Array.from({length:n+1},(_,i)=>(r[i]||0n)+(i?r[i-1]:0n)));}
let outs=words.map(w=>{
 const X=[0];for(const g of w)X.push(X.at(-1)+Number(g));
 const U=Array.from({length:474},(_,i)=>i).filter(i=>!X.includes(i));
 const own=p=>new Set(X.map(x=>x%p));
 const forced=modp.map(p=>[p,own(p)]).filter(([p,S])=>S.size===p-1);
 const free=U.filter(u=>!forced.some(([p,S])=>!S.has(u%p)));
 const groups=P.map(p=>{
  const S=own(p),M=Array.from({length:p},(_,r)=>r).filter(r=>!S.has(r));
  return M.map(r=>free.reduce((s,x,i)=>x%p===r?s|(1n<<BigInt(i)):s,0n));
 }).filter(L=>L.every(Boolean));
 const opts=groups.map(L=>{
  let C=[];
  for(let a=1;a<(1<<L.length);a++){
   let v=0n,s=-1;
   for(let i=0;i<L.length;i++)if(a>>i&1){v|=L[i];s=-s;}
   C.push([v,s]);
  }
  return C;
 });
 const D=Array(free.length+1).fill(0);
 function walk(i,v,s){
  if(i===opts.length){D[free.length-pc(v)]+=s;return;}
  for(const [u,c] of opts[i])walk(i+1,v|u,s*c);
 }
 walk(0,0n,1);
 const I=Array(free.length+1).fill(0n);
 for(let i=0;i<D.length;i++)if(D[i])for(let j=0;j<=i;j++)I[j]+=BigInt(D[i])*B[i][j];
 if(I[0]!==1n||I[1]!==BigInt(free.length)||I.some((a,i)=>a<0n||a>B[free.length][i]))throw Error("counts");
 let m=I.length-1;while(!I[m])m--;
 const sum=I.reduce((a,b)=>a+b,0n);
 return {X,I,m,sum};
});
let summary={};
for(const {m,I,sum} of outs){const k=[I.length-1,m,String(I[m])];summary[k]=(summary[k]||0)+1;}
const A=outs.filter(({X})=>!X.some(x=>2*x%7===6));
const pair=[];
for(const v of A.filter(({X})=>X.includes(266))){
 const key=v.X.filter(a=>a!==266).join(',');
 const b=A.find(({X})=>X.includes(270)&&X.filter(a=>a!==270).join(',')===key);
 if(!b)throw Error("pair");
 const d=Array.from({length:Math.max(v.I.length,b.I.length)},(_,i)=>(v.I[i]||0n)-(b.I[i]||0n));
 pair.push({top:[v.I.length-1,b.I.length-1],total:String(v.sum-b.sum),N:v.X.includes(62),check:d.map(a=>a>0n?'+':a<0n?'-':'0').join('')});
}
const table={};
for(const a of pair){const k=[a.top,a.N,a.check];table[k]=(table[k]||0)+1;}
const frac=outs.map(a=>Number(a.sum)/2**(a.I.length-1));
return {summary,table,min:Math.min(...frac),max:Math.max(...frac),outs:outs.map(a=>({m:a.m,I:a.I.map(String),sum:String(a.sum)}))}; 
}
const words=[...source.matchAll(/"([1-8]{100})"/g)].map(m=>m[1]);
const result=run(words);
console.log(Object.fromEntries(Object.entries(result).filter(([k])=>k!=="outs")));

const vals=[...new Map(result.outs.map(a=>[a.I.join(','),a.I])).values()];
const distinct=K=>new Set(vals.map(I=>K.map(i=>I[i]||"0").join(','))).size;
console.log({profiles:vals.length,firstSix:distinct([0,1,2,3,4,5,6]),count7:distinct([7]),byDegree:Array.from({length:47},(_,i)=>distinct([i]))});

const offsets=w=>{let A=[0];for(const g of w)A.push(A.at(-1)+2*Number(g));return A;};
const bank=words.map(offsets),Q=[37,41,59,61];
const P=[];for(let p=3;p<=101;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
function gates(A,sw){
 const rest=Array.from({length:472},(_,i)=>2+2*i).filter(x=>!A.includes(x)&&!P.some(p=>{
  const S=new Set(A.map(a=>a%p));return S.size===p-1&&!S.has(x%p);
 }));
 return Q.map(p=>{
  const S=new Set(A.map(x=>x%p));
  return Array.from({length:p},(_,i)=>i).filter(r=>!S.has(r)).map(r=>rest.filter(x=>x%p===r).map(sw).sort((a,b)=>a-b).join(',')).sort().join('|');
 }).join(';');
}
let twins=0;
for(const [i,A] of bank.entries())if(!A.some(x=>x%7===6)&&A.includes(102)&&A.includes(114)&&!A.includes(106)){
 const j=bank.findIndex(B=>B.includes(106)&&!B.includes(102)&&A.filter(x=>x!==102).join(',')===B.filter(x=>x!==106).join(','));
 if(j<0)continue;
 if(gates(A,x=>x)!==gates(bank[j],x=>x===102?106:x))throw Error("middle-menu gate isomorphism");
 twins++;
}
if(twins!==16)throw Error("missing gate pairs");
console.log({twins});

```
