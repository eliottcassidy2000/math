# The sharp small-prime cutoffs for all omitted sites in short Gilbreath collars

The [composite-hole budget through 29](https://github.com/eliottcassidy2000/math/blob/6128b7123ff65873521b53b59d9d14204bf62e96/research/gilbreath-six-twelve-collar-composite-hole-wheel-budget.md) does not yet say at which prime all omitted sites can be covered. The [minimal compatible spacings of the two actual trace aliases](https://github.com/eliottcassidy2000/math/blob/0ae8570e1762d083f223f6a010c0cd9b3875e663/research/gilbreath-prime-collar-admissibility-and-minimal-alias-spacing.md) likewise price the endpoints, not their composite neighbors. The exact cutoff and the number of covering phases at the cutoff are different measurements.

A word of 1s and 2s means gaps 6 and 12 after an initial gap 4. Keep the endpoint offsets unstruck. A full cover up to y means that every omitted offset strictly inside the marked interval is hit by a prime at most y. Count distinct start residues modulo the primorial through the cutoff, not distinct choices of a factor for each hole.

| Gap word | Least full-cover cutoff | Full-cover start residues at cutoff |
|---|---:|---:|
| 1121221112111 | 47 | 9,296 |
| 1121222121112 | 59 | 690,998 |
| 1212212211122 | 47 | 2,244 |
| 1221112111221 | 43 | 1,746 |
| 2211122122121 | 59 | 316,175 |
| 22111212 (observed longest) | 31 | 67 |
| A = 1212221 (first trace alias) | 31 | 230 |
| B = 1222121 (second trace alias) | 31 | 215 |

The two trace aliases thus agree on their smallest cutoff but not on their count of complete-cover phases. Putting them together at their least admissible spacings strengthens the contrast:

| Order and start spacing | Least joint cutoff | Full-cover phase count | One fully covered start residue |
|---|---:|---:|---:|
| A then B, 228 | 41 | 2 | 140570320490059 mod 304250263527210 |
| B then A, 192 | 43 | 7 | 11700075503346487 mod 13082761331670030 |

In the joint rows only the two collar interiors are required composite, not the intervening interval. In particular the closer spacing needs the larger wheel. None of these congruences asserts that the displayed representative is prime or that either collar pair actually occurs at the stated spacing. Conversely, if such a pair occurs above the cutoff, at least one of its omitted sites must have no prime factor below the stated cutoff. This is a necessary constraint on actual *consecutiveness*, not just a restatement of endpoint admissibility.

## Exact marked-union recurrence

Any start beyond 3 is odd and 1 mod 3 from the initial gap 4. Delete odd offsets and 2 mod 3 offsets from the outstanding holes. Every prime p≥5 gives one free choice of struck residue r, subject to r avoiding all endpoint residues mod p. Count how many such r give each bit mask of remaining holes struck by p. Recursively union the chosen mask with the covered set, multiplying by its multiplicity. Each prime has exactly one residue choice, so repeated factors of one hole do not duplicate phases. CRT proves that the integer phase count is this sum. The only prune uses the sum of the best possible additional covers for each remaining prime, which is an upper bound even when those covers overlap.

For each row the replay verifies count zero one prime below the displayed cutoff, and that the positive count is the stated value. Existence of a cover persists when adding primes, since these endpoint patterns are admissible and there is always a legal new residue. On any counted phase all nonmarks are forced composite once the start is large. The endpoint linear forms remain admissible, so Dickson's conjecture would realize each phase infinitely often, as in the linked spacing argument. This does not prove such actual consecutive-prime realizations, nor any leading-wall bound.

```js

const W=["1121221112111","1121222121112","1212212211122","1221112111221","2211122122121","22111212","1212221","1222121"];
const P=[];for(let p=2;p<=180;p++)if(!P.some(q=>p%q===0))P.push(p);
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
function data(w){
 let E=[0,4];for(let a of w)E.push(E.at(-1)+6*+a);let H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 if(H.length>30)throw Error(H.length);
 const G=p=>{let e=new Set(E.map(x=>x%p)),g=Array(p).fill(0);
 for(let i=0;i<H.length;i++)if(!e.has(H[i]%p))g[H[i]%p]|=1<<i;
 let A=[...new Set(g)];return A.filter((x,i)=>!A.some((y,j)=>i!==j&&(x&y)===x));};
 return {E,H,G,F:(1<<H.length)-1};
}

function count(w,y){
 const {H,E,F}=w;
 const G=P.filter(p=>p>=5&&p<=y).map(p=>{
  const row=new Map();
  for(let r=0;r<p;r++){if(E.some(x=>x%p===r))continue;let mask=0;for(let i=0;i<H.length;i++)if(H[i]%p===r)mask|=1<<i;const old=row.get(mask);row.set(mask,old?[old[0]+1n,old[1]]:[1n,r]);}
  return {p,row};
 });
 G.sort((a,b)=>Math.max(...Array.from(b.row.keys(),pc))-Math.max(...Array.from(a.row.keys(),pc))||a.p-b.p);
 const n=G.length,known=G.map(()=>new Map()),sel=[];let visited=0;
 function f(i,m){
   if(i===n)return m===F?1n:0n;
   const k=F&~m;
   if(known[i].has(k))return known[i].get(k);
   let max=0;for(let j=i;j<n;j++)max+=Math.max(...Array.from(G[j].row.keys(),b=>pc(b&k)));
   if(max<pc(k))return 0n;visited++;
   let c=0n;for(const [g,[v]] of G[i].row)c+=v*f(i+1,m|g);known[i].set(k,c);return c;
 }
 let ans=f(0,0),m=0;if(ans)for(let i=0;i<n;i++){let v=Array.from(G[i].row).find(([g])=>f(i+1,m|g)>0);sel.push([G[i].p,v[1][1]]);m|=v[0];}
 return {ans:String(ans),sel:sel.sort((a,b)=>a[0]-b[0]),total:String(G.map(g=>[...g.row.values()].reduce((a,b)=>a+b[0],0n)).reduce((a,b)=>a*b,1n)),visited};
}

function join(w,z,d){let A=data(w),B=data(z);const E=[...A.E,...B.E.map(x=>x+d)],H=[...A.H,...B.H.map(x=>x+d)];if(H.length>30)throw Error(H.length);return {E,H,F:(1<<H.length)-1};}

const cases=W.map((w,i)=>[data(w),[47,59,47,43,59,31,31,31][i],["9296","690998","2244","1746","316175","67","230","215"][i]]);
cases.push([join(W[6],W[7],228),41,"2"],[join(W[7],W[6],192),43,"7"]);
for(const [datum,y,ans] of cases){
 const before=P[P.indexOf(y)-1];
 if(count(datum,before).ans!=="0"||count(datum,y).ans!==ans)throw Error([y,ans]);
}

```
