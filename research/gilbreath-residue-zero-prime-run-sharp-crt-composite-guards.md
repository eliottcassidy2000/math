# Exact CRT composite guards for the residue-zero prime-run ceilings

The [residue-zero gap-budget frontier](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md) gives templates of 9, 11 and 14 prime sites with gaps 6 or 12. Admissibility by itself leaves unmarked sites that could become extra primes. The [actual nine-site witness](https://github.com/eliottcassidy2000/math/blob/65e089c017ec70ce817af520167bdfbc62639f89/research/gilbreath-two-twelve-gaps-residue-zero-nine-consecutive-prime-witness.md) settles the two-exception maximum. Here the question is different: what is the smallest largest prime needed to *force every unmarked site composite by congruences*, without obstructing any marked site at the primes used?

| Gap-12 budget | Maximum admissible sites | Number of maximal shapes | Least guard cutoff by shape |
| ---: | ---: | ---: | --- |
| 2 | 9 | 2 | Both 29 |
| 3 | 11 | 2 | Both 37 |
| 4 | 14 | 2 | Both 47 |
| Unrestricted | 14 | 7 | One 43, six 47 |

The cheapest fourteen-site shape is reflection-invariant, has span 108, and uses five 12-gaps:
```
0,6,18,30,36,42,48,60,66,72,78,90,102,108
```
The congruence **n ≡ 8212207741953161 mod 13082761331670030** guards all 41 omitted even offsets with divisors at most 43 and leaves all fourteen marked offsets free of these divisors. Odd offsets from the odd start are composite by 2. This is an explicit search progression: above 43, only the fourteen named primality tests remain. It does not assert they ever all pass. The shortest-span fourteen-site templates (span 102) actually need a larger guard prime, 47. So span alone does not minimize this search modulus.

## Exact guard search

For a template with marked offsets O, take n odd. For each odd prime p and each residue r of n, discard r if it kills any marked offset. Otherwise retain the mask of unmarked even offsets it kills. The remaining options of p matter only through their masks. A valid assignment covers all omitted offsets, using at most one residue per prime. CRT realizes the chosen residues simultaneously, and any unused prime can be left unrestricted or assigned a safe residue because the underlying shape is admissible. For n larger than the bank primes, divisibility at a covered offset implies compositeness.

To test a cutoff, branch on the uncovered offset with the fewest available prime-residue choices. Any completion must cover that offset with one of the listed choices. Recurse with its prime used and its covered addresses removed. The remaining union and largest-row checks are safe pruning only. The least cutoff follows by monotonicity; a successful leaf returns an explicit CRT assignment. The replay rebuilds the old templates and checks every reported cutoff, not just the successful 43 example.

## Replay

```js
const run=()=>{

const traces=[];let w=[];
for(let x=16;x<=48;x++)if(x%5&&x%7){
 if(w.length&&x-w.at(-1)>2){traces.push(w);w=[];}w.push(x);}
traces.push(w);
const ans=Array.from({length:21},()=>({n:0,V:new Set()}));
for(const w of traces)for(const s of w){
 function go(l,B){
  if([11,13,17,19].some(p=>new Set(l.map(x=>x%p)).size===p))return;
  for(let k=B;k<ans.length;k++){let a=ans[k];if(l.length>a.n){a.n=l.length;a.V.clear();}
    if(l.length===a.n)a.V.add(l.map(x=>x-l[0]).join());}
  const z=l.at(-1);for(const d of [1,2])if(w.includes(z+d))go([...l,z+d],B+(d===2));
 }
 go([s],0);
}
if(ans.slice(0,8).map(a=>a.n).join()!=="4,8,9,11,14,14,14,14"||
 ans.slice(0,8).map(a=>a.V.size).join()!=="1,1,2,2,2,3,5,7"||ans.at(-1).n!==14||ans.at(-1).V.size!==7)throw Error("frontier");




const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251,257,263,269,271];
const compile=key=>{
 const O=key.split(",").map(x=>Number(x)*6), span=O.at(-1);
 const H=Array.from({length:span/2-1},(_,i)=>2*i+2).filter(x=>!O.includes(x)),full=(1n<<BigInt(H.length))-1n;
 const rows=primes.map(p=>{
  const covered=Array(p).fill(0n),bad=new Set(O.map(x=>x%p));
  for(let i=0;i<H.length;i++)if(!bad.has(H[i]%p))covered[H[i]%p]|=1n<<BigInt(i);
  return covered.flatMap((m,r)=>m?[[m,p,(p-r)%p]]:[]);
 });
 function solve(k,cap){
  const all=rows.slice(0,k).flat(), each=H.map((_,i)=> all.filter(([m])=>m>>BigInt(i)&1n));
  const ind=new Map(primes.map((p,i)=>[p,1n<<BigInt(i)]));
  const memo=new Set();
  function dfs(todo,used,d){
   if(!todo)return [];
   if(!d)return null;
   const id=todo.toString(16)+","+used.toString(16)+","+d;if(memo.has(id))return null;
   let q=null,uni=0n, largest=0;
   for(let t=todo;t;t&=t-1n){const i=(t&-t).toString(2).length-1;const c=each[i].filter(([,p])=>!(ind.get(p)&used));if(!c.length)return null;if(!q||c.length<q.length)q=c;
       for(const [m] of c){uni|=m; largest=Math.max(largest,(m&todo).toString(2).replace(/0/g,"").length);}}
   if((todo&uni)!==todo||todo.toString(2).replace(/0/g,"").length>d*largest)return null;
   q.sort((a,b)=>(b[0]&todo).toString(2).replace(/0/g,"").length-(a[0]&todo).toString(2).replace(/0/g,"").length);
   for(const [m,p,r] of q){const w=dfs(todo&~m,used|ind.get(p),d-1);if(w)return [[p,r],...w];}
   memo.add(id);return null;
  }
  return dfs(full,0n,cap);
 }
 let lo=1,hi=primes.length;
 while(lo<hi){const t=(lo+hi)>>1;if(solve(t,t))hi=t;else lo=t+1;}
 const certificate=solve(lo,lo);
 return {O,holes:H.length,threshold:primes[lo-1],certificate};
};
return [2,3,4,7].map(b=>[b,[...ans[b].V].map(compile)]);

};
const r=run(), expected=[[2,[29,29]],[3,[37,37]],[4,[47,47]],[7,[47,47,47,43,47,47,47]]];
if(JSON.stringify(r.map(([b,T])=>[b,T.map(x=>x.threshold)]))!==JSON.stringify(expected))
 throw Error("cutoff table");
for(const [,T] of r)for(const {O,threshold,certificate} of T){
 let b=1n,m=2n, seen=new Set();
 for(const [p,r] of certificate){if(seen.has(p))throw Error("repeated prime");seen.add(p);
  const v=BigInt(p);while(b%v!==BigInt(r))b+=m;m*=v;
 }
 if(Math.max(...seen)!==threshold ||
  O.some(o=>[...seen].some(p=>(b+BigInt(o))%BigInt(p)===0n)))throw Error("blocked marked point");
 for(let u=2;u<O.at(-1);u+=2)if(!O.includes(u)&&![...seen].some(p=>(b+BigInt(u))%BigInt(p)===0n))
  throw Error("unguarded hole");
 if(threshold===43&&O.length===14&&(b!==8212207741953161n||m!==13082761331670030n))
  throw Error("CRT claim");
}
```
