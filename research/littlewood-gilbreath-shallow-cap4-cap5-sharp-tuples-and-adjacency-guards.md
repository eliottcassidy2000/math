# Sharp shallow capped prime-tuple wheels and exact adjacency guards

For positive half-gaps h at cap B, ask for |h_(i+1)−h_i|≤1, i.e. binary entry at the first difference row. [The cap-four and cap-five wheel bounds](https://github.com/eliottcassidy2000/math/blob/78e2f756bb3a18a8befd2b1062e0cbcf3b4ca508/research/nemenyi-gilbreath-capped-shallow-entry-prime-wheel-gates.md) are **sharp as all-prime tuple-admissibility bounds**: 22 and 31 half-gaps, respectively. For each cap there is only one extremal word up to reversal. To force these extremizers to be consecutive with a single set of CRT compositeness marks on every skipped odd site requires primes through **23** and **41**, respectively, and those cutoffs are attained. Under Dickson's prime-tuples conjecture these bounds would be attained by genuine consecutive primes. No actual occurrence at either maximum is claimed.

## Extremal words and guards

Each word lists half-gaps. For each guard (p,r), require the base prime v to satisfy v+2r≡0 (mod p); no marked prime offset is then divisible by p. Every skipped odd site is covered by at least one guard. Even sites are already composite for a large odd base. Reflection preserves all minimal guard cutoffs by replacing r by total half-span minus r modulo p.
```
B=4, length=22, full span=120
1 2 1 2 3 4 3 2 3 4 3 3 3 2 3 4 3 2 3 4 3 2
guards (p,r): (3,2) (13,11) (7,5) (5,2) (23,10) (17,15) (19,7) (11,8)

B=5, length=31, full span=188
3 3 4 3 2 1 2 3 4 3 3 3 2 3 4 3 2 3 4 5 4 5 4 3 2 3 3 4 3 2 1
guards (p,r): (3,2) (5,2) (31,9) (7,5) (19,4) (41,8) (37,8) (13,1) (11,8) (17,7) (29,12)
```

All-prime admissibility of an L-gap word needs only primes at most L+1: there are L+1 marked offsets, so larger primes cannot have every residue covered. The wheel enumeration retains exact residues mod 3·5·7·11 and carries visited-offset masks independently at 13 through 37, which is more than sufficient at the attained lengths. It discards words only when a prime has all of its residues occupied. The maximum path length is below the depth-35 safety cap, so no branch is stopped prematurely.

For the guard check, replace physical offset 2j by its half-coordinate j. Each allowed residue class modulo p defines one subset of the skipped sites, and at most one such subset may be used per prime. Branch on an uncovered site with the fewest still-available guards. Exhaustion at 19 or 37 proves the respective smaller cutoff impossible. The negative cases are small: 2 and 6 search nodes. This is a cutoff for standalone CRT guards, not a claim that composites with larger least factors cannot occur.

For conditional realization, choose v=v₀+Mt with M equal to twice the product of the guard primes, v₀ odd, and v₀ satisfying the displayed marks by CRT. At primes dividing M all marked v+2j are coprime to that prime. At primes not dividing M, the tuple remains admissible because multiplication by M is invertible and the original offset tuple avoids some residue. Dickson therefore gives infinitely many t for which all marked v+2j are prime. Beyond the finite exceptions v+2j≤p, the guarded sites are composite; thus the marked primes are consecutive. This uses adjacency genuinely, but only conditionally and only for this shallow cap model.

## Exact replay

```js
function solve(B,stop){
 const Q=1155, use=[13,17,19,23,29,31,37], full=use.map(p=>(1n<<BigInt(p))-1n), mask=use.map(p=>Array.from({length:361},(_,i)=>1n<<BigInt(i%p)));
 const ok=Array.from({length:Q},(_,i)=>i%3&&i%5&&i%7&&i%11),Ls=Array.from({length:Q},(_,i)=>Array.from({length:B+1},(_,g)=>Array.from({length:B},(_,d)=>d+1).filter(h=>(g===0||Math.abs(h-g)<=1)&&ok[(i+2*h)%Q])));
 let max=0, count=0, finals=new Map, steps=0;const word=[];
 function dfs(r,g,s,L,S){
  steps++;if(L>max){max=L;finals=new Map();}
  if(L===max){const k=word.join('');if(!finals.has(k))finals.set(k,{r,s,word:word.slice()});}
  if(L===stop)return;
  for(const h of Ls[r][g]){
   const u=s+2*h, M=S.map((a,i)=>a|mask[i][u]);
   if(M.some((x,i)=>x===full[i]))continue;
   word.push(h);dfs((r+2*h)%Q,h,u,L+1,M);word.pop();
  }
 }
 for(let r=0;r<Q;r++)if(ok[r])dfs(r,0,0,0,use.map(()=>1n));
 return {B,max,steps,total:finals.size,finals:[...finals.values()]};
}
function guard(w){
 const A=[0];for(const h of w)A.push(A.at(-1)+h);const mark=new Set(A),T=A.at(-1),holes=Array.from({length:T+1},(_,i)=>i).filter(i=>!mark.has(i));
 const all=(1n<<BigInt(holes.length))-1n,P=[];
 for(let n=3;n<=300;n+=2)if(P.every(x=>n%x.p)) {
  const opts=[];
  for(let r=0;r<n;r++)if(A.every(x=>x%n!==r)){
    let m=0n;holes.forEach((x,i)=>{if(x%n===r)m|=1n<<BigInt(i)});
    if(m)opts.push([r,m]);}
  P.push({p:n,opts});}
 function check(q){
  const ps=P.filter(x=>x.p<=q),inv=holes.map((_,i)=>ps.flatMap(({opts},j)=>opts.filter(([r,m])=>m>>BigInt(i)&1n).map(([r,m])=>[j,r,m]))),seq=[];let nodes=0;
  function dfs(done,used){
   nodes++;if(done===all)return true;
   let opt=null;
   for(let i=0;i<holes.length;i++)if(!(done>>BigInt(i)&1n)){
    let l=inv[i].filter(([j])=>!(used>>BigInt(j)&1n));if(!l.length)return false;
    if(!opt||l.length<opt.length)opt=l;}
   for(const [j,r,m] of opt){seq.push([ps[j].p,r]);if(dfs(done|m,used|(1n<<BigInt(j))))return true;seq.pop();}
   return false;
  }
  return {q,ok:dfs(0n,0n),seq,nodes};
 }
 const tries=[];for(const {p} of P){const v=check(p);tries.push(v);if(v.ok)break;}
 return {T,holes,tries};
}
for(const [B,peak,prime] of [[4,22,23],[5,31,41]]){
 const s=solve(B,35);
 if(s.max!==peak||s.total!==2||s.finals[0].word.join()!==s.finals[1].word.slice().reverse().join())
  throw Error("wheel");
 const x=guard(s.finals[0].word),y=x.tries.at(-1);
 if(y.q!==prime||!y.ok||x.tries.at(-2).ok)throw Error("guard cutoff");
 console.log({B,peak,prime,guards:y.seq});
}
```

This distinguishes three regimes: actual unconditional prime records of length 11 through the prior finite scan; unconditional all-prime and wheel upper bounds 22/31; exact conditional consecutive-prime realizability. No deeper moving cap or proof of Gilbreath follows.
