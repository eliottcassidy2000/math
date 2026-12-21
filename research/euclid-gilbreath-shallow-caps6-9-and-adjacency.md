# Shallow Gilbreath caps six through nine: exact admissible lengths

Continue [the cap-four and cap-five extremal search](https://github.com/eliottcassidy2000/math/blob/7f6e40b85674d4b2a1bf7550458552e86e7d501e/research/littlewood-gilbreath-shallow-cap4-cap5-sharp-tuples-and-adjacency-guards.md). A shallow tape has integer half-gaps between 1 and B, with adjacent half-gaps differing by at most one. The exact maxima for all-prime admissible tapes are:

    Cap   length   tapes up to reverse   first wheel cutoff attaining length bound
    6  32  2  13
    7  33  3  13
    8  57  1  23
    9  57  2  23

The jump to 57 at cap eight is real, while adding 9 does not increase length. A prime sieve from 11 through 16,290,089 yielded just 11 as the actual consecutive-prime maximum at each cap 4 through 9, uniquely from 55,787 through 55,849. The all-prime admissible constructions do not certify an actual occurrence.

For cap six, the two extremal words require smallest standalone CRT guard primes through 53 and 47. At cap seven the three cutoffs are 59, 59 and 53. The cap-eight and cap-nine guard cutoffs are not claimed. All exact admissible maxima would be realized by consecutive primes under Dickson's conjecture: choose one fresh prime greater than the full span per skipped odd site and CRT-fix that site to be divisible by its guard. No guard then hits a marked site, and the marked linear forms stay admissible at primes not used by the guards. This is conditional, not an unconditional prime-gap bound at the displayed maximum.

## Exact verification

The upper bound enumerates every start avoiding 3,5,7,11 and walks through the marker residues of the next wheel primes. A branch dies only when a wheel prime has all residues occupied. Bare necessity of the wheel bound for actual consecutive primes applies when the prime start exceeds the wheel cutoff; the finite replay covers all starts from 11. The artificial length cutoff is 100; every branch stops earlier with each displayed certificate wheel. A final all-prime test uses primes up to the number of marks; larger primes are automatic. The guard replay independently branches on a skipped site with the fewest available covering residues, enforcing one residue per guard prime.

```js
function solve(B,stop,P=[13,17,19,23,29,31,37,41,43,47,53,59,61,67]) {
 const Q=1155, full=P.map(p=>(1n<<BigInt(p))-1n), mask=P.map(p=>Array.from({length:2*B*(stop+1)},(_,i)=>1n<<BigInt(i%p)));
 const ok=Array.from({length:Q},(_,i)=>Boolean(i%3&&i%5&&i%7&&i%11)), Ls=Array.from({length:Q},(_,i)=>Array.from({length:B+1},(_,g)=>Array.from({length:B},(_,d)=>d+1).filter(h=>(g===0||Math.abs(h-g)<=1)&&ok[(i+2*h)%Q])));
 let max=0, finals=new Map, steps=0, cuts=0;const word=[], len=P.length, u=Array((stop+1)*len).fill(0n);
 function dfs(r,g,s,L){
  steps++;if(L>max){max=L;finals=new Map();}
  if(L===max&&finals.size<500){const k=word.join(',');if(!finals.has(k))finals.set(k,word.slice());}
  if(L===stop){cuts++;return;}
  for(const h of Ls[r][g]){
   const a=s+2*h;let k=0,j=L*len;
   for(;k<len;k++){const v=u[j+k]|mask[k][a];u[j+k+len]=v;if(v===full[k])break;}
   if(k!==len)continue;
   word.push(h);dfs((r+2*h)%Q,h,a,L+1);word.pop();
  }
 }
 for(let r=0;r<Q;r++)if(ok[r]){u.fill(1n,0,len);dfs(r,0,0,0);}
 function adm(w){let S=[0];for(let x of w)S.push(S.at(-1)+x);for(let p=3;p<=S.length;p++){if(Array.from({length:p-2},(_,i)=>i+2).some(x=>p%x===0))continue;if(new Set(S.map(x=>x%p)).size===p)return false;}return true;}
 return {B,max,steps,cuts,total:finals.size,admissible:[...finals.values()].filter(adm)};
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

for(const [B,L,n,p] of [[6,32,4,13],[7,33,6,13],[8,57,2,23],[9,57,4,23]]){
 const P=[13,17,19,23].filter(q=>q<=p),v=solve(B,100,P);
 if(v.cuts||v.max!==L||v.admissible.length!==n)throw Error("upper or witness");
 if(p!==13&&solve(B,100,P.slice(0,-1)).max<=L)throw Error("earlier wheel");
 if(p===13&&solve(B,100,[]).max<=L)throw Error("earlier wheel");
 const ws=v.admissible.filter(w=>w.join()<=w.slice().reverse().join());
 if(B<=7){
  const got=ws.map(w=>guard(w).tries.at(-1).q).sort((a,b)=>a-b).join();
  if(got!==(B===6?"47,53":"53,59,59"))throw Error("guard cutoff");
 }
}
const N=16290089,s=new Uint8Array(N+1);s[1]=1;
for(let p=2;p*p<=N;p++)if(!s[p])for(let j=p*p;j<=N;j+=p)s[j]=1;
for(let B=4;B<=9;B++){
 let prev=11,last=0,length=0,best=0,first=-1,count=0,seed;
 for(let q=13;q<=N;q+=2)if(!s[q]){
  const h=(q-prev)/2;
  if(h>B)length=0;
  else {if(!length||Math.abs(h-last)>1){length=1;seed=prev}else length++;
   if(length>best){best=length;first=seed;count=1}else if(length===best)count++;}
  prev=q;last=h;
 }
 if(best!==11||first!==55787||count!==1)throw Error("actual scan");
}
```

Cap-six/seven explicit guarded exemplars, in half-offset coordinates:
```json
[{"B":6,"w":[1,2,3,4,3,3,2,3,4,5,4,5,4,3,2,3,4,3,2,3,3,3,4,3,2,3,4,5,4,5,6,6],"T":111,"p":53,"guard":[[3,2],[29,4],[5,2],[37,12],[41,27],[13,2],[7,5],[43,24],[23,8],[11,9],[17,2],[47,32],[19,7],[31,22],[53,35]]},{"B":6,"w":[1,2,3,4,3,3,2,3,4,5,4,5,4,3,2,3,4,3,2,3,3,4,3,3,2,3,4,5,4,5,6,6],"T":111,"p":47,"guard":[[3,2],[29,4],[7,5],[37,12],[5,2],[41,27],[43,24],[13,2],[31,5],[23,8],[47,37],[11,9],[19,12],[17,11]]},{"B":7,"w":[7,6,5,4,3,3,2,3,4,5,4,5,4,3,2,3,4,3,2,3,3,4,3,3,2,3,4,5,4,5,6,6,7],"T":130,"p":59,"guard":[[3,2],[13,1],[41,12],[29,16],[5,4],[7,3],[37,15],[43,36],[47,14],[19,5],[11,10],[53,15],[17,6],[59,48],[31,3],[23,20]]},{"B":7,"w":[1,2,3,4,3,3,2,3,4,5,4,5,4,3,2,3,4,3,2,3,3,3,4,3,2,3,4,5,4,5,6,6,7],"T":118,"p":59,"guard":[[5,2],[29,4],[3,2],[7,5],[37,12],[41,27],[43,24],[13,2],[11,9],[23,8],[47,20],[31,22],[53,35],[17,2],[59,20],[19,7]]},{"B":7,"w":[1,2,3,4,3,3,2,3,4,5,4,5,4,3,2,3,4,3,2,3,3,4,3,3,2,3,4,5,4,5,6,6,7],"T":118,"p":53,"guard":[[3,2],[5,2],[29,4],[7,5],[37,12],[41,27],[43,24],[13,2],[11,9],[31,22],[47,36],[19,12],[17,11],[23,8],[53,8]]}]
```

These are shallow entry bounds only, not control of the moving Gilbreath boundary.
