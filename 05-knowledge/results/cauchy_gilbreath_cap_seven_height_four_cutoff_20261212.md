# Gap-fourteen Gilbreath cones drop below four at depth 51

Every window of 52 consecutive prime gaps at most 14, starting at a prime above 5, has half-gap apex at most 3. The cutoff 51 is **sharp for full residue admissibility**, with six oriented 51-gap words at depth 50 ending in 4. It is not asserted sharp for actual prime windows. Unlike the cap-six theorem, the remaining height 3 is not excluded here.

## Shallow gate

Write \(D(a)_i=|a_{i+1}-a_i|\) and let the initial half-gaps be in \(\{1,\dots,7\}\). For a four-gap word, compute its five prime-site offsets (including 0). The 731 words that omit at least one residue modulo both 3 and 5 give \(D^3\le4\). For comparison, the mod-3-only bank has four offenders: `1666`, `6166`, `6616`, `6661`. In each all four ordinary gaps equal 2 modulo 5, so their five sites exhaust that modulus. Thus the modulus-5 cut is a genuine arithmetic gate, not a generic contraction of absolute differences.

## Maximum-ancestor graph and exact filter

If a later apex is 4, the entire row-3 ancestor interval must use only 0 and 4: a 4 needs parents 0 and 4, and a 0 equates its parents, so the extreme alphabet propagates across overlapping parents. After division by 4 the remaining evolution is binary XOR, with the normalized apex given by the Pascal entries indexed by submasks of the remaining depth.

Use states (starting residue, first three half-gaps) mod 15015, and an edge for each admissible fourth half-gap giving a row-3 bit. The graph has 77,543 states, 50,546 edges, and a longest directed path of 81 edges. The wheel enforces the unit condition at 3, 5, 7, 11, 13. Track prime-site offsets in the path and immediately reject any prefix covering every residue at another prime. This is a one-sided test: extending cannot restore a missing residue once that residue has been visited, nor undo complete coverage. The two filters differ: even an admissible path can have a zero terminal Pascal read.

At most 85 marked sites can occur (three initial gaps and at most 81 edge extensions). No prime above 83 can have all its classes covered by one such word. The search makes 796,529 residue-tagged visits. A last possible raw depth is 51, but no such path gives a height 4 there. Exactly six words, constituting three reversal pairs, attain height 4 at depth 50 and pass all prime-residue tests:

- `234567212345676545616545676561216567654567234321276`
- `345672123456765456165456765612165676545672343212765`
- `545672123456765456165456765612165676545672343212765`
- `567212343276545676561216567654561654567654321276543`
- `567212343276545676561216567654561654567654321276545`
- `672123432765456765612165676545616545676543212765432`

For actual primes above 83 all residue tests are necessary. For starting primes 7 through 83, direct prime enumeration checks the same statement. Thus the bound is unconditional for the stated capped prime windows. Full residue admissibility of the six words is not a proof that any occurs among actual consecutive primes. In particular, no unconditional Gilbreath pointwise statement follows from this capped result.

## Replay

```js
function sweep4(){
 const P=[3,5,7,11,13],W=15015,V=new Uint8Array(W),G=new Map(),key=(x,a,b,c)=>x*343+(a-1)*49+(b-1)*7+c-1;
 for(let i=0;i<W;i++)V[i]=+P.every(p=>i%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=7;a++){const y=(x+2*a)%W;if(!V[y])continue;for(let b=1;b<=7;b++){const z=(y+2*b)%W;if(!V[z])continue;for(let c=1;c<=7;c++){const t=(z+2*c)%W;if(!V[t])continue;const e=[];for(let d=1;d<=7;d++){if(!V[(t+2*d)%W])continue;const e1=Math.abs(a-b),e2=Math.abs(b-c),e3=Math.abs(c-d),k=Math.abs(Math.abs(e1-e2)-Math.abs(e2-e3));if(k===0||k===4)e.push([key(y,b,c,d),d,+(k===4)]);}G.set(key(x,a,b,c),e)}}}
 const Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
 const indeg=new Map([...G.keys()].map(k=>[k,0])),L=new Map();
 for(const E of G.values())for(const [v] of E)indeg.set(v,indeg.get(v)+1);
 const roots=[...G.keys()].filter(k=>indeg.get(k)===0);let longest=0;
 for(let i=0;i<roots.length;i++)for(const [v] of G.get(roots[i])){
   const n=1+(L.get(roots[i])??0);L.set(v,Math.max(n,L.get(v)??0));longest=Math.max(longest,n);
   indeg.set(v,indeg.get(v)-1);if(indeg.get(v)===0)roots.push(v);
 }
 if(roots.length!==G.size||longest!==81)throw Error("wheel graph");
 const a=[],sites=[],bits=[],bank=new Set();let max=0,ncalls=0,total=0,wmax=0,ex=null;
 function walk(k,x){
   if(++ncalls>30000000)throw Error("limit");
   for(const [v,g,b] of G.get(k)){
    const s=sites.at(-1)+2*g;
    const n=bits.length,nn=sites.length+1;
    sites.push(s);
    if(Q.some(p=>p<=nn&&new Set(sites.map(x=>x%p)).size===p)){sites.pop();continue;}
    if(n+3>wmax)wmax=n+3;
    bits.push(b);a.push(g);let z=0;
    for(let t=n;;t=(t-1)&n){z^=bits[t];if(!t)break;}
    if(z&&n+3>=max){if(n+3>max){bank.clear();total=0;max=n+3;ex={x,w:a.join("")}} bank.add(a.join(""));total++;}
    walk(v,x);a.pop();bits.pop();sites.pop();
   }
 }
 for(const k of G.keys()){
  let x=k/343|0; a.push((k%343/49|0)+1,(k%49/7|0)+1,k%7+1);sites.push(0,2*a[0],2*(a[0]+a[1]),2*(a[0]+a[1]+a[2]));
  walk(k,x);sites.length=0;a.length=0;
 }
 return {ncalls,max,total,wmax,ex,bank:[...bank].sort()};
}

function apex(v){while(v.length>1)v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));return v[0]}
for(let k=0;k<7**4;k++){
 const a=Array.from({length:4},(_,i)=>1+(k/7**i|0)%7),s=[0];
 for(const g of a)s.push(s.at(-1)+2*g);
 if([3,5].every(p=>new Set(s.map(t=>t%p)).size<p)&&apex(a)>4)throw Error("shallow drop");
}
const r=sweep4();
if(r.ncalls!==796529||r.max!==50||r.total!==6||r.wmax!==51||
   r.bank.length!==6||r.bank.some(w=>apex([...w].map(Number))!==4||
   !r.bank.includes([...w].reverse().join(""))))throw Error("late-height census");
const primes=[];
for(let n=2;n<=2000;n++)if(primes.every(p=>n%p))primes.push(n);
for(let i=0;primes[i]<=83;i++)if(primes[i]>5){
 const gaps=primes.slice(i+1,i+53).map((p,j)=>(p-primes[i+j])/2);
 if(gaps.length!==52||gaps.every(g=>g<=7)&&apex(gaps)>3)throw Error("small starts");
}
console.log(r);
```
