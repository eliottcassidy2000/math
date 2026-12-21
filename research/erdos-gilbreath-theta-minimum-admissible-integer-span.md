# The shortest admissible additive theta has total span 9,738

**FINITE-EXACT CRT result, conditional prime lift.** Keep the six tapes of the [actual consecutive-prime theta](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md), but ask for a common translated *integer-additive* placement of all six intervals. The smallest total span with compatible intervals and an admissible set of retained prime forms is **9,738**, allowing mixed wheel phases. This minimizes the joint row and column layout; it differs from minimizing the row displacement alone in the [local translation spectrum](https://github.com/eliottcassidy2000/math/blob/4969993b4750b94da903df72a3f82010ef5897b1/research/weil-gilbreath-theta-exact-common-translation-spectrum.md).

Use the tape numbering in the replay below. A minimizing placement, as integer offsets from a shared parameter, is
\[
\begin{array}{c|rrr}
\text{tape indices}&0&2&1\\\hline
\text{prefix 3263}&1320&6930&9660\\
\text{prefix 5423}&0&5610&8340
\end{array}
\]
Here the header gives the top-row tape indices; underneath each of them, the other prefix uses the same signed suffix as in the top row. The row displacement is 1,320; the six retained 79-position intervals have maximum endpoint 9,738. The exact residue of the shared origin can be chosen as follows:
\[
\begin{array}{c|rrrrrrrrrrrrrrrrrr}
p&2&3&5&7&11&13&17&19&23&29&31&37&41&43&47&53&59&61\\
x\bmod p&1&1&1&5&7&7&10&13&21&5&5&25&1&11&5&2&3&4.
\end{array}
\]
These residues avoid every retained site at the indicated primes. There are 66 retained forms, so larger primes cannot cover every residue. To force every skipped position composite, choose a different prime larger than 9,738 for each unretained even offset in the six intervals and set the shared origin to minus that offset at its selected prime. Distinct retained offsets cannot be hit by those large primes, and the intervals do not intersect. The ordinary CRT gives the progression. Dickson's conjecture would make the 66 retained forms simultaneously prime infinitely often on that progression. We do not claim any actual prime placement at this span; small retained primes are excluded when using the admissible-family criterion.

## Exhaustive lower bound

For every one of the six offset sets, the only safe root phase modulo \(2,3,5\) is 1 mod 30. Two distinct roots are therefore separated by a positive multiple of 30. An overlap could only happen at distance 30 or 60. Directly comparing the overlap sets for every ordered pair eliminates both: at +30 the later root is not a retained site, while at +60 the relative first three sites of the earlier suffix are \(0,6,18\), incompatible with either later prefix. Coincident roots are impossible because all six tapes are distinct and must be consecutive on the same interval.

Translate the lowest root to zero. Order columns by their roots and, if necessary, swap rows. Divide the root shifts by 30. Then the six roots are \(0,b,c,a,a+b,a+c\) with \(0<b<c,\ a>0\), all pairwise separated by at least 3. For proposed outer root span \(N=a+c\), separation amounts to \(a,b,c-b\ge3\) and \(|a-b|,|a-c|,|a-(c-b)|\ge3\). Enumerate the six column permutations and both row orders. The bitset replay below tests all smaller spans and the first successful witness. The five modular filters from 7 through 19 leave only nine candidates through the successful placement; the 23 test leaves one. All primes through 61 pass for that one.

```js
const W=["3263453436","3263615436","3263435436","5423453436","5423615436","5423435436"];
const T=W.map(w=>[...w].reduce((r,x)=>(r.push(r.at(-1)+2*Number(x)),r),[0]));
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61];
const perm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
for(const t of T)for(const p of [2,3,5]){
 const a=Array.from({length:p},(_,i)=>i).filter(i=>t.every(x=>(i+x)%p));
 if(a.join()!=="1")throw Error("base phase");
}
for(const x of T)for(const y of T)for(const d of [30,60])
 if(x.filter(v=>v>=d).join()===y.filter(v=>v+d<=78).map(v=>v+d).join())throw Error("overlap");
const A=P.slice(0,8).map(p=>Array.from({length:p},(_,i)=>T.map(t=>
 Array.from({length:p},(_,x)=>x).reduce((m,x)=>t.every(y=>(x+30*i+y)%p)?m|(1<<x):m,0))));
let win=null;
outer:for(let N=15;N<=322;N++)for(let a=3;a<=N-6;a++)for(let b=3;b<=N-a-3;b++){
 const c=N-a;
 if(Math.abs(a-b)<3||Math.abs(a-c)<3||Math.abs(a-(c-b))<3)continue;
 for(const pp of perm)for(let s=0;s<2;s++){
  let pass=true;const rs=[];
  for(let z=0;z<A.length;z++){const p=P[z],L=A[z],u=3*s,v=3-u;
   const x=L[0][u+pp[0]]&L[b%p][u+pp[1]]&L[c%p][u+pp[2]]&
     L[a%p][v+pp[0]]&L[(a+b)%p][v+pp[1]]&L[N%p][v+pp[2]];
   if(!x){pass=false;break;}rs.push(31-Math.clz32(x&-x));}
  if(!pass)continue;
  const F=[0,b,c,a,a+b,N].flatMap((x,i)=>T[(s^(i>=3))*3+pp[i%3]].map(y=>30*x+y));
  for(let z=A.length;z<P.length;z++){
   const p=P[z],Y=new Set(F.map(x=>(p-x%p)%p));
   if(Y.size===p){pass=false;break;}
   rs.push(Array.from({length:p},(_,i)=>i).find(i=>!Y.has(i)));}
  if(pass){win=[N,a,b,c,pp,s,rs];break outer;}
 }
}
if(JSON.stringify(win)!=="[322,44,187,278,[0,2,1],1,[5,7,7,10,13,21,5,5,25,1,11,5,2,3,4]]")throw win;
```
