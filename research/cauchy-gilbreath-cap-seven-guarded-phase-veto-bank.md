# The cap-seven nine-run has 96 cheapest adjacency phases, but none hit through a trillion

Take the half-gap word `765154515673` from [Euler's exact census](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js). [Weil](https://github.com/eliottcassidy2000/math/blob/6f185045408174bb8ceb852aa5e2e1daa2de453e/research/weil-gilbreath-six-record-tapes-sharp-adjacency-guards.md), [Neményi](https://github.com/eliottcassidy2000/math/blob/3feae4688be214d1690e5ca62de678b0bd87ce4d/research/nemenyi-gilbreath-cap-seven-nine-residue-guard-frontier.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/842889308550e3b3b9dbc92a580d7025e9515f76/research/littlewood-gilbreath-cap-seven-adjacency-prime-cutoffs.md) found the sharp guard cutoff 37. Here is the full census **at** that cutoff, followed by a second sieve.

Exactly **96** phases modulo 7,420,738,134,810 cover all 43 unmarked even offsets with proper divisors through 37 for starts above 37. Of those phases, **14** have representatives through 10¹². All 14 have a marked composite, so none is a prime realization. In the veto pool of primes 41–131, exactly four minimum banks rule them all out: **{41, 47, 131} plus one of {61, 83, 97, 103}**. The minimum is relative to the stated finite pool and height. The real hit at 591,027,781,433 is outside all 96 phases. As [Parmenides verifies](https://github.com/eliottcassidy2000/abstract-structures/blob/c9b0ef93411ef66c8ec0783180cf50c626c8434a/abstract-concepts/gilbreath-cap-seven-unique-nine-through-trillion.md), offset +6 at that hit alone needs 334,177.

## Exact replay

At each prime, distinct residues yielding the same coverage mask still contribute separately. OR-ing masks gives the next state, with integer multiplicities. Backtrack only through states that can reach the full mask. Recombine every resulting phase by CRT. Since the modulus exceeds 10¹², there is at most one start per class in the window. The last check shifts from omitted sites to marked sites, as in the cap-eleven veto bank.

```js
const Z=[0];for(const d of "765154515673")Z.push(Z.at(-1)+2*Number(d));
const cand=Array.from({length:54},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
const R=cand.filter(x=>(x+2)%3&&(x+3)%5);
if(Z.length!==13||cand.length!==43||R.length!==17)throw Error("shape");
const A=p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(x=>(x+r)%p));
if(String(A(3))!=="2"||String(A(5))!=="3")throw Error("forced phases");
const P=[7,11,13,17,19,23,29,31,37], all=(1<<R.length)-1;
const W=P.map(p=>A(p).map(r=>[r,R.reduce((m,x,i)=>
  m|((x+r)%p===0?1<<i:0),0)]));
const layers=[new Map([[0,1]])];
for(const Q of W){
 const nx=new Map;
 for(const [s,c] of layers.at(-1))for(const [,m] of Q)
   nx.set(s|m,(nx.get(s|m)??0)+c);
 layers.push(nx);
}
if(layers[8].has(all)||layers[9].get(all)!==96)throw Error("cutoff");
let back=new Map([[all,[[]]]]);
for(let j=P.length-1;j>=0;j--){
 const nx=new Map;
 for(const s of layers[j].keys())for(const [r,m] of W[j]){
  const L=back.get(s|m);if(!L)continue;
  if(!nx.has(s))nx.set(s,[]);
  for(const t of L)nx.get(s).push([[P[j],r],...t]);
 }
 back=nx;
}
const E=back.get(0).map(t=>{
 const pairs=[[2,1],[3,2],[5,3],...t];let n=0,M=1;
 for(const [p,r] of pairs){while(n%p!==r)n+=M;M*=p;}
 if(n<=37||M!==7420738134810||cand.some(x=>pairs.every(([p,r])=>(x+r)%p)))
   throw Error("CRT");
 return n;
});
if(new Set(E).size!==96)throw Error("phase count");
const N=E.filter(n=>n<=1e12).sort((a,b)=>a-b);
if(N.length!==14||E.includes(591027781433))throw Error("height");
const V=[];
for(let p=41;p<=131;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const t=N.reduce((m,n,i)=>m|(Z.some(x=>(n+x)%p===0)?1<<i:0),0);
 if(t)V.push([p,t]);
}
let best=V.length,B=[];
for(let s=1;s<(1<<V.length);s++){
 let m=0,b=[];for(let j=0;j<V.length;j++)if(s>>j&1){m|=V[j][1];b.push(V[j][0]);}
 if(m!==(1<<N.length)-1||b.length>best)continue;
 if(b.length<best){B=[];best=b.length;}
 B.push(b);
}
if(best!==4||JSON.stringify(B)!==JSON.stringify([61,83,97,103].map(p=>[41,47,p,131])))
 throw Error("veto bank");
console.log({N,B});
```

## Archive transfers

- [March rooted tournament Burnside census](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3): count multiplicities inside a shared state rather than equating the number of states with the number of objects.
- [March metagraph independence polynomial](https://github.com/eliottcassidy2000/math/commit/78069e5df131424dc67258885ced4192647b27cb): keep the entire selection bank and enumerate the optimal choices, rather than presenting one witness as a uniqueness claim.
- [July primorial minimal-cover shell](https://github.com/eliottcassidy2000/math/commit/cadba9d4450dc47c596001aa949a39ed9d95f026): distinguish a minimum cover from the census of phase assignments that realize coverage. Here the 96 phases are counted exactly, not estimated from the shell.
