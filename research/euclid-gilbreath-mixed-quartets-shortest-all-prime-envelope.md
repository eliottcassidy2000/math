# An all-prime envelope at the sharp cap and shortest length

The [sharp cap-eleven mixed-quartet theorem](https://github.com/eliottcassidy2000/math/blob/5cf4fc0376113e584a8350b5df9a2736df6a1289/research/heraclitus-gilbreath-mixed-quartets-joint-wheel-through23.md) has minimum tape length 76 under the wheel through 23. Its displayed shortest bridge covers all residues mod 29, 31 and 37 once the sixteen branch tapes are put in one envelope. The three bridges below avoid that loss **without increasing either the cap or the length**.

Keep the same windows 277–295 and 340–361 and incoming histories 5424 and 4243. Each core is independently any of 335,353,515,533, with common suffixes 34 and 424 respectively. All sixteen full tapes have 76 gaps, a common fourth-row word, and final state (9,1,0,0). They each retain 77 sites; their union has **81** sites and omits at least one residue class at every prime. Thus a CRT progression preserves the whole envelope against any chosen finite wheel. It has the same root phases (7,16,2,19) mod (13,17,19,23), and the new phases (7,9,3) mod (29,31,37).

## Exact replay

```js
const bridge=[[10,11,10,5,10,11,10,11,9,9,10,9,11,10,11,10,11,10,9,5,9,9,10,11,10,11,10],[11,10,11],[11,10,8,7,11,10,9,11,10,8,10,11,9,9,10,11,10,11,10,11,7,11,9,10,11,10,9]];
const phase={"2":1,"3":2,"5":2,"7":2,"11":10,"13":7,"17":16,"19":2,"23":19,"29":7,"31":9,"37":3,"41":27,"43":19,"47":1,"53":21,"59":15,"61":35,"67":31,"71":3,"73":5,"79":3};
const digits=x=>Array.from(x,Number);
const records=[];
for(let x of ["335","353","515","533"])for(let y of ["335","353","515","533"]){
 let w=[...bridge[0],...digits("5424"+x+"34"),...bridge[1],...digits("4243"+y+"424"),...bridge[2]];
 if(w.length!==76||Math.max(...w)!==11)throw Error("length/cap");
 let s=0,sites=[0],E=[],word="";
 for(let g of w){sites.push(s+=g);let x=g,a=[g];for(let y of E)a.push(x=Math.abs(x-y));if(a.length===5)word+=a.pop();E=a;}
 if(s!==625||E.join()!=="9,1,0,0")throw Error("endpoint");
 records.push({sites,word});
}
const U=[...new Set(records.flatMap(x=>x.sites))];
if(U.length!==81||new Set(records.map(x=>x.word)).size!==1)throw Error("common observation");
for(let p=2;p<=U.length;p++){
 let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
 if(prime&&(phase[p]===undefined||U.some(s=>(phase[p]+2*s)%p===0)))throw Error("envelope "+p);
}
const uncovered=Array.from({length:626},(_,s)=>s).filter(s=>Object.entries(phase).every(([p,r])=>(r+2*s)%p));
if(uncovered.filter(s=>!U.includes(s)).length!==82||records.some(x=>uncovered.filter(s=>!x.sites.includes(s)).length!==86))throw Error("guards");
```

## Conditional prime-adjacency interpretation

Fix the displayed root phases at every prime up to 81. There are 82 surviving offsets outside the common envelope. Assign each a distinct fresh prime greater than 1250 and set the root so it divides that point. These congruences guard the same 82 positions for every branch, and none hits an envelope site: two distinct physical offsets differ by at most 1250. The four extra skipped positions inside the envelope differ by branch; put separate fresh prime guards on those four for each selected branch. The retained tuple of 77 linear forms on its resulting progression remains admissible. At primes dividing the progression modulus all its values are nonzero by construction; every other prime exceeds 81 and the tuple cannot fill its residue classes. Therefore Dickson's conjecture would realize each tape on its **own** progression as a consecutive-prime block. The calculation supplies an admissible envelope and conditional construction, not an actual prime occurrence.

Minimality of cap 11 and length 76 follows from the weaker joint-wheel lower bound; the extra all-prime condition cannot improve either.
