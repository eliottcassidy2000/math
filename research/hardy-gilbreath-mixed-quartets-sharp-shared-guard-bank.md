# Exactly 36 shared guards for the shortest mixed-quartet envelope

Using [Euclid's cap-11, 76-gap mixed-quartet witness](https://github.com/eliottcassidy2000/math/blob/073d256d0aa0e49c6acb2854c70cfd0a67d0e755/research/euclid-gilbreath-mixed-quartets-shortest-all-prime-envelope.md), fix all root phases through 81 exactly as displayed there. The 81-site envelope and the 82 still-uncovered external half-offsets are unchanged. A common composite guard is one new prime, one root phase, and it must avoid the entire envelope. **The minimum number of common new primes is 36, down from 82 singleton guards.**

Assign each exterior offset to one of its covering primes. This gives disjoint groups (not necessarily the entire residue classes); a nonempty group of size m consumes a guard. The ordinary pair budget is two offsets per prime. Only groups of size at least three can beat it, with premium m−2. Enumerate all classes avoiding the envelope and all their subsets of size at least three, using primes 83 through 625. A larger prime cannot cover two sites because the offsets are half-offsets, the prime is odd, and their diameter is at most 625. For each prime use at most one subset, and require disjointness across primes. The maximum premium is 11; hence 35 guards could cover at most 2·35+11=81 offsets. The displayed bank attains 36 with two quadruples, seven triples, 26 pairs and one singleton. It keeps all 81 envelope sites untouched.

Once a branch is selected, all four skipped points inside the envelope still need guards. They lie within an interval of half-length at most 81 in every branch and cannot be paired under any fresh prime >81. Four distinct primes >1250 not already in the bank attain the additional cost. Thus **36 common + 4 branch-specific** is sharp for this two-stage model. It is not a lower bound for one branch when the common-envelope constraint is removed, or when the phases through 81 can change. As in the source, simultaneous primality remains conditional on Dickson; this is only a compositeness certificate.

## Replay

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

const S=uncovered.filter(s=>!U.includes(s));
const isPrime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(!(p%d))return false;return true;};
const Q=[];
for(let p=82;p<=625;p++)if(isPrime(p)){
 const bad=new Set(U.map(s=>s%p)), M=new Map();
 for(let s of S)if(!bad.has(s%p)){
  const r=s%p;if(!M.has(r))M.set(r,[]);M.get(r).push(s);
 }
 const L=[];
 for(const A of M.values())for(let m=0;m<(1<<A.length);m++){
  const a=A.filter((_,j)=>(m>>j)&1);if(a.length>=3)L.push(a);
 }
 if(L.length)Q.push([p,L]);
}
let max=0;
function score(i,seen,e){
 if(i===Q.length){max=Math.max(max,e);return;}
 score(i+1,seen,e);
 for(const a of Q[i][1])if(a.every(s=>!seen.has(s)))
   score(i+1,new Set([...seen,...a]),e+a.length-2);
}
score(0,new Set(),0);
if(max!==11)throw Error("upper bound on savings "+max);
const bank=[[83,[63,312,478,561]],[97,[93,190,481]],[101,[108,310,411,613]],[107,[100,207,421]],[109,[58,385,603]],[127,[15,142,396]],[139,[66,205,483]],[163,[52,378,541]],[179,[45,403,582]],[263,[217,480]],[157,[453,610]],[409,[177,586]],[397,[123,520]],[349,[183,532]],[223,[33,256]],[271,[240,511]],[89,[30,297]],[149,[373,522]],[211,[121,543]],[311,[112,423]],[379,[51,430]],[313,[150,463]],[193,[222,415]],[167,[82,583]],[137,[102,513]],[227,[148,375]],[373,[225,598]],[317,[238,555]],[293,[88,381]],[181,[235,597]],[389,[103,492]],[449,[1,450]],[257,[268,525]],[151,[441,592]],[307,[261,568]],[1259,[465]]];
if(bank.length!==36||new Set(bank.map(([p])=>p)).size!==36)throw Error("bank size");
const seen=new Set();
for(const [p,L] of bank){
 if(p<=81||!isPrime(p)||U.some(s=>(s-L[0])%p===0))throw Error("invalid prime or envelope hit");
 for(let s of L){if(!S.includes(s)||seen.has(s)||(s-L[0])%p!==0)throw Error("bad offset");seen.add(s);}
}
if(seen.size!==S.length)throw Error("missed outside offset");
for(const {sites} of records){
 const I=U.filter(x=>!sites.includes(x));
 if(I.length!==4||Math.max(...I)-Math.min(...I)>81)throw Error("interior spread");
}

```
