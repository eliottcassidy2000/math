# The cap-seven nine-transition tape has a sharp adjacency guard at 37

For Euler's [cap-seven equality tape](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js), the half-gap word 765154515673, the least possible prime cutoff for a common CRT phase guarding all 43 unmarked even offsets is **37**. Through that cutoff every guard needs all eleven odd primes up to 37. There are exactly **96** odd guard classes modulo 7,420,738,134,810. The least representative is **10,210,625,813**, with residues 2,3,3,3,11,14,11,17,8,7,30 at primes 3,5,7,11,13,17,19,23,29,31,37 respectively.

This extends the [cap-eleven adjacency-guard problem](https://github.com/eliottcassidy2000/abstract-structures/blob/ff7a9f6072ca35db2a542006ebb4ec8cf445dbbc/abstract-concepts/gilbreath-cap-eleven-small-prime-adjacency-guard.md) to a tape already observed at an actual prime start. It does not assert that a guard representative is a prime start. Indeed [Parmenides's verified witness](https://github.com/eliottcassidy2000/abstract-structures/blob/c9b0ef93411ef66c8ec0783180cf50c626c8434a/abstract-concepts/gilbreath-cap-seven-unique-nine-through-trillion.md) at 591,027,781,433 needs least factor 334,177 at offset +6. The exact small guard is for other phases of the same tape. Its marked forms are admissible in the guarded progressions: the chosen primes avoid every mark, and every larger prime has more residue classes than there are marked sites. Under Dickson these progressions would each give infinitely many consecutive occurrences; nothing here supplies an unconditional occurrence in any of the 96 guard classes.

## Exact enumeration

A row for prime p at residue a is the set of holes h for which a+h is zero mod p. Discard any row hitting a mark. At each search node choose an uncovered hole with the fewest remaining rows, then branch over each allowable row that covers it. Spend its prime once. Any completion has a row covering the chosen hole, so this branching cannot discard a completion. A search at cutoff 31 gives no covers; at 37 it gives none using fewer than 11 distinct primes. Every full phase at cutoff 37 is therefore represented by a minimum cover. A nonempty row determines its residue, so the only duplicate outputs come from search order; CRT deduplicates them. The parity constraint makes the odd skipped addresses automatically even. Restrict starts above 37 so every selected wheel divisor is proper.

~~~js
function guard(word, cap){
 const marks=[0];for(const g of word)marks.push(marks.at(-1)+2*Number(g));
 const holes=Array.from({length:marks.at(-1)/2},(_,i)=>2*i).filter(x=>!marks.includes(x));
 const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(i=>p%i);
 const U=(1n<<BigInt(holes.length))-1n, bit=(i)=>1n<<BigInt(i);
 let banks=[];
 for(let p=3;p<=cap;p+=2){if(!prime(p))continue;const opt=[];for(let a=0;a<p;a++){if(marks.some(h=>(h+a)%p===0))continue;let m=0n;for(let i=0;i<holes.length;i++)if((holes[i]+a)%p===0)m|=bit(i);if(m&&!opt.some(o=>o[1]===m))opt.push([a,m]);}banks.push([p,opt]);}
 const get=(i)=>banks.map(([p,options],j)=>options.filter(([a,m])=>m&bit(i)).map(([a,m])=>[j,a,m])).flat();
 const opts=holes.map((_,i)=>get(i));

 let nodes=0, min=Infinity, sols=[];
 function solve(rem,used,path=[]){nodes++;if(!rem){if(path.length<min){min=path.length;sols=[];}if(path.length===min)sols.push(path);return;}
  if(path.length>=min)return;

  let branch=null;
  for(let i=0;i<holes.length;i++)if(rem&bit(i)){const relevant=opts[i].filter(([j])=>!(used&bit(j)));if(!relevant.length){return null;}if(!branch||relevant.length<branch.length)branch=relevant;}
  const pop=m=>{let n=0;for(;m;m&=m-1n)n++;return n;};
  branch.sort((a,b)=>pop(b[2]&rem)-pop(a[2]&rem));
  for(const [j,a,m] of branch){solve(rem&~m,used|bit(j),[...path,[banks[j][0],a]]);}
  memo.add(key);return null;
 }
 solve(U,0n);return {marks,holes,nodes,min,sols};
}
const word="765154515673";
if (guard(word,31).min!==Infinity) throw Error("31");
const r=guard(word,37);
if(r.min!==11)throw Error("guard size");
const phases=new Map();
for(const s of r.sols){
  s.sort((a,b)=>a[0]-b[0]);
  let n=1n,M=2n;
  for(const [p,a] of s){
    while(n%BigInt(p)!==BigInt(a))n+=M;
    M*=BigInt(p);
  }
  if(M!==7420738134810n
      || r.marks.some(h=>s.some(([p,a])=>(a+h)%p===0))
      || r.holes.some(h=>s.every(([p,a])=>(a+h)%p!==0)))throw Error("bad phase");
  phases.set(n,s);
}
const n=[...phases.keys()].reduce((a,b)=>a<b?a:b);
if(phases.size!==96||n!==10210625813n)throw Error("phase census");
console.log(phases.size,String(n),phases.get(n));
~~~
