# A global wheel horizon for cap-18 Gilbreath words

**Finite exact result.** The longest run of integers coprime to 73# with consecutive gaps at most 18 consists of **896 sites**. Therefore any actual consecutive-prime run with ordinary gaps at most 18 has at most 896 sites, at any starting prime. The same bound applies to any cap-18 word whose designated sites omit a class at each prime through 73. Such a word can have Gilbreath depth at most **894**, since a depth-T half-gap cone uses T+2 sites.

This removes arbitrarily large depths from the fixed-cap residue problem. Combined with [Erdős's depth-168 ancestry result](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630), the remaining cap-18 height-six problem after depth 167 is a flat-row-84 problem on depths **168 through 894**. This does not resolve any individual depth in that interval, the actual length of the longest prime run, or Gilbreath's unrestricted conjecture.

## Why the wheel bounds every word

Sort the residues coprime to a primorial W on a periodic line. Split the line wherever neighboring coprime integers differ by more than 18. These are the actual components of the graph joining coprime integers at distance at most 18: a chain cannot jump a split, while the consecutive sites inside one component give a chain. The usual [Jacobsthal function](https://hagedorn.pages.tcnj.edu/files/2022/08/Jacobsthal.pdf) reads the largest gap on the wheel; we measure the largest component between the long gaps.

When adding a new sieve prime p, each old component has p translations by W modulo pW. Remove the sites divisible by p. Filtering can split a component but can never join two; all new components arise this way. Thus any component with at most 890 sites can be discarded permanently while searching for the exact maximum above 890. If a cap-18 offset word passes the separate class-omission tests, CRT supplies one common translate avoiding all the sieve primes, and its sequence of sites cannot leave the containing component. This does not require the word to use every coprime site in its component.

An actual prime start above 73 is directly in the wheel, so the same argument applies. For starts at most 73, direct trial division up through 907 proves the gap 887→907 is 20 and there are just 154 primes up through 887. No cap-18 run beginning below the sieve cutoff can cross that gap.

## Exact replay and sharp wheel example

The initial 19# layer enumerates its complete 1,658,880 coprime residues, including the cyclic cut. The subsequent table records the maximum above the discard threshold and the number of components retained.

| Largest sieve prime | Maximum sites | Components with >890 sites |
|---:|---:|---:|
| 23 | 1461 | 486 |
| 29 | 1174 | 572 |
| 31 | 1105 | 410 |
| 37 | 1081 | 438 |
| 41 | 1019 | 284 |
| 43 | 994 | 192 |
| 47 | 976 | 132 |
| 53 | 960 | 144 |
| 59 | 944 | 124 |
| 61 | 930 | 116 |
| 67 | 920 | 82 |
| 71 | 910 | 92 |
| 73 | 896 | 82 |

An explicit maximizing component starts at 26536580863001471029558802771, ends at 26536580863001471029558809679, and spans 6908. Its preceding and following wheel gaps are 28 and 24; the literal interval check gives 896 sites. This is sharp for this sieve wheel only.

## Archive connections

- [July lonely-runner maximum-deletion core](https://github.com/eliottcassidy2000/math/blob/dc2d9b48adcb2a33d0d9654d2cbae09e0221af87/07-reflections/what-an-lrc14-disproof-must-be-and-why-fibonacci-is-the-foil-boxeph-S206.md) separates a necessary finite condition from a global optimum. Here a wheel maximum is a necessary run bound, not a positive prime occurrence.
- [September Collatz reverse trunk](https://github.com/eliottcassidy2000/math/blob/9e6e8781adde0aa69a4152368160c2e4f826a818/05-knowledge/results/collatz_procgen_20260922_choice_ladder.md) makes an inverse branch explicit on local residue coordinates. Here each component lift has exact phase (base + jW) mod p, retaining its full translated address without traversing pW.
- [October continuation/conductor bank](https://github.com/eliottcassidy2000/math/blob/59723ca6e50a791efc16256d55c49cd82c1f7e00/05-knowledge/results/normseven_boundary_20261025/CONTINUATION.md) bounds the required continuation through a stable reduced space. Here discarded short components cannot return under any later sieve layer, a finite continuation invariant.

```js
let W=1,R=[1];
for(const p of [2,3,5,7,11,13,17,19]){
 let Q=[];for(let i=0;i<p;i++)for(const a of R){const v=a+i*W;if(v%p)Q.push(v);}
 W*=p;R=Q;
}
const a=R.findIndex((x,i)=>i>0&&x-R[i-1]>18);
let D=[],row=[];
for(let j=0;j<R.length;j++){
 const i=(j+a)%R.length,v=R[i]+((j+a)>=R.length?W:0);
 if(row.length&&v-row.at(-1)>18){if(row.length>890)D.push(row);row=[];}
 row.push(v);
}
if(row.length>890)D.push(row);

D=D.map(row=>({base:BigInt(row[0]),off:row.map(v=>v-row[0])}));let prod=BigInt(W);
for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
 const next=[];let max=0,where;
 const pp=BigInt(p),w=Number(prod%pp);
 for(const {base,off} of D){
  const bm=Number(base%pp);
  for(let j=0;j<p;j++){
   const delta=(bm+j*w)%p;let start=0,prev=-1,count=0;
   const flush=i=>{
    if(count>max){max=count;where=(base+BigInt(j)*prod+BigInt(off[start])).toString();}
    if(count>890){
     const B=[],u=off[start];for(let k=start;k<i;k++)if((off[k]+delta)%p)B.push(off[k]-u);
     next.push({base:base+BigInt(j)*prod+BigInt(u),off:B});
    }
    count=0;
   };
   for(let i=0;i<off.length;i++){
    const v=off[i];if((v+delta)%p===0)continue;
    if(count&&v-prev>18)flush(i);
    if(!count)start=i;count++;prev=v;
   }
   flush(off.length);
  }
 }
 console.log([p,String(prod*pp),D.length,max,next.length,where]);D=next;prod*=pp;if(!D.length)break;
}
const witness=26536580863001471029558802771n;
const ok=x=>[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n].every(p=>x%p);
if(!ok(witness))throw Error("left endpoint");
let z=witness-1n;while(!ok(z))z--;
let v=witness,w=v+1n,k=1;
while(true){while(!ok(w))w++;if(w-v>18n)break;v=w;k++;w++;}
if(witness-z!==28n||w-v!==24n||k!==896||v-witness!==6908n)throw Error("component");
const primes=[];for(let x=2;x<=907;x++)if(!primes.some(p=>p*p<=x&&x%p===0))primes.push(x);
if(primes.length!==155||primes.at(-2)!==887||primes.at(-1)!==907||primes.slice(1,-1).some((p,j)=>p-primes[j]>18))throw Error("small primes");

```
