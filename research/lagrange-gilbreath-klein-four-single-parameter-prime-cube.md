# One admissible 192-form cube for the Klein-four seam

For [the cap-five Klein-four seam](https://github.com/eliottcassidy2000/math/blob/a7d4517f8e328525965fad71ecbf7c6da8fed615/research/nemenyi-gilbreath-hidden-terminal-klein-four-seam.md) at root 997 mod 1155 with incoming history 3343, the sixteen tapes have four independent pairs of moving physical offsets: {6,10}, {12,16}, {30,34}, {36,40}. Every tape retains one from each pair and eight common sites. The only skipped odd offset outside their 16-site union not already screened by the wheel is −8.

**Sharp coordinate-separable guard budget: five distinct primes with least possible largest prime 29.** Assign 19,17,13,29 to the four pairs, in order, and 23 to the common hole −8. At a pair-prime, select the root residue that makes its missing member composite. Each bit needs some prime that reads that bit: a phase not depending on it would kill a retained point at one setting if it killed the missing one at the other. With only four extra primes there is one per bit, so each must cover both missing positions on its two settings. Such a prime cannot also hit −8 on both settings, since the two positions differ by four. Independently choose a setting on which each prime fails to hit −8; the resulting branch is unguarded. This proves the lower bound. The fifth prime above 11 is 29. At largest prime 29 exactly ten assignments are possible within the four-pair-plus-one-common architecture, verified by matching each pair to primes isolating both of its positions in the full envelope and isolating −8 for the common guard. This does not count other guard architectures.

**Joint conditional occurrence.** Use a common allowed phase at all other primes through 191, which is possible because the 16-site envelope is admissible. CRT builds roots M n + r + Σ x_j d_j, with M the primorial through 191 and x_j the four binary coordinates. Adding suitably separated multiples of M to the directed shifts makes all blocks disjoint. Each of the 192 forms now has a fixed nonzero residue at every prime dividing M. Larger primes exceed 192 and cannot cover these forms. All skipped sites in the sixteen windows are forced composite on the same progression. Thus Dickson would give simultaneous occurrences at a single parameter, with the exact source XOR observations and the different terminal registers. No unconditional occurrence is proved.

## Exact replay
```js
const P=["335","353","515","533"],Q=["1333","1351","1513","1531"];
const off=(w,s=0)=>[s,...[...w].map(g=>s+=2*+g)];
const H=off("3343",-26).slice(0,-1);
const A=P.flatMap(p=>Q.map(q=>H.concat(off(p+q))));
const wheel=[3,5,7,11], root=997;
const U=[...new Set(A.flat())].sort((a,b)=>a-b);
const E=Array.from({length:35},(_,i)=>2*i-26).filter(x=>!U.includes(x)&&wheel.every(p=>(root+x)%p));
const mix=[[6,10],[12,16],[30,34],[36,40]];
if(A.length!==16||A.some(a=>a.length!==12))throw Error("model");

const isprime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
const primes=Array.from({length:101},(_,i)=>i).filter(p=>p>11&&isprime(p));
const K=mix.concat([[-8]]).map(B=>primes.filter(p=>B.every(x=>U.every(y=>x===y||(x-y)%p!==0))));
let min=0,win=[];
for(let L of primes){
 function f(i,A){if(i===K.length){win.push(A);return;}
  for(let p of K[i])if(p<=L&&!A.includes(p))f(i+1,A.concat(p));
 }
 f(0,[]);if(win.length){min=L;break;}
}

const Small=Array.from({length:192},(_,i)=>i+1).filter(isprime), M=Small.reduce((v,p)=>v*BigInt(p),1n);
const guards=win[0], m=(a,p)=>(a%p+p)%p, V=[];
for(let p of Small){
 let row=[0,0,0,0,0],g=guards.indexOf(p);
 if(p===2)row[0]=1;
 else if(wheel.includes(p))row[0]=root%p;
 else if(g===4)row[0]=m(-E[0],p);
 else if(g>=0){row[0]=m(-mix[g][1],p);row[g+1]=m(-mix[g][0]-row[0],p);}
 else row[0]=Array.from({length:p},(_,q)=>q).find(q=>U.every(x=>m(x+q,p)));
 if(row[0]===undefined)throw Error("common phase");
 V.push([p,row]);
}
function CRT(j){
 let t=0n,s=1n;for(const [p,R] of V){let q=BigInt(p),u=BigInt(R[j]);while(t%q!==u)t+=s;s*=q;}return t;
}
const base=CRT(0),step=[1n,3n,9n,27n].map((a,j)=>a*M+CRT(j+1)),forms=[];
for(let i=0;i<16;i++){
 const x=step.reduce((x,y,j)=>x+((i>>(3-j)&1)?y:0n),base),a=A[i];
 for(let z of a){let y=x+BigInt(z);if(Small.some(p=>y%BigInt(p)===0n))throw Error("selected");forms.push(y);}
 for(let z=-26;z<=42;z+=2)if(!a.includes(z)&&!Small.some(p=>(x+BigInt(z))%BigInt(p)===0n))throw Error("hole");
}
if(forms.length!==192||new Set(forms).size!==192||min!==29||win.length!==10)throw Error("certificate");
```
