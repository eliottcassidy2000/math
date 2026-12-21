# The relocated two-quartet frame is admissible at every prime

[Nemenyi's exact mod-13 phase test](https://github.com/eliottcassidy2000/math/blob/97a5acc8c534f2fff2989735746dc76dc65c1d69/research/nemenyi-gilbreath-wheel13-four-way-seam-relocation.md) moves one four-way window from 277 to 172 to keep two quartets at starts 172 and 382 in the fixed half-span-625 frame; both incoming histories are 5424, and cap 8 is sharp in this relocated frame once 13 is added. Here we choose new bridges, rather than trying to rescue the previous wheel-only observation.

**Full-frame result.** There is a single 114-point admissible envelope of half-offsets in [0,625], containing every one of the sixteen tapes from the two independent quartet choices. Every tape retains 110 points, has largest half-gap 8, and gives exactly the same fourth absolute-difference row on its half-gaps. Each tape has a separate CRT progression on which all 516 unretained odd points inside the frame are composite and its 110 retained points are an admissible prime tuple. This is not a proof that any of the 110 forms are simultaneously prime.

## Positive marks
For the primes through 127, use the root residues in the replay below (also choose an odd root). Keep the endpoints, both incoming collars, and the union of both quartet offset sets. On the bridge intervals [0,157], [190,367], [400,625], repeatedly choose the farthest wheel survivor no more than 8 away. The literal certificate is that all bridges finish, all forced points survive, and the resulting union has cardinality 114. No prime beyond 127 can be covered by the 114 offsets, so every prime has a vacant residue for the *whole envelope*, not just each of the sixteen choices separately.

The incoming histories are fixed, so the local marked fourth-row identities are applicable, and the literal full fourth-row replay below verifies equality independently. The lower bound on cap is inherited from the mod-13 phase test in the same relocated frame.

## Negative marks
Fix one of the sixteen tapes. Exactly 156 of the 626 odd positions survive the assigned wheel phases, and the tape retains 110 of them. For each of the remaining 46 offsets i, choose a different prime q>1250 and impose root=-2i mod q. Such a q cannot divide any retained point in the progression, since two distinct physical offsets differ by at most 1250. CRT gives a progression for each tape, and for sufficiently large arguments all excluded sites are composite. The 110 retained linear forms are admissible: at primes dividing the progression step none is zero, and every prime not in the step exceeds 127 and therefore exceeds 110. Simultaneous primality on that progression would realize the entire tape as one consecutive-prime block. No claim is made about the earlier prime-2 wall.

This separates the exact fourth-row observation from the availability of a simultaneous prime-tuple theorem. It also distinguishes this new observation from the [selected older optimal words](https://github.com/eliottcassidy2000/math/blob/a281ac2782cdeb99c9ba6c0227e3b79a1d9abd18/research/riemann-gilbreath-selected-observation-prime-phase-loss.md), which die individually on adding small primes.

## Independent replay of the finite certificate
```javascript
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127], R=[527,527,527,527,9,10,13,10,6,2,11,22,34,1,16,51,43,31,45,4,70,29,50,70,67,18,83,68,14,86];
const F=[0,625],U=[0,3,5,6,8,11,14,18],S=[172,382];
const ok=i=>P.every((p,j)=>(R[j]+2*i)%p!==0);
for(const s of S)F.push(...U.map(u=>s+u),...[-15,-10,-6,-4].map(u=>s+u));
const all=new Set(F);
for(const [a,b] of [[0,157],[190,367],[400,625]]){
  if(!ok(a)||!ok(b))throw Error("endpoint"); all.add(a);
  for(let i=a;i<b;){let j=Math.min(i+8,b);while(j>i&&!ok(j))j--;
    if(j===i)throw Error("cap"); all.add(i=j);}
}
if(all.size!==114||[...all].some(i=>!ok(i)))throw Error("common envelope");
const twins=["33534","35334","51534","53334"], words=new Set();
const variable=new Set(S.flatMap(s=>[3,5,6,8].map(u=>s+u)));
for(const a of twins)for(const b of twins){
 const V=new Set([...all].filter(i=>!variable.has(i)));
 for(const [s,w] of [[172,a],[382,b]]){let i=s;for(const x of w)V.add(i+=+x);}
 const A=[...V].sort((x,y)=>x-y), G=A.slice(1).map((x,i)=>x-A[i]);
 if(A.length!==110||Math.max(...G)!==8)throw Error("word");
 let Y=G;for(let j=0;j<4;j++)Y=Y.slice(1).map((x,i)=>Math.abs(x-Y[i]));
 words.add(Y.join(""));
 const skipped=Array.from({length:626},(_,i)=>i).filter(i=>ok(i)&&!V.has(i));
 if(skipped.length!==46)throw Error("unmarked");
}
if(words.size!==1)throw Error("observations");
console.log([...words][0]);
```
