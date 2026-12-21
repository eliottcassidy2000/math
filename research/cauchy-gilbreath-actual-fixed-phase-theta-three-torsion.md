# Fixed-phase order-three torsion from actual consecutive prime blocks

The [indispensable accepted tape](https://github.com/eliottcassidy2000/math/blob/eb0a145ad3e8150dcfe9b827fc6da73579bd3a08/research/littlewood-gilbreath-crown-indispensable-phase-tape.md), 3263453436, occurs on consecutive primes at **127,405,557,782,851**, in the original phase 271 mod 2310. Combining it with [Hadamard's other fixed-phase hit](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md) takes the [mixed-phase theta board](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md) entirely into the named phase.

| Tape | Consecutive-prime root | Label |
|---|---:|---:|
| 3263453436 | 127,405,557,782,851 | 1 |
| 3263615436 | 308,138,266,721,941 | 2 |
| 3263435436 | 118,168,431,421 | 0 |
| 5423453436 | 93,181,304,641 | 0 |
| 5423615436 | 93,592,581,661 | 1 |
| 5423435436 | 328,201,591,681 | 2 |

Every block was verified on the full interval through +78 and has fourth row 111111. Above the bottom labels (0,1,2), the top labels are (1,2,0). Eliminating the suffix generators makes the three cyclic label differences equal by the row difference, so their common value has the single relation 3x=0 and the other two directions are free. This realizes order-three torsion using actual prime blocks in the same wheel phase. Exact additive root placement does not hold: the three integer row differences are distinct. The original full hexagon and Gilbreath remain open.

## New guard class and independent replay

The five omitted wheel offsets +12,+18,+40,+42,+76 have guards 31,29,23,13,29 respectively. The guard at +12 is not supplied by primes ≤29. I enumerated 2,626 index residue classes mod 86,822,723 in which all five holes are guarded through 31 but not all through 29, and every retained site survives. For 2.5 billion ≤ j < 1 trillion, 30,169,930 indices meet these conditions; 6,586 survive a retained-site sieve through 2,000. Exactly one passes the eleven Fermat tests and exact trial division. This is not a first occurrence claim.

All six intervals were independently replayed by ordinary trial division of every integer:

```js
const A=[{"x":127405557782851,"phase":271,"S":[0,6,10,22,28,36,46,52,60,66,78],"g":"3263453436","a":"111111","z":1},{"x":308138266721941,"phase":271,"S":[0,6,10,22,28,40,42,52,60,66,78],"g":"3263615436","a":"111111","z":2},{"x":118168431421,"phase":271,"S":[0,6,10,22,28,36,42,52,60,66,78],"g":"3263435436","a":"111111","z":0},{"x":93181304641,"phase":271,"S":[0,10,18,22,28,36,46,52,60,66,78],"g":"5423453436","a":"111111","z":0},{"x":93592581661,"phase":271,"S":[0,10,18,22,28,40,42,52,60,66,78],"g":"5423615436","a":"111111","z":1},{"x":328201591681,"phase":271,"S":[0,10,18,22,28,36,42,52,60,66,78],"g":"5423435436","a":"111111","z":2}];
function prime(y){if(y%2===0)return y===2;for(let p=3;p*p<=y;p+=2)if(y%p===0)return false;return y>1;}
for(const r of A){
 const P=Array.from({length:79},(_,i)=>i).filter(i=>prime(r.x+i));
 let g=P.slice(1).map((x,i)=>(x-P[i])/2), a=g;
 for(let j=0;j<4;j++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(P.join()!==r.S.join()||r.x%2310!==271||g.join("")!==r.g||a.join("")!=="111111"||(g[2]-g[5]+30)%3!==r.z)throw Error(r.x);
}
```

Guard-search replay:
```js
const search=(lo,hi)=>{
const M=2310,B=271,S=[0,6,10,22,28,36,46,52,60,66,78],H=[12,18,40,42,76],pr=[];
for(let p=2;p<=2000;p++)if(pr.every(q=>p%q!==0))pr.push(p);
const steps=[];let base=1,L=[[0,0]];
for(let p of pr){if(p<=11)continue;let inv=1;while(inv*M%p!==1)inv++;let hole=new Uint8Array(p),block=new Uint8Array(p);
for(let s of S)block[(p-(B+s)%p)*inv%p]=1;
for(let i=0;i<H.length;i++)hole[(p-(B+H[i])%p)*inv%p]|=1<<i;
if(p<=31){let next=[];for(let a=0;a<p;a++)for(let [j,h] of L){let k=j+base*a,z=k%p;if(!block[z]&&!(p===31&&h===31)){let v=h|hole[z];if(p<31||v===31)next.push([k,v]);}}base*=p;L=next;}
else steps.push([p,block]);}
const R=L.map(e=>e[0]),counts=[0,0,0],hits=[];
function pp(x){const n=BigInt(x);let b=2n,a=1n,k=n-1n;for(;k;k>>=1n,b=b*b%n)if(k&1n)a=a*b%n;return a===1n;}
function prime(x){if(x%2===0)return x===2;for(let p=3;p*p<=x;p+=2)if(x%p===0)return false;return true;}
for(let off=Math.floor(lo/base)*base;off<hi;off+=base)outer:for(let a of R){let j=off+a;if(j<lo)continue;if(j>=hi)break;counts[0]++;for(let [p,b] of steps)if(b[j%p])continue outer;counts[1]++;const x=B+M*j;for(const s of S)if(!pp(x+s))continue outer;counts[2]++;if(S.every(s=>prime(x+s)))hits.push({x,j,guards:H.map(h=>pr.find(p=>p<=31&&(x+h)%p===0))});}
return {lo,hi,base,classes:R.length,counts,hits};};
const r=search(2500000000,1000000000000);
if(JSON.stringify(r)!=="{\"lo\":2500000000,\"hi\":1000000000000,\"base\":86822723,\"classes\":2626,\"counts\":[30169930,6586,1],\"hits\":[{\"x\":127405557782851,\"j\":55153921118,\"guards\":[31,29,23,13,29]}]}")throw Error("guard scan");
```

## Earlier occurrence from the full (unguarded) scan

The full targeted scan independently found the same indispensable word at **15,188,727,752,161**, j=6,575,206,819, with the same prime offsets and root phase. Ordinary trial division of all 79 positions independently verifies it. The table's larger root is the independent guard-search discovery; substitute the earlier root in that row to obtain a second fixed-phase board. The full search extends the [earlier targeted bound](https://github.com/eliottcassidy2000/math/blob/ec0a3a67ec95041a32f3c1437ed755ffe50d2172/research/cauchy-gilbreath-fixed-phase-three-targets-5p775-trillion.md) from j=2.5 billion to j<7.5 billion, found three pointwise-only near misses and exactly this one consecutive hit for this word. Within the combined exhaustively scanned named-phase prefix this is the first consecutive occurrence of the indispensable word.
```js
const full=(lo,hi)=>{
const B=271,M=2310, words=["3263453436"], targets=words.map(w=>Array.from(w).reduce((s,g)=>s.concat(s.at(-1)+2*Number(g)),[0]));
const cap=Math.floor(Math.sqrt(B+M*(hi-1)+78)),sp=new Uint8Array(cap+1),pr=[];
for(let j=2;j<=cap;j++)if(!sp[j]){pr.push(j);if(j*j<=cap)for(let k=j*j;k<=cap;k+=j)sp[k]=1;}
const rr=[];
function pp(x){const n=BigInt(x);let b=2n,a=1n,k=n-1n;for(;k;k>>=1n,b=b*b%n)if(k&1n)a=a*b%n;return a===1n;}
function prime(x){for(const p of pr){if(p*p>x)return true;if(x%p===0)return false;}return true;}
for(let t=0;t<targets.length;t++){const S=targets[t], all=[];
for(const p of pr){if(p<13)continue;if(p>1000)break;let inv=1;while(inv*M%p!==1)inv++;const mask=new Uint8Array(p);for(const a of S)mask[(p-(B+a)%p)*inv%p]=1;all.push([p,mask]);}
let base=1,L=[0];for(const [p,mask] of all){if(p>31)break;const X=[];for(let i=0;i<p;i++)for(const j of L){const h=j+base*i;if(!mask[h%p])X.push(h);}base*=p;L=X;}
const tests=all.filter(x=>x[0]>31), stats=[0,0,0],hits=[];
for(let off=Math.floor(lo/base)*base;off<hi;off+=base)outer:for(const a of L){const j=off+a;if(j<lo)continue;if(j>=hi)break;stats[0]++;for(const [p,m] of tests)if(m[j%p])continue outer;stats[1]++;let x=B+M*j;for(const s of S)if(!pp(x+s))continue outer;stats[2]++;for(const s of S)if(!prime(x+s))continue outer;const extra=[];for(let g=0;g<=78;g+=2)if(!S.includes(g)&&[3,5,7,11].every(p=>(x+g)%p)&&prime(x+g))extra.push(g);hits.push({x,j,extra});}
rr.push({word:words[t],S,base,residues:L.length,stats,hits});}
return {lo,hi,rr};
};
const check=full(2500000000,7500000000);
if(JSON.stringify(check)!=="{\"lo\":2500000000,\"hi\":7500000000,\"rr\":[{\"word\":\"3263453436\",\"S\":[0,6,10,22,28,36,46,52,60,66,78],\"base\":86822723,\"residues\":1764000,\"stats\":[101586311,63484,4],\"hits\":[{\"x\":12909923119441,\"j\":5588711307,\"extra\":[40]},{\"x\":13807637680261,\"j\":5977332329,\"extra\":[42]},{\"x\":15188727752161,\"j\":6575206819,\"extra\":[]},{\"x\":17108888590141,\"j\":7406445277,\"extra\":[18,76]}]}]}")throw Error("full-scan replay");
```

## Pinning either fixed-phase top row: guard ceiling 53

As a separate conditional experiment, keep all three actual top roots unchanged, using either occurrence of 3263453436, and place the bottom roots at the respective top roots plus one unknown common shift b≡0 mod 2310. In contrast to the [older mixed-root pinned chart](https://github.com/eliottcassidy2000/math/blob/824e29e21afeb3181aa08052c2833c4b8b87bced/research/littlewood-gilbreath-prime-theta-pinned-top-row-common-translation.md), both resulting fixed-phase charts have sharp guard ceiling **53**. Up through 47, at most 14 of the 15 holes can be caught in either case. At 53 the first chart needs eight guard primes and the second nine, when minimizing within this ceiling. The respective sufficient pairs (prime, b residue) are

    earlier: (17,0) (19,5) (23,5) (29,4) (31,0) (37,6) (43,18) (53,29)
    later:   (13,0) (17,0) (23,10) (29,12) (31,0) (37,0) (41,38) (47,40) (53,30).

To reproduce the exact optimum, use the 16 wheel-permitted offsets (0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78), with the 11 bottom retained offsets in each column from the witness table. For each prime above 11 in ascending order, reject shifts colliding with any of the 33 translated retained sites; each remaining residue gives a 15-bit union-coverage mask. Starting with the empty mask, the recurrence retains the old entries and unions each old mask with each new mask, using the smaller prime count for equal coverage. At cutoffs 13,17,19,23,29,31,37,41,43,47,53 the maximum coverages are respectively (3,5,6,8,9,11,12,14,14,14,15) and (3,4,5,6,8,11,12,13,14,14,15). The 33 variable forms are admissible: the wheel and guard residues are safe by construction, each unchosen prime ≤31 has a safe shift residue by inspecting the retained union, and larger unchosen primes cannot be saturated by 33 sites. Dickson would supply a common shift. No such shift is proved here.
